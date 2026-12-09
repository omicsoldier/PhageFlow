"""Benchmark orchestrator: synthesize → (simulate → assemble | fragment) → score → evaluate.

Runs the rescue benchmark end to end and writes a calibration report. Two
contig-production modes:

  - **assembly** (victus-side): simulate Illumina reads from each ground-truth
    genome (:mod:`bench.simreads`) and assemble them (:mod:`bench.assemble`), so
    the rescued contigs are produced exactly as the pipeline produces them. Each
    genome is simulated/assembled on its own, so every resulting contig's source
    genome — and hence its completeness — is known without any alignment.
  - **fragment** (CI / no-tool fallback): cut each genome deterministically into
    a complete contig and a set of partial contigs with known labels.

``mode="auto"`` uses assembly when a simulator and SPAdes are both installed,
otherwise fragment. The harness only **measures** the rescue score; it writes a
report and a recalibration map but never changes the scoring priors.

Only the standard library (plus the rescue subsystem) is used here.
"""

from __future__ import annotations

from pathlib import Path
from typing import NamedTuple, Optional, Sequence

from phageflow.bench.assemble import assemble, spades_available
from phageflow.bench.evaluate import calibration_report, pair_confidence_with_truth
from phageflow.bench.fragment import fragment_genome, write_fragments_fasta
from phageflow.bench.mapreads import (
    coverage_tsv_from_bam, map_reads, mapper_available, stream_sam,
)
from phageflow.bench.simreads import simulate_reads, simulator_available
from phageflow.bench.truth import TruthGenome, simulation_template, synthesize_genome
from phageflow.modules.coverage import _contig_lengths
from phageflow.rescue.calibration import calibrated_probability
from phageflow.rescue.packaging import iter_sam, terminus_and_packaging
from phageflow.rescue.score import score_all
from phageflow.rescue.signals import compute_rescue_signals


class BenchItem(NamedTuple):
    """One benchmark contig with its ground-truth completeness."""

    contig: str
    source_id: str
    coverage: str            # fold coverage ("-" in fragment mode)
    length: int
    completeness_truth: float
    is_complete: bool


def default_panel() -> list[TruthGenome]:
    """Ground-truth panel spanning genome size, topology and packaging.

    Twelve genomes from ~5 kb to ~60 kb cover the axes the rescue signals key
    on: circular vs linear topology; DTR / cos / pac / no packaging; and — via
    the two circular genomes with **no** terminal repeat (``mv_circular``,
    ``circ_large``) — the case where graph-circularity must carry completeness
    on its own, with no DTR to lean on. Short-read assembly collapses the
    circular redundancy, so completeness is still labelled against the unique
    length. Combined with ``replicates`` seeds this yields a calibration set
    large enough to be read without overfitting.
    """
    return [
        # id                  len     topology    packaging  dtr_len
        TruthGenome("mv_circular",   5000,  "circular", "none"),
        TruthGenome("dtr_small",     5000,  "circular", "DTR", dtr_len=300),
        TruthGenome("plain_small",  12000,  "linear",   "none"),
        TruthGenome("cos_small",    15000,  "linear",   "cos"),
        TruthGenome("dtr_mid",      18000,  "circular", "DTR", dtr_len=400),
        TruthGenome("pac_mid",      25000,  "circular", "pac"),
        TruthGenome("plain_phage",  30000,  "linear",   "none"),
        TruthGenome("pac_phage",    40000,  "circular", "pac"),
        TruthGenome("dtr_large",    40000,  "circular", "DTR", dtr_len=500),
        TruthGenome("cos_phage",    48000,  "linear",   "cos"),
        TruthGenome("circ_large",   60000,  "circular", "none"),
        TruthGenome("dtr_jumbo",    60000,  "circular", "DTR", dtr_len=600),
    ]


def label_contigs_by_length(
    contig_lengths: dict[str, int], source_id: str, coverage: str,
    genome_len: int, *, complete_frac: float = 0.95,
) -> list[BenchItem]:
    """Label assembled contigs by the fraction of their source genome they cover."""
    items: list[BenchItem] = []
    for cid, length in contig_lengths.items():
        comp = min(1.0, length / genome_len) if genome_len > 0 else 0.0
        items.append(BenchItem(cid, source_id, coverage, length,
                               round(comp, 4), comp >= complete_frac))
    return items


def effective_mode(mode: str) -> str:
    """Resolve ``"auto"`` to ``"assembly"`` or ``"fragment"`` by tool availability."""
    if mode != "auto":
        return mode
    if simulator_available() and spades_available():
        return "assembly"
    return "fragment"


# ── Contig production ────────────────────────────────────────────────────────

class _Assembly(NamedTuple):
    contigs: Path
    gfa: Optional[Path]
    items: dict[str, BenchItem]       # contig id → truth
    terminus: Optional[dict] = None   # contig id → TerminusStat (read-mapped)
    coverage_tsv: Optional[Path] = None  # CoverM-layout depth table


def _produce_fragment(spec: TruthGenome, seq: str, work: Path,
                      complete_frac: float) -> list[_Assembly]:
    """Fragment fallback: one complete contig + one fragmented set per genome."""
    out: list[_Assembly] = []
    for tag, n in (("complete", 1), ("fragmented", 4)):
        frags = fragment_genome(seq, f"{spec.id}_{tag}", n_fragments=n, seed=1)
        fa = write_fragments_fasta(frags, work / f"{spec.id}_{tag}.fasta")
        items = {
            fr.id: BenchItem(fr.id, spec.id, "-", len(fr.seq),
                             fr.completeness_truth, fr.is_complete)
            for fr in frags
        }
        out.append(_Assembly(fa, None, items))
    return out


def _produce_assembly(spec: TruthGenome, seq: str, work: Path, *,
                      tool: str, coverages: Sequence[float], seed: int,
                      threads: int, memory_gb: int,
                      complete_frac: float) -> list[_Assembly]:
    """Assembly path: simulate reads + assemble per coverage; skip failures.

    Reads are simulated from :func:`simulation_template` (a circular genome is
    given an origin-spanning overlap so the assembler can close it and the
    ``graph_circular`` signal fires), then mapped back to the assembled contigs
    to drive the terminus and coverage-CV signals from real evidence.
    """
    template = simulation_template(spec, seq)
    genome_fa = work / f"{spec.id}_genome.fasta"
    genome_fa.write_text(f">{spec.id}\n{template}\n")
    out: list[_Assembly] = []
    for cov in coverages:
        tag = f"{spec.id}_cov{int(cov)}"
        reads = simulate_reads(
            genome_fa, work / f"{tag}_reads", tool=tool, coverage=cov,
            genome_len=len(template), seed=seed, log_file=work / f"{tag}_sim.log")
        if reads is None:
            continue
        r1, r2 = reads
        result = assemble(
            r1, r2, work / f"{tag}_spades", threads=threads, memory_gb=memory_gb,
            log_file=work / f"{tag}_asm.log")
        if result is None:
            continue
        contigs, gfa = result
        lengths = _contig_lengths(contigs)
        # Faithful read-level signals: realign the simulated reads to the
        # assembled contigs and derive terminus τ + coverage CV from that BAM —
        # the same evidence Module 04 + Module RS use on real data.
        terminus: Optional[dict] = None
        coverage_tsv: Optional[Path] = None
        bam = map_reads(r1, r2, contigs, work / f"{tag}.sorted.bam",
                        threads=threads, log_file=work / f"{tag}_map.log")
        if bam is not None:
            terminus, _pack = terminus_and_packaging(
                iter_sam(stream_sam(bam, threads)), lengths)
            coverage_tsv = coverage_tsv_from_bam(
                bam, lengths, work / f"{tag}_coverage.tsv",
                threads=threads, log_file=work / f"{tag}_map.log")
        items = {
            it.contig: it for it in label_contigs_by_length(
                lengths, spec.id, str(int(cov)), len(seq),
                complete_frac=complete_frac)
        }
        out.append(_Assembly(contigs, gfa, items, terminus or None, coverage_tsv))
    return out


# ── Orchestration ────────────────────────────────────────────────────────────

def _score_assembly(asm: _Assembly, seed: int) -> tuple[list[dict], list[float], list[int]]:
    """Measure + score one assembly; return (report rows, probs, truth labels)."""
    rows = compute_rescue_signals(
        asm.contigs, gfa_path=asm.gfa,
        coverage_tsv=asm.coverage_tsv,
        terminus_by_contig=asm.terminus)
    scores = score_all(rows)
    sig = {r.contig: r for r in rows}
    truth = {cid: int(it.is_complete) for cid, it in asm.items.items()}
    out_rows: list[dict] = []
    for s in scores:
        it = asm.items.get(s.contig)
        if it is None:
            continue
        r = sig.get(s.contig)
        out_rows.append({
            "seed": str(seed),
            "contig": s.contig, "source": it.source_id,
            "coverage": it.coverage, "length": str(it.length),
            "completeness_truth": f"{it.completeness_truth:.4f}",
            "truth_complete": str(int(it.is_complete)),
            "confidence": f"{s.confidence:.4f}",
            "calibrated_confidence": f"{calibrated_probability(s.confidence):.4f}",
            "completeness_class": s.completeness_class,
            # Which orthogonal signals actually fired — the audit trail that
            # makes the calibration interpretable (e.g. graph_circular vs DTR).
            "terminal_repeat": (r.terminal_repeat_kind or "") if r else "",
            "graph_circular": _fmt_opt(r.graph_circular) if r else "NA",
            "has_terminus": _fmt_opt(r.has_terminus) if r else "NA",
            "coverage_cv": (f"{r.coverage_cv:.4f}" if r and r.coverage_cv
                            is not None else "NA"),
            "n_signals": str(r.n_signals) if r else "0",
            "signals": (r.signals if r else ""),
        })
    probs, labels = pair_confidence_with_truth(scores, truth)
    return out_rows, probs, labels


def run_benchmark(
    cfg,
    specs: Optional[Sequence[TruthGenome]] = None,
    *,
    coverages: Sequence[float] = (5, 30),
    mode: str = "auto",
    seed: int = 0,
    replicates: int = 1,
    complete_frac: float = 0.95,
    out_dir: Optional[Path] = None,
) -> dict:
    """Run the benchmark and write the calibration report; return a summary dict.

    ``replicates`` independent runs use seeds ``seed, seed+1, …`` — each
    re-synthesises the panel and re-simulates reads, so pooling them gives a
    larger, less overfit calibration set than a single draw. Per-seed work is
    kept in its own subdirectory and every score row records its ``seed``.
    """
    specs = list(specs) if specs is not None else default_panel()
    out_dir = Path(out_dir) if out_dir else (cfg.results("benchmark") / "rescue")
    work = out_dir / "work"
    work.mkdir(parents=True, exist_ok=True)

    run_mode = effective_mode(mode)
    tool = simulator_available() if run_mode == "assembly" else None
    mapper = mapper_available() if (run_mode == "assembly" and tool) else None
    threads = int(getattr(cfg, "threads", 4))
    memory_gb = int(getattr(cfg, "memory_gb", 16))

    seeds = [seed + i for i in range(max(1, replicates))]
    score_rows: list[dict] = []
    all_probs: list[float] = []
    all_labels: list[int] = []
    n_assemblies = 0

    for sd in seeds:
        seed_work = (work / f"seed{sd}") if len(seeds) > 1 else work
        seed_work.mkdir(parents=True, exist_ok=True)
        for spec in specs:
            seq = synthesize_genome(spec, seed=sd)
            if run_mode == "assembly" and tool:
                produced = _produce_assembly(
                    spec, seq, seed_work, tool=tool, coverages=coverages, seed=sd,
                    threads=threads, memory_gb=memory_gb, complete_frac=complete_frac)
            else:
                produced = _produce_fragment(spec, seq, seed_work, complete_frac)
            n_assemblies += len(produced)
            for asm in produced:
                rows, probs, labels = _score_assembly(asm, sd)
                score_rows += rows
                all_probs += probs
                all_labels += labels

    report = calibration_report(all_probs, all_labels)
    report["mode"] = run_mode
    report["simulator"] = tool or "none"
    report["mapper"] = mapper or "none"
    report["n_assemblies"] = n_assemblies
    report["n_seeds"] = len(seeds)
    report["n_genomes"] = len(specs)
    _write_report(report, score_rows, out_dir)
    report["out_dir"] = str(out_dir)
    return report


# ── Report writing ───────────────────────────────────────────────────────────

def _fmt_opt(value: Optional[bool]) -> str:
    """Render a tri-state signal (True/False/unavailable) for the report TSV."""
    return "NA" if value is None else ("1" if value else "0")


def _write_tsv(path: Path, headers: Sequence[str], rows: Sequence[dict]) -> None:
    with open(path, "w") as f:
        f.write("\t".join(headers) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(h, "")) for h in headers) + "\n")


def _write_report(report: dict, score_rows: list[dict], out_dir: Path) -> None:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    _write_tsv(out_dir / "benchmark_scores.tsv", [
        "seed", "contig", "source", "coverage", "length", "completeness_truth",
        "truth_complete", "confidence", "calibrated_confidence",
        "completeness_class", "terminal_repeat", "graph_circular",
        "has_terminus", "coverage_cv", "n_signals", "signals",
    ], score_rows)

    _write_tsv(out_dir / "benchmark_calibration.tsv",
               ["mode", "simulator", "n", "n_positive", "brier", "auroc"],
               [{
                   "mode": report["mode"], "simulator": report["simulator"],
                   "n": report["n"], "n_positive": report["n_positive"],
                   "brier": f"{report['brier']:.4f}" if report["n"] else "nan",
                   "auroc": f"{report['auroc']:.4f}" if report["n"] else "nan",
               }])

    _write_tsv(out_dir / "benchmark_reliability.tsv",
               ["lo", "hi", "n", "mean_pred", "frac_pos"],
               [b._asdict() for b in report["reliability"]])

    _write_tsv(out_dir / "benchmark_isotonic.tsv",
               ["raw_confidence_le", "calibrated"],
               [{"raw_confidence_le": x, "calibrated": y}
                for x, y in report["isotonic"]])

    # Clean per-level calibration curve — one anchor per distinct raw score,
    # directly adoptable (see rescue.calibration) and ready to plot.
    _write_tsv(out_dir / "benchmark_calibration_curve.tsv",
               ["raw_confidence", "n", "n_positive", "calibrated"],
               [{"raw_confidence": x, "n": n, "n_positive": npos,
                 "calibrated": cal}
                for x, n, npos, cal in report.get("calibration_curve", [])])
