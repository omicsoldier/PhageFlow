"""PhageFlow Module RS — rescue signals + confidence + reconciliation.

For every assembled contig this module measures orthogonal signals of genome
completeness/circularity, integrates them into a rescue-confidence score, and
reconciles fragments linked by paired-end reads into candidate genomes.
Measurement, scoring and reconciliation are kept as separate outputs so the
score is auditable against the raw signals table (the paper's Figure 1).

Signals (each failing for different reasons):

  1. Terminal redundancy (DTR/ITR) of the contig sequence — the primary
     sequence-only completeness indicator (Nayfach et al. 2021, CheckV).
  2. Cumulative GC-skew two-domain coherence — a complete genome with one
     origin/terminus shows few skew reversals (Grigoriev 1998, NAR 26:2286).
  3. Assembly-graph topology — a complete circular genome that failed to
     linearise often survives as a closed graph component (cf. Phables,
     Mallawaarachchi et al. 2023, but computed here Gurobi-free).
  4. Coverage uniformity (CV) — reused from Module 04 (CoverM).
  5. Packaging terminus (read-start pileup, PhageTerm-style) — from the BAM.
  6. Paired-end fragment linkage — from the BAM; drives reconciliation.

Integration (score.py) combines the signals with a transparent noisy-OR into a
confidence and a completeness class; reconciliation (reconcile.py) uses networkx
to group contigs that paired-end reads say belong to one molecule. The module is
read-only with respect to the pipeline: it consumes assembly (03) and coverage
(04) outputs and never alters the contig set.

Inputs (resolved from standard paths when not given explicitly)
  contigs : work/03_assembly/{sample}_contigs.fasta
  gfa     : work/03_assembly/{sample}_spades/assembly_graph.gfa   (optional)
  coverage: work/04_coverage/{sample}/{sample}_coverage.tsv       (optional)
  bam     : work/04_coverage/{sample}/{sample}_reads.sorted.bam   (optional)

Output
  work/rescue_signals/{sample}/{sample}_rescue_signals.tsv    (per-contig signals)
  work/rescue_signals/{sample}/{sample}_rescue_scored.tsv     (per-contig score +
                                                               calibrated prob. +
                                                               conformal set)
  work/rescue_signals/{sample}/{sample}_fragment_links.tsv    (PE linkage)
  work/rescue_signals/{sample}/{sample}_reconciliation.tsv    (genome groups)
  work/rescue_signals/{sample}/{sample}_resolution.tsv        (resolved molecules)
  work/rescue_signals/{sample}/{sample}_packaging.tsv         (packaging class)
  reports/rescue_signals/{sample}/rescue_signals_summary.tsv

The packaging table is descriptive (DNA-packaging strategy per contig) and does
not feed the rescue-confidence score; the signals and scored tables are
unchanged by its introduction.
"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Iterator, Optional

from rich.panel import Panel
from rich.progress import (
    BarColumn, MofNCompleteColumn, Progress, SpinnerColumn,
    TextColumn, TimeElapsedColumn,
)

from phageflow.modules.coverage import _contig_lengths
from phageflow.rescue.packaging import (
    FragmentLink, PackagingCall, TerminusStat, final_packaging_class,
    fragment_links, iter_sam, terminus_and_packaging,
)
from phageflow.rescue.gfa import resolve_gfa
from phageflow.rescue.reconcile import reconcile_fragments, write_reconciliation_tsv
from phageflow.rescue.resolve import (
    resolve_genomes, summarise as summarise_resolution, write_resolution_tsv,
)
from phageflow.rescue.score import score_all, write_scores_tsv
from phageflow.rescue.signals import compute_rescue_signals, write_signals_tsv
from phageflow.utils.config import Config
from phageflow.utils.logger import console, log_info, log_step, log_warn
from phageflow.utils.tools import check_tool, mkdirs

STEP = "rescue_signals"


def run(
    cfg:       Config,
    sample_id: str,
    contigs:   Optional[Path] = None,
    gfa:       Optional[Path] = None,
    coverage:  Optional[Path] = None,
    bam:       Optional[Path] = None,
    min_len:   int = 1,
    force:     bool = False,
) -> Path:
    """Measure rescue signals for one sample's contigs.

    Returns the path to the per-contig rescue-signals TSV.
    """
    contigs = Path(contigs) if contigs else (
        cfg.results("03_assembly") / f"{sample_id}_contigs.fasta"
    )
    _spades_dir = cfg.results("03_assembly") / f"{sample_id}_spades"
    gfa = Path(gfa) if gfa else (
        resolve_gfa(_spades_dir) or _spades_dir / "assembly_graph.gfa"
    )
    coverage = Path(coverage) if coverage else (
        cfg.results("04_coverage") / sample_id / f"{sample_id}_coverage.tsv"
    )
    bam = Path(bam) if bam else (
        cfg.results("04_coverage") / sample_id / f"{sample_id}_reads.sorted.bam"
    )

    out_dir = cfg.results(STEP) / sample_id
    rpt_dir = cfg.reports(STEP) / sample_id
    mkdirs(out_dir, rpt_dir)
    signals_tsv = out_dir / f"{sample_id}_rescue_signals.tsv"
    scored_tsv = out_dir / f"{sample_id}_rescue_scored.tsv"
    links_tsv = out_dir / f"{sample_id}_fragment_links.tsv"
    recon_tsv = out_dir / f"{sample_id}_reconciliation.tsv"
    packaging_tsv = out_dir / f"{sample_id}_packaging.tsv"
    resolution_tsv = out_dir / f"{sample_id}_resolution.tsv"

    bam_usable = bam.exists() and check_tool("samtools")

    log_step(f"Module RS — rescue signals  [{sample_id}]")
    log_info(f"  Contigs  : {contigs}")
    log_info(f"  Graph    : {gfa}  {'(present)' if gfa.exists() else '(absent — graph signal skipped)'}")
    log_info(f"  Coverage : {coverage}  {'(present)' if coverage.exists() else '(absent — CV signal skipped)'}")
    if bam.exists() and not check_tool("samtools"):
        log_info(f"  BAM      : {bam}  (present, but samtools missing — read signals skipped)")
    else:
        log_info(f"  BAM      : {bam}  {'(present)' if bam_usable else '(absent — read signals skipped)'}")

    if signals_tsv.exists() and signals_tsv.stat().st_size > 0 and not force:
        log_info("  Already computed — skipping  (--force to re-run)")
        return signals_tsv

    if not contigs.exists() or contigs.stat().st_size == 0:
        log_warn("  Contigs file empty or missing — nothing to measure")
        signals_tsv.write_text("\t".join([
            "contig", "length", "terminal_repeat_kind", "terminal_repeat_len",
            "gc_skew_sign_changes", "gc_skew_amplitude", "gc_content",
            "coverage_cv", "graph_circular", "terminus_tau", "has_terminus",
            "n_signals", "signals",
        ]) + "\n")
        return signals_tsv

    with Progress(
        SpinnerColumn(spinner_name="dots2"),
        TextColumn("[bold cyan]{task.description:<60}"),
        BarColumn(bar_width=20, complete_style="cyan", finished_style="green"),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
        console=console,
        transient=True,
    ) as progress:
        task = progress.add_task("Measuring orthogonal rescue signals…", total=4)

        lengths = _contig_lengths(contigs)

        # Read-level signals from the BAM. The terminus statistic and the
        # packaging classification are derived from a single SAM pass; a second
        # pass counts paired-end cross-contig links.
        terminus: dict[str, TerminusStat] = {}
        packaging: dict[str, PackagingCall] = {}
        links: list[FragmentLink] = []
        if bam_usable:
            threads = min(cfg.threads, 8)
            terminus, packaging = terminus_and_packaging(
                iter_sam(_stream_sam(bam, threads)), lengths)
            links = fragment_links(
                iter_sam(_stream_sam(bam, threads)), min_links=2)
        progress.advance(task)

        # Measurement.
        rows = compute_rescue_signals(
            contigs,
            gfa_path=gfa if gfa.exists() else None,
            coverage_tsv=coverage if coverage.exists() else None,
            terminus_by_contig=terminus or None,
            min_len=min_len,
        )
        progress.advance(task)

        # Integration: per-contig confidence + reconciliation of linked fragments.
        scores = score_all(rows)
        groups = reconcile_fragments(links, lengths=lengths, min_support=2)
        # Synthesis: resolve per-contig evidence + linkage into molecules,
        # so "N contigs" is reported as the genomes they actually represent.
        circular_contigs = {r.contig for r in rows if r.graph_circular is True}
        molecules = resolve_genomes(scores, groups, circular_contigs, lengths)
        resolution = summarise_resolution(molecules)
        progress.advance(task)

        write_signals_tsv(rows, signals_tsv)
        write_scores_tsv(scores, scored_tsv)
        _write_links_tsv(links, links_tsv)
        write_reconciliation_tsv(groups, recon_tsv)
        write_resolution_tsv(molecules, resolution_tsv)
        # Descriptive packaging table — final class folds in the sequence DTR.
        terminal_repeat_by_contig = {r.contig: r.terminal_repeat_kind for r in rows}
        _write_packaging_tsv(packaging, terminal_repeat_by_contig, packaging_tsv)
        stats = _summarize(rows, scores, links, groups, packaging,
                           terminal_repeat_by_contig)
        stats["n_molecules"] = str(resolution.n_molecules)
        stats["n_mol_circular"] = str(resolution.n_circular)
        stats["n_mol_complete"] = str(resolution.n_complete)
        stats["n_mol_multi_fragment"] = str(resolution.n_multi_fragment)
        stats["n_mol_fragment"] = str(resolution.n_fragment)
        stats["resolution_headline"] = resolution.headline
        _save_summary_tsv({**stats, "sample": sample_id},
                          rpt_dir / "rescue_signals_summary.tsv")
        progress.advance(task)

    _print_completion_panel(sample_id, out_dir, rpt_dir, stats,
                            gfa.exists(), coverage.exists(), bam_usable)
    log_step(f"Module RS completed ✓  [{sample_id}]")
    return signals_tsv


def _stream_sam(bam: Path, threads: int) -> Iterator[str]:
    """Yield SAM alignment lines from ``samtools view`` of a sorted BAM.

    Streaming (rather than materialising) keeps memory flat even for
    high-coverage phage libraries. The process is cleaned up on exhaustion.
    """
    proc = subprocess.Popen(
        ["samtools", "view", "-@", str(threads), str(bam)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
    )
    try:
        assert proc.stdout is not None
        yield from proc.stdout
    finally:
        if proc.stdout is not None:
            proc.stdout.close()
        proc.wait()


def _final_packaging_classes(
    packaging: dict, terminal_repeat_by_contig: dict
) -> dict[str, str]:
    """contig → final packaging class (read class with the DTR override applied)."""
    return {
        contig: final_packaging_class(
            call.read_class, terminal_repeat_by_contig.get(contig, ""))
        for contig, call in packaging.items()
    }


def _summarize(rows: list, scores: list, links: list, groups: list,
               packaging: dict | None = None,
               terminal_repeat_by_contig: dict | None = None) -> dict:
    n = len(rows)
    n_dtr = sum(1 for r in rows if r.terminal_repeat_kind == "DTR")
    n_itr = sum(1 for r in rows if r.terminal_repeat_kind == "ITR")
    n_graph_circ = sum(1 for r in rows if r.graph_circular is True)
    n_skew = sum(1 for r in rows if r.gc_skew_sign_changes <= 2)
    n_cv = sum(1 for r in rows if r.coverage_cv is not None and r.coverage_cv <= 1.0)
    n_terminus = sum(1 for r in rows if r.has_terminus is True)
    cls = {"complete": 0, "high-quality": 0, "partial": 0, "fragment": 0}
    for s in scores:
        cls[s.completeness_class] = cls.get(s.completeness_class, 0) + 1
    final_pkg = _final_packaging_classes(packaging or {},
                                         terminal_repeat_by_contig or {})
    pkg = {"DTR": 0, "cos": 0, "pac": 0, "undetermined": 0}
    for c in final_pkg.values():
        pkg[c] = pkg.get(c, 0) + 1
    return {
        "n_contigs":        str(n),
        "n_dtr":            str(n_dtr),
        "n_itr":            str(n_itr),
        "n_graph_circular": str(n_graph_circ),
        "n_skew_coherent":  str(n_skew),
        "n_cov_uniform":    str(n_cv),
        "n_terminus":       str(n_terminus),
        "n_fragment_links": str(len(links)),
        "n_complete":       str(cls["complete"]),
        "n_high_quality":   str(cls["high-quality"]),
        "n_partial":        str(cls["partial"]),
        "n_fragment":       str(cls["fragment"]),
        "n_recon_groups":   str(len(groups)),
        "n_pack_dtr":       str(pkg["DTR"]),
        "n_pack_cos":       str(pkg["cos"]),
        "n_pack_pac":       str(pkg["pac"]),
        "n_pack_undetermined": str(pkg["undetermined"]),
    }


def _print_completion_panel(sample_id, out_dir, rpt_dir, stats,
                            have_gfa, have_cov, have_bam) -> None:
    graph_line = (f"{stats['n_graph_circular']} contigs"
                  if have_gfa else "[dim]graph absent[/dim]")
    cov_line = (f"{stats['n_cov_uniform']} contigs"
                if have_cov else "[dim]coverage absent[/dim]")
    term_line = (f"{stats['n_terminus']} contigs"
                 if have_bam else "[dim]BAM absent[/dim]")
    recon_line = (f"{stats['n_recon_groups']} groups"
                  if have_bam else "[dim]BAM absent[/dim]")
    pack_line = (
        f"DTR {stats['n_pack_dtr']}  cos {stats['n_pack_cos']}  "
        f"pac {stats['n_pack_pac']}  undet {stats['n_pack_undetermined']}"
        if have_bam else "[dim]BAM absent[/dim]")
    lines = [
        "[bold]Rescue signals (orthogonal evidence)[/bold]",
        f"  [cyan]Contigs measured     :[/cyan] {stats['n_contigs']}",
        f"  [cyan]Terminal repeat DTR  :[/cyan] {stats['n_dtr']} contigs",
        f"  [cyan]Terminal repeat ITR  :[/cyan] {stats['n_itr']} contigs",
        f"  [cyan]GC-skew coherent     :[/cyan] {stats['n_skew_coherent']} contigs (≤2 reversals)",
        f"  [cyan]Graph circular       :[/cyan] {graph_line}",
        f"  [cyan]Coverage uniform     :[/cyan] {cov_line} (CV ≤ 1.0)",
        f"  [cyan]Packaging terminus   :[/cyan] {term_line} (read-start peak)",
        "",
        "[bold]Rescue confidence (completeness class)[/bold]",
        f"  [bold green]complete[/bold green] {stats['n_complete']}   "
        f"[green]high-quality[/green] {stats['n_high_quality']}   "
        f"[yellow]partial[/yellow] {stats['n_partial']}   "
        f"[dim]fragment[/dim] {stats['n_fragment']}",
        f"  [cyan]Fragment reconciliation :[/cyan] {recon_line} (paired-end linked)",
        "",
        "[bold]Genome resolution (molecules recovered)[/bold]",
        f"  [cyan]{stats.get('resolution_headline', '')}[/cyan]",
        "",
        "[bold]Packaging strategy (descriptive — not scored)[/bold]",
        f"  [cyan]Class :[/cyan] {pack_line}",
        "",
        "[bold]Output[/bold]",
        f"  Signals     : {out_dir / (sample_id + '_rescue_signals.tsv')}",
        f"  Scored      : {out_dir / (sample_id + '_rescue_scored.tsv')}",
        f"  Links       : {out_dir / (sample_id + '_fragment_links.tsv')}",
        f"  Reconcile   : {out_dir / (sample_id + '_reconciliation.tsv')}",
        f"  Resolution  : {out_dir / (sample_id + '_resolution.tsv')}",
        f"  Packaging   : {out_dir / (sample_id + '_packaging.tsv')}",
        f"  Summary     : {rpt_dir / 'rescue_signals_summary.tsv'}",
    ]
    console.print(Panel(
        "\n".join(lines),
        title=f"[bold cyan]Rescue signals — {sample_id}[/bold cyan]",
        border_style="cyan", padding=(0, 2), width=120,
    ))


def _write_links_tsv(links: list[FragmentLink], path: Path) -> Path:
    """Write the paired-end fragment-linkage table (contig_a, contig_b, n_links)."""
    with open(path, "w") as fh:
        fh.write("contig_a\tcontig_b\tn_links\n")
        for link in links:
            fh.write(f"{link.contig_a}\t{link.contig_b}\t{link.n_links}\n")
    return path


_PACKAGING_HEADERS = [
    "contig", "packaging_class", "read_class", "terminal_repeat",
    "tau_fwd", "pos_fwd", "peak_fwd", "tau_rev", "pos_rev", "peak_rev",
    "n_reads", "rationale",
]


def _write_packaging_tsv(
    packaging: dict[str, PackagingCall],
    terminal_repeat_by_contig: dict[str, str],
    path: Path,
) -> Path:
    """Write the descriptive packaging-strategy table, one row per contig.

    ``packaging_class`` is the final call (``read_class`` with the sequence DTR
    override); ``read_class`` and ``terminal_repeat`` are kept alongside so the
    call is auditable against its evidence.
    """
    with open(path, "w") as fh:
        fh.write("\t".join(_PACKAGING_HEADERS) + "\n")
        for contig in sorted(packaging):
            c = packaging[contig]
            tr = terminal_repeat_by_contig.get(contig, "") or ""
            final = final_packaging_class(c.read_class, tr)
            rationale = c.rationale
            if final == "DTR" and c.read_class != "DTR":
                rationale = f"direct terminal repeat (sequence); {rationale}"
            fh.write("\t".join(str(v) for v in [
                contig, final, c.read_class, tr or "none",
                c.tau_fwd, c.pos_fwd, c.peak_fwd, c.tau_rev, c.pos_rev, c.peak_rev,
                c.n_reads, rationale,
            ]) + "\n")
    return path


_TSV_HEADERS = [
    "sample", "n_contigs", "n_dtr", "n_itr",
    "n_graph_circular", "n_skew_coherent", "n_cov_uniform", "n_terminus",
    "n_fragment_links", "n_recon_groups",
    "n_complete", "n_high_quality", "n_partial", "n_fragment",
    "n_pack_dtr", "n_pack_cos", "n_pack_pac", "n_pack_undetermined",
    "n_molecules", "n_mol_circular", "n_mol_complete",
    "n_mol_multi_fragment", "n_mol_fragment",
]


def _save_summary_tsv(row: dict, path: Path) -> None:
    rows: dict[str, dict] = {}
    if path.exists():
        with open(path) as f:
            old_h = f.readline().rstrip("\n").split("\t")
            for line in f:
                cols = line.rstrip("\n").split("\t")
                if cols and cols[0]:
                    rows[cols[0]] = dict(zip(old_h, cols))
    rows[row["sample"]] = {h: str(row.get(h, "")) for h in _TSV_HEADERS}
    with open(path, "w") as f:
        f.write("\t".join(_TSV_HEADERS) + "\n")
        for r in rows.values():
            f.write("\t".join(r.get(h, "") for h in _TSV_HEADERS) + "\n")
