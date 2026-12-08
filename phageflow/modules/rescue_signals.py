"""PhageFlow Module RS — rescue signals (v0, short-read-only).

Goal: for every assembled contig, measure four *orthogonal* signals of genome
completeness / circularity and report them in one auditable table. This is the
measurement layer of PhageFlow's packaging-aware multi-evidence genome-rescue
methodology; the calibrated rescue-confidence score and fragment reconciliation
are built on top of this table in later releases.

The four signals, each failing for different reasons, are:

  1. Terminal redundancy (DTR/ITR) of the contig sequence — the primary
     sequence-only completeness indicator (Nayfach et al. 2021, CheckV).
  2. Cumulative GC-skew two-domain coherence — a complete genome with one
     origin/terminus shows few skew reversals (Grigoriev 1998, NAR 26:2286).
  3. Assembly-graph topology — a complete circular genome that failed to
     linearise often survives as a closed graph component (cf. Phables,
     Mallawaarachchi et al. 2023, but computed here Gurobi-free).
  4. Coverage uniformity (CV) — reused from Module 04 (CoverM).

All computation is native Python (no new dependency, no dedicated
environment). This module is read-only with respect to the rest of the
pipeline: it consumes assembly (03) and coverage (04) outputs and never
alters the contig set, so it can be run at any time without affecting
downstream modules.

Inputs (resolved from standard paths when not given explicitly)
  contigs : work/03_assembly/{sample}_contigs.fasta
  gfa     : work/03_assembly/{sample}_spades/assembly_graph.gfa   (optional)
  coverage: work/04_coverage/{sample}/{sample}_coverage.tsv       (optional)

Output
  work/rescue_signals/{sample}/{sample}_rescue_signals.tsv
  reports/rescue_signals/{sample}/rescue_signals_summary.tsv
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional

from rich.panel import Panel
from rich.progress import (
    BarColumn, MofNCompleteColumn, Progress, SpinnerColumn,
    TextColumn, TimeElapsedColumn,
)

from phageflow.rescue.signals import compute_rescue_signals, write_signals_tsv
from phageflow.utils.config import Config
from phageflow.utils.logger import console, log_info, log_step, log_warn
from phageflow.utils.tools import mkdirs

STEP = "rescue_signals"

# A contig is a "complete-genome candidate" for v0 reporting when at least this
# many orthogonal signals agree. This is a reporting cut, not a classifier.
_MIN_SIGNALS_CANDIDATE = 2


def run(
    cfg:       Config,
    sample_id: str,
    contigs:   Optional[Path] = None,
    gfa:       Optional[Path] = None,
    coverage:  Optional[Path] = None,
    min_len:   int = 1,
    force:     bool = False,
) -> Path:
    """Measure rescue signals for one sample's contigs.

    Returns the path to the per-contig rescue-signals TSV.
    """
    contigs = Path(contigs) if contigs else (
        cfg.results("03_assembly") / f"{sample_id}_contigs.fasta"
    )
    gfa = Path(gfa) if gfa else (
        cfg.results("03_assembly") / f"{sample_id}_spades" / "assembly_graph.gfa"
    )
    coverage = Path(coverage) if coverage else (
        cfg.results("04_coverage") / sample_id / f"{sample_id}_coverage.tsv"
    )

    out_dir = cfg.results(STEP) / sample_id
    rpt_dir = cfg.reports(STEP) / sample_id
    mkdirs(out_dir, rpt_dir)
    signals_tsv = out_dir / f"{sample_id}_rescue_signals.tsv"

    log_step(f"Module RS — rescue signals  [{sample_id}]")
    log_info(f"  Contigs  : {contigs}")
    log_info(f"  Graph    : {gfa}  {'(present)' if gfa.exists() else '(absent — graph signal skipped)'}")
    log_info(f"  Coverage : {coverage}  {'(present)' if coverage.exists() else '(absent — CV signal skipped)'}")

    if signals_tsv.exists() and signals_tsv.stat().st_size > 0 and not force:
        log_info("  Already computed — skipping  (--force to re-run)")
        return signals_tsv

    if not contigs.exists() or contigs.stat().st_size == 0:
        log_warn("  Contigs file empty or missing — nothing to measure")
        signals_tsv.write_text("\t".join([
            "contig", "length", "terminal_repeat_kind", "terminal_repeat_len",
            "gc_skew_sign_changes", "gc_skew_amplitude", "gc_content",
            "coverage_cv", "graph_circular", "n_signals", "signals",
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
        task = progress.add_task("Measuring orthogonal rescue signals…", total=2)
        rows = compute_rescue_signals(
            contigs,
            gfa_path=gfa if gfa.exists() else None,
            coverage_tsv=coverage if coverage.exists() else None,
            min_len=min_len,
        )
        progress.advance(task)
        write_signals_tsv(rows, signals_tsv)
        stats = _summarize(rows)
        _save_summary_tsv({**stats, "sample": sample_id},
                          rpt_dir / "rescue_signals_summary.tsv")
        progress.advance(task)

    _print_completion_panel(sample_id, signals_tsv, rpt_dir, stats, gfa.exists(), coverage.exists())
    log_step(f"Module RS completed ✓  [{sample_id}]")
    return signals_tsv


def _summarize(rows: list) -> dict:
    n = len(rows)
    n_dtr = sum(1 for r in rows if r.terminal_repeat_kind == "DTR")
    n_itr = sum(1 for r in rows if r.terminal_repeat_kind == "ITR")
    n_graph_circ = sum(1 for r in rows if r.graph_circular is True)
    n_skew = sum(1 for r in rows if r.gc_skew_sign_changes <= 2)
    n_cv = sum(1 for r in rows if r.coverage_cv is not None and r.coverage_cv <= 1.0)
    n_candidate = sum(1 for r in rows if r.n_signals >= _MIN_SIGNALS_CANDIDATE)
    return {
        "n_contigs":        str(n),
        "n_dtr":            str(n_dtr),
        "n_itr":            str(n_itr),
        "n_graph_circular": str(n_graph_circ),
        "n_skew_coherent":  str(n_skew),
        "n_cov_uniform":    str(n_cv),
        "n_candidates":     str(n_candidate),
    }


def _print_completion_panel(sample_id, signals_tsv, rpt_dir, stats, have_gfa, have_cov) -> None:
    graph_line = (f"{stats['n_graph_circular']} contigs"
                  if have_gfa else "[dim]graph absent[/dim]")
    cov_line = (f"{stats['n_cov_uniform']} contigs"
                if have_cov else "[dim]coverage absent[/dim]")
    lines = [
        "[bold]Rescue signals (orthogonal evidence)[/bold]",
        f"  [cyan]Contigs measured     :[/cyan] {stats['n_contigs']}",
        f"  [cyan]Terminal repeat DTR  :[/cyan] {stats['n_dtr']} contigs",
        f"  [cyan]Terminal repeat ITR  :[/cyan] {stats['n_itr']} contigs",
        f"  [cyan]GC-skew coherent     :[/cyan] {stats['n_skew_coherent']} contigs (≤2 reversals)",
        f"  [cyan]Graph circular       :[/cyan] {graph_line}",
        f"  [cyan]Coverage uniform     :[/cyan] {cov_line} (CV ≤ 1.0)",
        "",
        f"  [bold green]Complete-genome candidates (≥{_MIN_SIGNALS_CANDIDATE} signals) :"
        f"[/bold green] {stats['n_candidates']}",
        "",
        "[bold]Output[/bold]",
        f"  Signals TSV : {signals_tsv}",
        f"  Summary     : {rpt_dir / 'rescue_signals_summary.tsv'}",
    ]
    console.print(Panel(
        "\n".join(lines),
        title=f"[bold cyan]Rescue signals — {sample_id}[/bold cyan]",
        border_style="cyan", padding=(0, 2), width=120,
    ))


_TSV_HEADERS = [
    "sample", "n_contigs", "n_dtr", "n_itr",
    "n_graph_circular", "n_skew_coherent", "n_cov_uniform", "n_candidates",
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
