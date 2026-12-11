"""PhageFlow Module 04 — Coverage profiling and validation.

Goal: map post-host-removal reads to the assembled contigs to compute
per-contig coverage metrics before viral identification. Provides early
warning of assembly quality issues and identifies contigs with suspiciously
high or low coverage.

This module runs AFTER assembly (03) and BEFORE viral identification (04).
It does not filter or remove any contigs — it only reports metrics and
warns when coverage patterns suggest problems.

Rationale
---------
Coverage profiling before viral ID provides three benefits:

1. Assembly quality assessment
   Fragmented assemblies (N50 < 5 kb) benefit from coverage context:
   a contig with high coverage but short length may be a real viral
   element, while a long contig with near-zero coverage is likely an
   assembly artifact. Roux et al. 2017 (Nature 537:689).

2. Ultra-high coverage detection
   In purified phage preparations, coverage > 1000x can degrade SPAdes
   assembly quality due to accumulation of systematic errors in de Bruijn
   graph traversal. Wick et al. 2021 (Genome Biol 22:241).
   Contigs with coverage > max_coverage_warn are flagged for review.

3. Multi-genome mixture detection
   Discrete coverage peaks suggest multiple phages co-purified.
   A bimodal coverage distribution (e.g. 500x and 2000x) indicates
   at least two distinct genomes in the sample.

Tool: CoverM contig (Woodcroft et al. 2023, github.com/wwood/CoverM)
  --coupled       : paired-end reads (bwa-mem2 internal alignment)
  --reference     : assembled contigs FASTA
  Methods computed:
    mean           : average depth across all positions
    trimmed_mean   : mean after removing top/bottom 5% positions
                     (robust to terminal artifacts in phage genomes)
    covered_bases  : positions covered at >= 1x (for breadth calculation)
    variance       : depth variance (high CV = uneven = possible chimera)

  Trimmed mean rationale: phage terminal repeats (DTR/ITR) are assembled
  twice and may appear at double depth at contig ends, inflating mean
  coverage. Trimmed mean (5-95%%) is more representative of true genome
  coverage. Bankevich et al. 2012 (J Comput Biol 19:455).

Coverage thresholds
-------------------
  min_coverage_warn   : contigs with mean < 5x flagged (assembly artifact)
  max_coverage_warn   : contigs with mean > 1000x flagged (ultra-high coverage)
  min_breadth_warn    : contigs with breadth < 80% flagged (uncovered regions)
  cv_warn             : CV > 2.0 flagged (highly uneven — possible chimera)
                        CV = std / mean

Output
------
  results/04_coverage/{sample_id}/
    {sample_id}_coverage.tsv   : per-contig coverage metrics
  reports/04_coverage/{sample_id}/
    coverage_summary.tsv       : module-level statistics
    {sample_id}_coverage.log   : CoverM log
"""

from __future__ import annotations
import math
import shutil
from pathlib import Path

from rich.panel import Panel
from rich.progress import (
    Progress, SpinnerColumn, TextColumn,
    BarColumn, MofNCompleteColumn, TimeElapsedColumn,
)

from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_detail, log_ok, log_warn, console,
)
from phageflow.utils.tools import check_tool, require_tools, run_silent, mkdirs

STEP  = "04_coverage"
TOOLS = ["coverm"]
# samtools is used only to sort+index the BAM that CoverM caches, for the
# read-level rescue signals (termini pileup, paired-end fragment linkage).
# It is optional: when absent, coverage still completes and the BAM step is
# simply skipped.
OPTIONAL_TOOLS = ["samtools"]

# Coverage thresholds
_MIN_COV_WARN    =     5.0   # < 5x → possible artifact
_MAX_COV_WARN    =  1000.0   # > 1000x → ultra-high coverage
_MIN_BREADTH     =     0.80  # < 80% covered → uncovered regions
_CV_WARN         =     2.0   # CV > 2.0 → highly uneven depth

# CoverM alignment filters
_MIN_READ_ID     =    95.0   # minimum read percent identity (%)
_MIN_READ_ALIGNED =   50.0   # minimum read aligned percent (%)


def run(
    cfg:       Config,
    sample_id: str,
    r1:        Path,
    r2:        Path,
    contigs:   Path,
    force:     bool = False,
) -> Path:
    """Compute per-contig coverage metrics for assembled contigs.

    Parameters
    ----------
    r1, r2  : post-host-removal paired reads (from Module 02)
    contigs : NR assembled contigs (from Module 03)

    Returns
    -------
    Path to per-contig coverage TSV
    """
    r1      = Path(r1)
    r2      = Path(r2)
    contigs = Path(contigs)

    out_dir = cfg.results(STEP) / sample_id
    rpt_dir = cfg.reports(STEP) / sample_id
    mkdirs(out_dir, rpt_dir)

    coverage_tsv = out_dir / f"{sample_id}_coverage.tsv"
    log_f        = cfg.log_file(sample_id, "coverage")

    log_step(f"Module 04 — coverage profiling  [{sample_id}]")
    log_info(f"  Contigs : {contigs}")
    log_info(f"  R1      : {r1}")
    log_info(f"  R2      : {r2}")

    if coverage_tsv.exists() and coverage_tsv.stat().st_size > 0 and not force:
        log_info("  Already computed — skipping  (--force to re-run)")
        return coverage_tsv

    if not contigs.exists() or contigs.stat().st_size == 0:
        log_warn("  Contigs file empty — skipping coverage profiling")
        return coverage_tsv

    # One pass over the contigs FASTA: used for the count log here and for
    # breadth (covered_bases / length) during parsing.
    lengths = _contig_lengths(contigs)
    log_info(f"  Contigs : {len(lengths):,} sequences")

    require_tools(*TOOLS)
    active_warnings: list[str] = []

    with Progress(
        SpinnerColumn(spinner_name="dots2"),
        TextColumn("[bold cyan]{task.description:<60}"),
        BarColumn(bar_width=20, complete_style="cyan", finished_style="green"),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
        console=console,
        transient=True,
    ) as progress:
        task = progress.add_task("Initializing...", total=3)

        # ── Step 1: CoverM ────────────────────────────────────────────────────
        progress.update(task, description="[1/3] CoverM  — mapping + coverage metrics")
        bam_cache = out_dir / "_bam_cache"
        _run_coverm(r1, r2, contigs, coverage_tsv, log_f, cfg.threads,
                    bam_cache_dir=bam_cache)
        # Persist the alignment CoverM generated so the read-level rescue
        # signals (Module RS) can reuse it — no second alignment. Best-effort:
        # a missing samtools or cache simply leaves no BAM behind.
        sorted_bam = out_dir / f"{sample_id}_reads.sorted.bam"
        _persist_bam(bam_cache, sorted_bam, cfg.threads, log_f)
        progress.advance(task)

        # ── Step 2: Parse + compute derived metrics ───────────────────────────
        progress.update(task, description="[2/3] Parsing coverage metrics")
        metrics = _parse_coverage(coverage_tsv, lengths=lengths)
        progress.advance(task)

        # ── Step 3: Warn + summarize ──────────────────────────────────────────
        progress.update(task, description="[3/3] Evaluating coverage distribution")
        stats = _evaluate_coverage(metrics, active_warnings)
        _save_summary_tsv(
            {**stats, "sample": sample_id},
            rpt_dir / "coverage_summary.tsv",
        )
        progress.advance(task)

    _print_completion_panel(
        sample_id, coverage_tsv, rpt_dir, stats, active_warnings,
    )
    return coverage_tsv


# ── CoverM runner ─────────────────────────────────────────────────────────────

def _run_coverm(
    r1:            Path,
    r2:            Path,
    contigs:       Path,
    output_tsv:    Path,
    log_f:         Path,
    threads:       int,
    bam_cache_dir: Path | None = None,
) -> None:
    """Run CoverM contig with multiple coverage methods.

    Methods:
      mean          : average depth (includes terminal repeat artifacts)
      trimmed_mean  : robust mean (5-95% trimmed — recommended for phages)
      covered_bases : positions covered ≥ 1x (for breadth computation)
      variance      : depth variance (for CV computation)

    Alignment filters:
      --min-read-percent-identity 95   : high-identity alignments only
      --min-read-aligned-percent 50    : at least 50% of read aligned
    """
    cmd = [
        "coverm", "contig",
        "--coupled", str(r1), str(r2),
        "--reference", str(contigs),
        "--methods", "mean", "trimmed_mean", "covered_bases", "variance",
        "--min-read-percent-identity", str(_MIN_READ_ID),
        "--min-read-aligned-percent",  str(_MIN_READ_ALIGNED),
        "--trim-min", "5",
        "--trim-max", "95",
        "--threads", str(min(threads, 16)),
        "--output-file", str(output_tsv),
    ]
    if bam_cache_dir is not None:
        # CoverM caches the BAM(s) it generates here, so the read-level rescue
        # signals can reuse the alignment instead of re-mapping.
        shutil.rmtree(bam_cache_dir, ignore_errors=True)
        bam_cache_dir.mkdir(parents=True, exist_ok=True)
        cmd += ["--bam-file-cache-directory", str(bam_cache_dir)]
    try:
        run_silent(cmd, log_file=log_f)
        log_ok("  [CoverM] coverage metrics computed")
    except Exception as e:
        log_warn(f"  [CoverM] failed: {e}")


def _persist_bam(
    cache_dir: Path,
    out_bam:   Path,
    threads:   int,
    log_f:     Path,
) -> Path | None:
    """Sort + index the BAM CoverM cached into a stable, indexed path.

    Best-effort and never fatal: returns the sorted BAM path on success, or
    ``None`` when samtools is unavailable or no cached BAM was produced. The
    cache directory is removed afterwards to reclaim disk.
    """
    try:
        if not check_tool("samtools"):
            log_info("  [bam] samtools not installed — read-level signals disabled")
            return None
        if not cache_dir.exists():
            return None
        bams = sorted(cache_dir.glob("*.bam"))
        if not bams:
            log_warn("  [bam] CoverM produced no cached BAM — read-level signals disabled")
            return None

        n = min(threads, 8)
        if len(bams) == 1:
            src = bams[0]
        else:
            # More than one cached BAM (unusual for a single read pair): merge.
            merged = cache_dir / "_merged.bam"
            run_silent(
                ["samtools", "merge", "-f", "-@", str(n), str(merged), *map(str, bams)],
                log_file=log_f,
            )
            src = merged

        run_silent(["samtools", "sort", "-@", str(n), "-o", str(out_bam), str(src)],
                   log_file=log_f)
        run_silent(["samtools", "index", str(out_bam)], log_file=log_f)
        log_ok(f"  [bam] alignment persisted → {out_bam.name}")
        return out_bam
    except Exception as e:  # pragma: no cover - defensive; never abort coverage
        log_warn(f"  [bam] could not persist alignment: {e}")
        return None
    finally:
        shutil.rmtree(cache_dir, ignore_errors=True)


# ── Coverage parsing ──────────────────────────────────────────────────────────

def _parse_coverage(
    coverage_tsv: Path,
    contigs:      Path | None = None,
    lengths:      dict[str, int] | None = None,
) -> list[dict]:
    """Parse CoverM output and compute derived metrics.

    CoverM output columns (--methods mean trimmed_mean covered_bases variance):
      Contig  Mean  Trimmed Mean  Covered Bases  Variance

    Derived metrics:
      breadth : covered_bases / contig_length  (length read from the FASTA)
      cv      : sqrt(variance) / mean  (coefficient of variation)

    Pass a prebuilt ``lengths`` map to avoid re-scanning the FASTA; otherwise a
    ``contigs`` path is scanned once here.
    """
    if not coverage_tsv.exists() or coverage_tsv.stat().st_size == 0:
        return []

    if lengths is None:
        lengths = _contig_lengths(contigs) if contigs else {}

    metrics = []
    with open(coverage_tsv, newline="") as f:
        header = f.readline().rstrip("\n").split("\t")

        # CoverM uses full path as column prefix:
        # "uce01_contigs.fasta/uce01_R1.fastq.gz Mean"
        # Normalize headers by extracting just the metric suffix.
        def _metric(col: str) -> str:
            """Strip file path prefix from CoverM column header."""
            # Longest suffix first: "Trimmed Mean" also ends with "Mean".
            for suffix in ("Trimmed Mean", "Covered Bases", "Variance", "Mean"):
                if col.endswith(suffix):
                    return suffix
            return col
        norm_header = [_metric(h) for h in header]

        for line in f:
            parts = line.rstrip("\n").split("\t")
            if not parts or not parts[0]:
                continue
            row = dict(zip(norm_header, parts))

            contig = parts[0]
            mean_cov  = _safe_float(row.get("Mean",          "0"))
            trimmed   = _safe_float(row.get("Trimmed Mean",  "0"))
            cov_bases = _safe_float(row.get("Covered Bases", "0"))
            variance  = _safe_float(row.get("Variance",      "0"))

            cv = math.sqrt(variance) / mean_cov if mean_cov > 0 else 0.0

            length  = lengths.get(contig, 0)
            breadth = (cov_bases / length) if length > 0 else 0.0

            metrics.append({
                "contig":        contig,
                "mean_cov":      mean_cov,
                "trimmed_mean":  trimmed,
                "covered_bases": int(cov_bases),
                "variance":      variance,
                "cv":            cv,
                "length":        length,
                "breadth":       breadth,
            })

    return metrics


def _contig_lengths(contigs: Path) -> dict[str, int]:
    """Map contig ID (first header token) → sequence length from a FASTA."""
    lengths: dict[str, int] = {}
    if not contigs or not Path(contigs).exists():
        return lengths
    name = None
    n = 0
    with open(contigs) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name = line[1:].split()[0].strip()
                n = 0
            else:
                n += len(line.strip())
    if name is not None:
        lengths[name] = n
    return lengths


def _safe_float(val: str) -> float:
    try:
        return float(val)
    except (ValueError, TypeError):
        return 0.0


# ── Coverage evaluation ───────────────────────────────────────────────────────

def _evaluate_coverage(
    metrics:         list[dict],
    active_warnings: list[str],
) -> dict:
    """Evaluate coverage distribution and emit warnings.

    Returns summary statistics dict.
    """
    if not metrics:
        return {
            "n_contigs": "0", "n_low_cov": "0", "n_high_cov": "0",
            "n_low_breadth": "0", "n_high_cv": "0",
            "median_cov": "0", "max_cov": "0", "min_cov": "0",
        }

    coverages   = [m["mean_cov"]     for m in metrics]
    sorted_covs = sorted(coverages)
    n           = len(coverages)
    median_cov  = sorted_covs[n // 2]
    max_cov     = max(coverages)
    min_cov     = min(coverages)

    n_low_cov    = 0
    n_high_cov   = 0
    n_low_breadth = 0
    n_high_cv    = 0

    for m in metrics:
        mean    = m["mean_cov"]
        cv      = m["cv"]
        breadth = m.get("breadth", 0.0)

        if 0 < breadth < _MIN_BREADTH:
            n_low_breadth += 1

        if mean < _MIN_COV_WARN and mean > 0:
            n_low_cov += 1

        if mean > _MAX_COV_WARN:
            n_high_cov += 1
            # Per-contig line is detail-only (VERBOSE): the summary WARN below
            # already reports the count; one line per high-cov contig saturates
            # the console on viromes with thousands of contigs.
            log_detail(
                f"  [cov] {m['contig']}: {mean:.0f}x — ultra-high coverage. "
                "Possible concatemer or sequencing artifact."
            )

        if cv > _CV_WARN and mean > 10:
            n_high_cv += 1
            log_warn(
                f"  [cov] {m['contig']}: CV={cv:.2f} — highly uneven depth. "
                "Possible chimeric assembly or terminal repeat artifact."
            )

    # Summary warnings
    if n_low_cov > 0:
        pct = n_low_cov / n * 100
        msg = (
            f"{n_low_cov}/{n} contigs ({pct:.1f}%) have mean coverage "
            f"< {_MIN_COV_WARN}x — likely assembly artifacts or very low abundance."
        )
        log_warn(f"  [cov] {msg}")
        active_warnings.append(msg)

    if n_high_cov > 0:
        msg = (
            f"{n_high_cov}/{n} contigs have mean coverage "
            f"> {_MAX_COV_WARN:.0f}x — ultra-high coverage. "
            "Consider checking for concatemers in quality module."
        )
        log_warn(f"  [cov] {msg}")
        active_warnings.append(msg)

    if n_high_cv > 0:
        msg = (
            f"{n_high_cv}/{n} contigs have CV > {_CV_WARN} — "
            "uneven depth. Review assembly graph for chimeric contigs."
        )
        log_warn(f"  [cov] {msg}")
        active_warnings.append(msg)

    if n_low_breadth > 0:
        msg = (
            f"{n_low_breadth}/{n} contigs have breadth < {_MIN_BREADTH:.0%} — "
            "uncovered regions; possible assembly gaps or chimeras."
        )
        log_warn(f"  [cov] {msg}")
        active_warnings.append(msg)

    log_ok(
        f"  [cov] median={median_cov:.0f}x  "
        f"min={min_cov:.0f}x  max={max_cov:.0f}x  "
        f"n={n:,}"
    )

    return {
        "n_contigs":    str(n),
        "n_low_cov":    str(n_low_cov),
        "n_high_cov":   str(n_high_cov),
        "n_low_breadth": str(n_low_breadth),
        "n_high_cv":    str(n_high_cv),
        "median_cov":   f"{median_cov:.1f}",
        "max_cov":      f"{max_cov:.1f}",
        "min_cov":      f"{min_cov:.1f}",
    }


# ── Completion panel ──────────────────────────────────────────────────────────

def _print_completion_panel(
    sample_id:       str,
    coverage_tsv:    Path,
    rpt_dir:         Path,
    stats:           dict,
    active_warnings: list[str],
) -> None:
    lines = [
        "[bold]Coverage summary[/bold]",
        f"  [cyan]Contigs profiled :[/cyan] {stats.get('n_contigs', '0')}",
        f"  [cyan]Median coverage  :[/cyan] {stats.get('median_cov', '?')}x",
        f"  [cyan]Range            :[/cyan] {stats.get('min_cov', '?')}x – {stats.get('max_cov', '?')}x",
        f"  [cyan]Low cov (<{_MIN_COV_WARN:.0f}x)  :[/cyan] {stats.get('n_low_cov', '0')} contigs",
        f"  [cyan]High cov (>{_MAX_COV_WARN:.0f}x):[/cyan] {stats.get('n_high_cov', '0')} contigs",
        f"  [cyan]Low breadth (<{_MIN_BREADTH:.0%}):[/cyan] {stats.get('n_low_breadth', '0')} contigs",
        f"  [cyan]High CV (>{_CV_WARN})  :[/cyan] {stats.get('n_high_cv', '0')} contigs",
        "",
        "[bold]Output[/bold]",
        f"  Coverage TSV : {coverage_tsv}",
        f"  Summary      : {rpt_dir / 'coverage_summary.tsv'}",
    ]
    if active_warnings:
        lines += ["", "[bold yellow]Warnings[/bold yellow]"]
        lines += [f"  [yellow]⚠ {w}[/yellow]" for w in active_warnings]

    console.print(Panel(
        "\n".join(lines),
        title=f"[bold cyan]Coverage profiling — {sample_id}[/bold cyan]",
        border_style="cyan", padding=(0, 2), width=120,
    ))


# ── TSV summary ───────────────────────────────────────────────────────────────

_TSV_HEADERS = [
    "sample", "n_contigs", "n_low_cov", "n_high_cov",
    "n_low_breadth", "n_high_cv",
    "median_cov", "max_cov", "min_cov",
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
