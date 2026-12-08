"""Map simulated reads back to assembled contigs for the rescue benchmark.

To make the benchmark *faithful*, the read-level rescue signals must come from
the same evidence the pipeline uses on real data, not from the known ground
truth. After :mod:`bench.assemble` produces contigs, this module aligns the
simulated reads to them (bwa-mem2 → sorted BAM, exactly as Module 02/04 align)
and derives:

  - a **terminus statistic** (τ, packaging class) from the read-start pileups —
    streamed through :func:`rescue.packaging.terminus_and_packaging`;
  - a **coverage-CV** table in CoverM's column layout, computed from
    ``samtools depth`` so the ``coverage_uniform`` signal fires on even depth —
    without pulling CoverM into the benchmark or writing into the pipeline's
    result directories.

The command builders are pure (unit-testable); the runners are detected and
skippable — a missing bwa-mem2/samtools simply leaves no BAM, and the terminus
and coverage signals are reported as absent, never crashing the benchmark.
"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Iterator, Optional

from phageflow.utils.tools import check_tool, q, run_pipeline, run_silent

_BWA = "bwa-mem2"
_SAMTOOLS = "samtools"


def mapper_available() -> Optional[str]:
    """Return the aligner name if read-mapping is possible, else ``None``."""
    if check_tool(_BWA) and check_tool(_SAMTOOLS):
        return _BWA
    return None


# ── Command builders (pure) ────────────────────────────────────────────────

def build_index_cmd(contigs: Path) -> str:
    return f"{_BWA} index {q(contigs)}"


def build_map_sort_cmd(contigs: Path, r1: Path, r2: Path, bam: Path, *,
                       threads: int) -> str:
    """bwa-mem2 paired-end alignment piped into a coordinate-sorted BAM."""
    return (
        f"{_BWA} mem -t {threads} {q(contigs)} {q(r1)} {q(r2)} "
        f"| {_SAMTOOLS} sort -@ {threads} -o {q(bam)} -"
    )


def build_index_bam_cmd(bam: Path) -> str:
    return f"{_SAMTOOLS} index {q(bam)}"


def build_depth_cmd(bam: Path, out_tsv: Path) -> str:
    # -a: report every position (including zero depth) of referenced contigs,
    # so covered-base breadth and depth variance are exact.
    return f"{_SAMTOOLS} depth -a {q(bam)} > {q(out_tsv)}"


# ── Runners (detected / skippable) ──────────────────────────────────────────

def map_reads(r1: Path, r2: Path, contigs: Path, bam: Path, *,
              threads: int = 4, log_file: Optional[Path] = None) -> Optional[Path]:
    """Align *r1*/*r2* to *contigs* → coordinate-sorted, indexed BAM.

    Returns the BAM path, or ``None`` if the aligner is missing or any step
    fails (the benchmark then proceeds without read-level signals).
    """
    if mapper_available() is None:
        return None
    contigs, r1, r2, bam = Path(contigs), Path(r1), Path(r2), Path(bam)
    bam.parent.mkdir(parents=True, exist_ok=True)
    try:
        run_silent(build_index_cmd(contigs), log_file=log_file, check=True,
                   shell=True)
        run_pipeline(build_map_sort_cmd(contigs, r1, r2, bam, threads=threads),
                     log_file=log_file, check=True)
        run_silent(build_index_bam_cmd(bam), log_file=log_file, check=True,
                   shell=True)
    except Exception:  # noqa: BLE001 — mapping failure is non-fatal to the run
        return None
    if not bam.exists() or bam.stat().st_size == 0:
        return None
    return bam


def stream_sam(bam: Path, threads: int) -> Iterator[str]:
    """Yield SAM alignment lines from ``samtools view`` of a sorted BAM.

    Mirrors ``modules.rescue_signals._stream_sam`` so the benchmark consumes the
    BAM through the identical streaming path the pipeline uses.
    """
    proc = subprocess.Popen(
        [_SAMTOOLS, "view", "-@", str(threads), str(bam)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
    )
    try:
        assert proc.stdout is not None
        yield from proc.stdout
    finally:
        if proc.stdout is not None:
            proc.stdout.close()
        proc.wait()


def _aggregate_depth(depth_tsv: Path) -> dict[str, dict]:
    """Fold ``samtools depth -a`` output into per-contig mean/variance/breadth."""
    acc: dict[str, dict] = {}
    with open(depth_tsv) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            contig = parts[0]
            try:
                d = int(parts[2])
            except ValueError:
                continue
            a = acc.get(contig)
            if a is None:
                a = acc[contig] = {"n": 0, "sum": 0, "sumsq": 0, "covered": 0}
            a["n"] += 1
            a["sum"] += d
            a["sumsq"] += d * d
            if d > 0:
                a["covered"] += 1
    return acc


def coverage_tsv_from_bam(bam: Path, lengths: dict[str, int], out_tsv: Path, *,
                          threads: int = 4,
                          log_file: Optional[Path] = None) -> Optional[Path]:
    """Write a CoverM-layout coverage TSV computed from the BAM.

    Columns match what :func:`modules.coverage._parse_coverage` reads
    (``Contig``/``Mean``/``Trimmed Mean``/``Covered Bases``/``Variance``), so the
    ``coverage_uniform`` signal (CV = √variance / mean) is derived from the real
    mapped depth. Returns the TSV path, or ``None`` on failure.
    """
    bam, out_tsv = Path(bam), Path(out_tsv)
    depth_tsv = out_tsv.with_suffix(".depth.tsv")
    try:
        run_pipeline(build_depth_cmd(bam, depth_tsv), log_file=log_file,
                     check=True)
    except Exception:  # noqa: BLE001
        return None
    if not depth_tsv.exists():
        return None

    acc = _aggregate_depth(depth_tsv)
    with open(out_tsv, "w") as f:
        f.write("Contig\tMean\tTrimmed Mean\tCovered Bases\tVariance\n")
        for contig in lengths:
            a = acc.get(contig)
            if a is None or a["n"] == 0:
                continue
            mean = a["sum"] / a["n"]
            var = max(0.0, a["sumsq"] / a["n"] - mean * mean)
            f.write(f"{contig}\t{mean:.6f}\t{mean:.6f}\t{a['covered']}\t{var:.6f}\n")
    return out_tsv
