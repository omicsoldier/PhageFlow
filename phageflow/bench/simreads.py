"""Illumina read simulation for the rescue benchmark (victus-side).

Wraps an external short-read simulator so the benchmark can produce realistic
paired FASTQ from a ground-truth genome, then assemble them (``bench.assemble``)
into the fragmented contigs the rescue subsystem is meant to rescue. Two
simulators are supported, preferring InSilicoSeq (pure-Python, pip-installable
into the main environment — no dedicated env):

  - **InSilicoSeq** (`iss generate`) — error model from real Illumina runs;
  - **ART** (`art_illumina`) — the classic simulator, if already installed.

Both are detected at run time and the benchmark degrades gracefully when neither
is present (the harness falls back to deterministic fragmentation). The command
builders are pure functions so they are unit-testable without the tools.
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional

from phageflow.utils.tools import check_tool, run_silent

_ISS = "iss"
_ART = "art_illumina"
# InSilicoSeq's built-in models emit ~126 bp (HiSeq); used to convert a target
# fold-coverage into a read count.
_ISS_READ_LEN = 126


def simulator_available() -> Optional[str]:
    """Return the preferred installed simulator name (``"iss"``/``"art"``) or None."""
    if check_tool(_ISS):
        return "iss"
    if check_tool(_ART):
        return "art"
    return None


def reads_for_coverage(coverage: float, genome_len: int, read_len: int) -> int:
    """Total read count for a target fold-coverage: cov·len / read_len.

    InSilicoSeq's ``--n_reads`` is the **total** number of reads (both mates),
    and sequenced bases = n_reads · read_len, so coverage = n_reads·read_len /
    genome_len. Earlier this divided by ``2·read_len`` and delivered only half
    the requested coverage, starving low-coverage assemblies.
    """
    return max(1, int(coverage * genome_len / read_len))


def build_iss_cmd(
    genome_fa: Path, out_prefix: Path, *,
    n_reads: int, model: str = "hiseq", cpus: int = 1, seed: int = 0,
) -> list[str]:
    """InSilicoSeq command; outputs ``{prefix}_R1.fastq.gz`` / ``_R2.fastq.gz``."""
    return [
        _ISS, "generate", "--genomes", str(genome_fa), "--model", model,
        "--n_reads", str(n_reads), "--cpus", str(cpus), "--seed", str(seed),
        "--compress", "--output", str(out_prefix),
    ]


def build_art_cmd(
    genome_fa: Path, out_prefix: Path, *,
    fold_coverage: float, read_len: int = 150,
    mean_frag: int = 350, frag_sd: int = 50, seed: int = 0,
) -> list[str]:
    """ART command (HS25 paired); outputs ``{prefix}1.fq`` / ``{prefix}2.fq``."""
    return [
        _ART, "-ss", "HS25", "-i", str(genome_fa), "-p",
        "-l", str(read_len), "-f", str(fold_coverage),
        "-m", str(mean_frag), "-s", str(frag_sd),
        "-rs", str(seed), "-na", "-o", str(out_prefix),
    ]


def simulate_reads(
    genome_fa: Path, out_prefix: Path, *,
    tool: str, coverage: float, genome_len: int,
    read_len: int = 150, seed: int = 0, cpus: int = 1,
    log_file: Optional[Path] = None,
) -> Optional[tuple[Path, Path]]:
    """Simulate paired reads with *tool*; return ``(r1, r2)`` or None on failure."""
    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    if tool == "iss":
        n_reads = reads_for_coverage(coverage, genome_len, _ISS_READ_LEN)
        cmd = build_iss_cmd(genome_fa, out_prefix, n_reads=n_reads, cpus=cpus, seed=seed)
        r1 = Path(f"{out_prefix}_R1.fastq.gz")
        r2 = Path(f"{out_prefix}_R2.fastq.gz")
    elif tool == "art":
        cmd = build_art_cmd(genome_fa, out_prefix, fold_coverage=coverage,
                            read_len=read_len, seed=seed)
        r1 = Path(f"{out_prefix}1.fq")
        r2 = Path(f"{out_prefix}2.fq")
    else:
        return None

    try:
        run_silent(cmd, log_file=log_file, check=True)
    except Exception:  # noqa: BLE001 — simulator failure is non-fatal to the run
        return None
    if r1.exists() and r2.exists():
        return r1, r2
    return None
