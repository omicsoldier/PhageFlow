"""Assembly wrapper for the rescue benchmark (victus-side).

Assembles simulated reads into contigs with SPAdes, mirroring the invocation of
PhageFlow's Module 03 (standard SPAdes; optionally metaviralSPAdes) so the
benchmark rescues contigs produced the same way the pipeline produces them. The
command builder is pure for unit testing; the runner is detected and skippable
and returns the ``contigs.fasta`` / ``assembly_graph.gfa`` SPAdes writes.
"""

from __future__ import annotations

import shutil
from pathlib import Path
from typing import Optional

from phageflow.utils.tools import check_tool, run_silent

_SPADES = "spades.py"


def spades_available() -> bool:
    return check_tool(_SPADES)


def build_spades_cmd(
    r1: Path, r2: Path, out_dir: Path, *,
    threads: int, memory_gb: int,
    kmers: Optional[str] = None, metaviral: bool = False,
) -> list[str]:
    """SPAdes paired-end command; ``--metaviral`` selects metaviralSPAdes.

    ``--only-assembler`` skips BayesHammer read error-correction: that stage fits
    a k-mer coverage model that **fails on simulated reads** ("Invalid kmer
    coverage histogram", SPAdes exit 64), and correction is unnecessary for the
    (near error-free) benchmark reads anyway. ``kmers`` is omitted by default so
    SPAdes auto-selects a valid k set for the read length (a fixed 127 exceeds
    the ~126 bp reads some simulators emit).
    """
    cmd = [_SPADES]
    if metaviral:
        cmd.append("--metaviral")
    cmd += [
        "--pe1-1", str(r1), "--pe1-2", str(r2),
        "--only-assembler", "--phred-offset", "33",
        "-t", str(threads), "-m", str(memory_gb), "-o", str(out_dir),
    ]
    if kmers:
        cmd += ["-k", kmers]
    return cmd


# Fallback k-mer ladder for low-coverage retries. SPAdes auto-selects a k set
# that, at very low coverage, reaches a large k (e.g. 55) whose per-k-mer depth
# is too thin to fit the coverage model → "Invalid kmer coverage histogram"
# (spades-core, OS return 64). Retrying with successively smaller top-k raises
# the per-k-mer depth and lets low-coverage libraries assemble (into fragments),
# instead of being dropped entirely.
_K_FALLBACKS = ("21,33", "21")


def _k_attempts(kmers: Optional[str]) -> list[Optional[str]]:
    """k-mer settings to try in order; explicit ``kmers`` disables fallback."""
    if kmers is not None:
        return [kmers]
    return [None, *_K_FALLBACKS]


def assemble(
    r1: Path, r2: Path, out_dir: Path, *,
    threads: int = 4, memory_gb: int = 16,
    kmers: Optional[str] = None, metaviral: bool = False,
    log_file: Optional[Path] = None, force: bool = False,
) -> Optional[tuple[Path, Optional[Path]]]:
    """Assemble *r1*/*r2* into contigs; return ``(contigs, gfa_or_None)`` or None.

    On failure with auto-selected k (``kmers=None``), retries with a smaller
    top-k (see :data:`_K_FALLBACKS`) so low-coverage libraries that break the
    SPAdes coverage model still assemble rather than being skipped.
    """
    out_dir = Path(out_dir)
    contigs = out_dir / "contigs.fasta"

    for attempt_k in _k_attempts(kmers):
        if out_dir.exists():
            shutil.rmtree(out_dir, ignore_errors=True)
        out_dir.mkdir(parents=True, exist_ok=True)

        cmd = build_spades_cmd(r1, r2, out_dir, threads=threads,
                               memory_gb=memory_gb, kmers=attempt_k,
                               metaviral=metaviral)
        try:
            run_silent(cmd, log_file=log_file, check=True)
        except Exception:  # noqa: BLE001 — try a smaller k, else give up
            continue

        if contigs.exists() and contigs.stat().st_size > 0:
            gfa = out_dir / "assembly_graph.gfa"
            return contigs, (gfa if gfa.exists() else None)

    return None
