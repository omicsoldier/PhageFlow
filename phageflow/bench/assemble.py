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
    kmers: str = "21,33,55,77,99,127", metaviral: bool = False,
) -> list[str]:
    """SPAdes paired-end command; ``--metaviral`` selects metaviralSPAdes."""
    cmd = [_SPADES]
    if metaviral:
        cmd.append("--metaviral")
    cmd += [
        "--pe1-1", str(r1), "--pe1-2", str(r2),
        "-k", kmers, "--phred-offset", "33",
        "-t", str(threads), "-m", str(memory_gb), "-o", str(out_dir),
    ]
    return cmd


def assemble(
    r1: Path, r2: Path, out_dir: Path, *,
    threads: int = 4, memory_gb: int = 16,
    kmers: str = "21,33,55,77,99,127", metaviral: bool = False,
    log_file: Optional[Path] = None, force: bool = False,
) -> Optional[tuple[Path, Optional[Path]]]:
    """Assemble *r1*/*r2* into contigs; return ``(contigs, gfa_or_None)`` or None."""
    out_dir = Path(out_dir)
    if force and out_dir.exists():
        shutil.rmtree(out_dir, ignore_errors=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    cmd = build_spades_cmd(r1, r2, out_dir, threads=threads, memory_gb=memory_gb,
                           kmers=kmers, metaviral=metaviral)
    try:
        run_silent(cmd, log_file=log_file, check=True)
    except Exception:  # noqa: BLE001 — assembly failure is non-fatal to the run
        return None

    contigs = out_dir / "contigs.fasta"
    if not contigs.exists() or contigs.stat().st_size == 0:
        return None
    gfa = out_dir / "assembly_graph.gfa"
    return contigs, (gfa if gfa.exists() else None)
