"""Synthetic read-start pileups (SAM) for the rescue benchmark.

The read-level signals (terminus τ and packaging class) are driven by where
reads *start*. To exercise and calibrate them without an aligner, this module
emits synthetic SAM alignment lines whose 5'-start distribution reproduces a
chosen packaging signature:

  - ``none`` : starts spread uniformly on both strands (random shearing);
  - ``cos``  : a forward-strand peak at one genome end and a reverse-strand peak
    at the other (the two single-strand nicks of a cohesive-end genome);
  - ``pac``  : a single forward-strand peak at a fixed pac site (directional
    headful packaging), the rest of the starts spread out;
  - ``DTR``  : terminally redundant / circularly permuted — flat read starts
    (the DTR is a *sequence* feature, detected by ``rescue.termini``).

The emitted lines parse with ``rescue.packaging.iter_sam``; no BAM, aligner or
samtools is needed at test time. This is the dependency-free fragment mode; the
faithful assembly mode instead simulates real Illumina reads (InSilicoSeq / ART),
assembles them (``bench.assemble``) and realigns them (``bench.mapreads``).

Only the standard library is used here.
"""

from __future__ import annotations

import random

_READ_SEQ = "A" * 10
_READ_QUAL = "I" * 10


def _sam_line(qname: str, flag: int, rname: str, pos: int, read_len: int) -> str:
    return "\t".join([
        qname, str(flag), rname, str(max(1, pos)), "60", f"{read_len}M",
        "=", "0", "0", _READ_SEQ, _READ_QUAL,
    ])


def _fwd(qname: str, rname: str, five_prime: int, read_len: int) -> str:
    # Forward read: 5' end is the leftmost mapped base.
    return _sam_line(qname, 0, rname, five_prime, read_len)


def _rev(qname: str, rname: str, five_prime: int, read_len: int) -> str:
    # Reverse read (flag 0x10): 5' end is pos + read_len - 1, so pos is offset.
    return _sam_line(qname, 16, rname, five_prime - read_len + 1, read_len)


def simulate_sam(
    contig_id: str,
    length: int,
    packaging: str = "none",
    *,
    coverage: int = 30,
    read_len: int = 150,
    seed: int = 0,
    peak_frac: float = 0.5,
) -> list[str]:
    """Emit SAM lines for one contig with the given packaging signature.

    ``peak_frac`` is the fraction of reads concentrated at the packaging
    terminus; the remainder are background starts spread across both strands.
    """
    rng = random.Random(seed)
    n_reads = max(1, (coverage * length) // read_len)
    lines: list[str] = []
    i = 0

    def _bg(n: int) -> None:
        nonlocal i
        for _ in range(n):
            pos = rng.randint(1, max(1, length - read_len + 1))
            if rng.random() < 0.5:
                lines.append(_fwd(f"bg{i}", contig_id, pos, read_len))
            else:
                lines.append(_rev(f"bg{i}", contig_id, pos + read_len - 1, read_len))
            i += 1

    if packaging == "cos":
        n_peak = int(n_reads * peak_frac / 2)
        for _ in range(n_peak):
            lines.append(_fwd(f"f{i}", contig_id, 1, read_len)); i += 1
        for _ in range(n_peak):
            lines.append(_rev(f"r{i}", contig_id, length, read_len)); i += 1
        _bg(n_reads - 2 * n_peak)
    elif packaging == "pac":
        n_peak = int(n_reads * peak_frac)
        pac_pos = max(1, length // 3)
        for _ in range(n_peak):
            lines.append(_fwd(f"p{i}", contig_id, pac_pos, read_len)); i += 1
        _bg(n_reads - n_peak)
    else:  # "none" / "DTR" → flat read starts
        _bg(n_reads)
    return lines
