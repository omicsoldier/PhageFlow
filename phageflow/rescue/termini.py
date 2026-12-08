"""Terminal redundancy detection — direct (DTR) and inverted (ITR) repeats.

A complete, circularly-permuted or terminally-redundant phage genome that
has been assembled into a *linear* contig carries a copy of one terminus at
the other end. Two mutually exclusive geometries occur:

  DTR (direct terminal repeat)
      The first ``L`` bp of the contig are identical to the last ``L`` bp,
      in the same orientation::

          5'- R ........ M ........ R -3'
              └── seq[:L] == seq[-L:]

      DTRs arise from headful/pac or direct-terminal-repeat packaging and
      from the double-counting of the overlap when a circular genome is
      linearised by the assembler. A DTR is the single most reliable
      sequence-only indicator that a contig represents a *complete* genome
      (Nayfach et al. 2021, Nat Biotechnol 39:578 — CheckV).

  ITR (inverted terminal repeat)
      The last ``L`` bp are the reverse complement of the first ``L`` bp::

          seq[:L] == revcomp(seq[-L:])

      ITRs are characteristic of several linear-genome packaging strategies
      (e.g. Podoviridae/*Autographiviridae*-like, some *Tectiviridae*).
      An ITR indicates a complete *linear* genome rather than a circular one.

Method (v0)
-----------
Seed-and-extend, exact match only:

1. Take a short seed from the 5' end (``seed_len`` bp, default 20).
2. Find the right-most occurrence of that seed in the 3' half of the contig
   (for DTR) or of its reverse complement (for ITR).
3. From that anchor, verify that the full prefix equals the full candidate
   suffix (or its reverse complement). The candidate repeat length is
   ``len(seq) - anchor_index``.
4. Accept only repeats of at least ``min_len`` and at most ``max_len`` bp.

Exact matching keeps v0 deterministic and trivially testable. Mismatch-
tolerant extension (for sequencing error in the repeat) is deferred to a
later PR, where it is calibrated against simulated genomes.

Only the standard library is used.
"""

from __future__ import annotations

from typing import NamedTuple, Optional

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Guard against pathological inputs: a repeat longer than half the contig
# would mean the two copies overlap, which is not a terminal redundancy.
_MAX_FRACTION = 0.45


class TerminalRepeat(NamedTuple):
    """Result of terminal-redundancy detection.

    kind   : ``"DTR"``, ``"ITR"`` or ``None`` (no terminal repeat found).
    length : repeat length in bp (0 when ``kind`` is ``None``).
    """

    kind: Optional[str]
    length: int


def revcomp(seq: str) -> str:
    """Reverse complement of a nucleotide string (IUPAC ACGTN, any case)."""
    return seq.translate(_COMPLEMENT)[::-1]


def _cap(best: int, max_len: int) -> int:
    """Apply the optional ``max_len`` cap (callers treat it as 'at least')."""
    return max_len if (max_len and best > max_len) else best


def _longest_dtr(seq: str, seed_len: int, min_len: int, max_len: int) -> int:
    """Longest ``L`` with ``seq[:L] == seq[-L:]`` (direct terminal repeat).

    Seed-and-extend: anchor the 5' seed to its occurrences in the 3' half
    (past the midpoint, so the two copies cannot overlap), and verify the full
    prefix equals the corresponding suffix.
    """
    n = len(seq)
    if n < 2 * min_len:
        return 0
    seed = seq[:seed_len]
    search_start = max(seed_len, n // 2)
    best = 0
    idx = seq.find(seed, search_start)
    while idx != -1:
        cand = n - idx  # suffix anchored at idx has this length
        if min_len <= cand <= int(n * _MAX_FRACTION) and seq[:cand] == seq[idx:]:
            if cand > best:
                best = cand
        idx = seq.find(seed, idx + 1)
    return _cap(best, max_len)


def _longest_itr(seq: str, min_len: int, max_len: int) -> int:
    """Longest ``L`` with ``seq[:L] == revcomp(seq[-L:])`` (inverted repeat).

    ``revcomp(seq)[:L]`` equals ``revcomp(seq[-L:])``, so an ITR is exactly the
    longest common prefix between the contig and its own reverse complement.
    Prefix equality is monotone, so that common-prefix length is the answer.
    """
    n = len(seq)
    if n < 2 * min_len:
        return 0
    rc = revcomp(seq)
    limit = int(n * _MAX_FRACTION)
    lcp = 0
    for a, b in zip(seq, rc):
        if a != b:
            break
        lcp += 1
        if lcp >= limit:
            break
    if lcp < min_len:
        return 0
    return _cap(lcp, max_len)


def terminal_repeat(
    seq: str,
    seed_len: int = 20,
    min_len: int = 20,
    max_len: int = 0,
) -> TerminalRepeat:
    """Detect a direct or inverted terminal repeat in ``seq``.

    Parameters
    ----------
    seq      : contig sequence (ACGTN, any case; non-ACGT bytes are kept and
               simply will not match, which is the safe behaviour).
    seed_len : length of the 5' seed used to anchor the search (bp).
    min_len  : minimum accepted repeat length (bp). Repeats shorter than this
               are too short to be specific and are ignored.
    max_len  : optional cap on reported length (0 = no cap).

    Returns
    -------
    TerminalRepeat(kind, length). DTR takes precedence over ITR when both are
    present at the same or greater length, because true circular genomes
    present as DTRs; a contig showing both of equal length is reported as DTR.
    """
    seq = seq.strip().upper()
    n = len(seq)
    if n < 2 * min_len or seed_len < 4 or seed_len > n:
        return TerminalRepeat(None, 0)

    dtr = _longest_dtr(seq, seed_len, min_len, max_len)
    itr = _longest_itr(seq, min_len, max_len)

    if dtr >= itr and dtr >= min_len:
        return TerminalRepeat("DTR", dtr)
    if itr >= min_len:
        return TerminalRepeat("ITR", itr)
    return TerminalRepeat(None, 0)
