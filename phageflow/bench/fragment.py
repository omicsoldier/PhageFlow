"""Fragment a ground-truth genome into contigs with known completeness labels.

Short-read assemblies of phages are frequently fragmented — the problem the
rescue subsystem addresses. To benchmark rescue we take a known genome and cut
it into pieces, recording for each piece whether it is the *complete* genome
(a single full-length fragment) or a partial fragment, plus the fraction of the
genome it covers. These labels are the ground truth the confidence score is
calibrated against.

Only the standard library is used here.
"""

from __future__ import annotations

import random
from pathlib import Path
from typing import NamedTuple


class Fragment(NamedTuple):
    """One assembled-contig stand-in with its ground-truth completeness."""

    id: str
    seq: str
    source_id: str
    is_complete: bool           # True only for a single full-length fragment
    completeness_truth: float   # len(fragment) / len(genome), in (0, 1]


def fragment_genome(
    genome_seq: str,
    source_id: str,
    n_fragments: int = 1,
    *,
    seed: int = 0,
    min_len: int = 1,
) -> list[Fragment]:
    """Cut *genome_seq* into ``n_fragments`` contigs with ground-truth labels.

    ``n_fragments <= 1`` yields a single complete fragment (``is_complete`` True,
    completeness 1.0). Otherwise the genome is cut at random interior positions
    into contiguous pieces, each labelled incomplete with its covered fraction.
    Pieces shorter than ``min_len`` are dropped.
    """
    L = len(genome_seq)
    if n_fragments <= 1:
        return [Fragment(f"{source_id}_frag1", genome_seq, source_id, True, 1.0)]

    if L > n_fragments:
        rng = random.Random(seed)
        cuts = sorted(rng.sample(range(1, L), n_fragments - 1))
    else:  # genome too short to sample distinct cuts — space them evenly
        cuts = [(i * L) // n_fragments for i in range(1, n_fragments)]
    bounds = [0, *cuts, L]

    frags: list[Fragment] = []
    for i in range(len(bounds) - 1):
        piece = genome_seq[bounds[i]:bounds[i + 1]]
        if len(piece) < min_len:
            continue
        frags.append(Fragment(
            id=f"{source_id}_frag{i + 1}", seq=piece, source_id=source_id,
            is_complete=False, completeness_truth=round(len(piece) / L, 4),
        ))
    return frags


def write_fragments_fasta(fragments: list[Fragment], path: Path) -> Path:
    """Write fragments as a contigs FASTA consumable by ``compute_rescue_signals``.

    The ground-truth labels are recorded in the header for traceability; the
    rescue subsystem reads only the sequence, so they are inert to scoring.
    """
    path = Path(path)
    with open(path, "w") as f:
        for fr in fragments:
            f.write(f">{fr.id} source={fr.source_id} "
                    f"complete={int(fr.is_complete)} truth={fr.completeness_truth}\n")
            for j in range(0, len(fr.seq), 70):
                f.write(fr.seq[j:j + 70] + "\n")
    return path


def truth_labels(fragments: list[Fragment]) -> dict[str, int]:
    """Map fragment id → ground-truth completeness label (1 complete, 0 partial)."""
    return {fr.id: int(fr.is_complete) for fr in fragments}
