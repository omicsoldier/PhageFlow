"""Synthetic ground-truth genomes for the rescue benchmark.

The benchmark calibrates the rescue-confidence noisy-OR and the completeness
thresholds against genomes whose completeness/circularity/packaging is *known by
construction*. This module builds such genomes in pure Python so the harness
runs with no external genome download or simulator at test time:

  - a controllable **two-domain GC skew** (G-rich first half, C-rich second
    half) so a *complete* genome shows a coherent skew (few reversals), the
    signal ``rescue.skew`` measures;
  - an optional **direct terminal repeat** (the genome's prefix duplicated at
    its end) so ``rescue.termini`` detects a DTR, the strongest completeness
    signature.

These let a complete synthetic genome exercise the sequence-level rescue signals
end-to-end; :mod:`phageflow.bench.fragment` then cuts it into contigs with known
completeness labels, and :mod:`phageflow.bench.metrics` scores the predictions.

Only the standard library is used here.
"""

from __future__ import annotations

import random
from typing import NamedTuple


class TruthGenome(NamedTuple):
    """Specification of a synthetic genome with known properties."""

    id: str
    length: int             # length of the unique (non-redundant) sequence, bp
    topology: str = "circular"   # "circular" | "linear" (ground-truth label)
    packaging: str = "none"      # "DTR" | "cos" | "pac" | "none" (ground truth)
    dtr_len: int = 0             # terminal direct repeat length for DTR genomes


def _biased_base(rng: random.Random, g_rich: bool) -> str:
    """Draw a base with a GC-skew bias (G-rich or C-rich domain)."""
    r = rng.random()
    if g_rich:
        if r < 0.30:
            return "G"
        if r < 0.50:
            return "C"
    else:
        if r < 0.30:
            return "C"
        if r < 0.50:
            return "G"
    return "A" if r < 0.75 else "T"


def synthesize_genome(spec: TruthGenome, seed: int = 0) -> str:
    """Build the nucleotide sequence for *spec*.

    The sequence has a two-domain GC skew. When ``spec.packaging == "DTR"`` and
    ``spec.dtr_len > 0`` the prefix is duplicated at the end (terminal
    redundancy), so the returned sequence is ``length + dtr_len`` bp.
    """
    rng = random.Random(seed)
    half = spec.length // 2
    seq = [_biased_base(rng, i < half) for i in range(spec.length)]
    s = "".join(seq)
    if spec.packaging == "DTR" and spec.dtr_len > 0:
        s = s + s[: spec.dtr_len]
    return s


# Origin-spanning overlap appended to a circular genome before read simulation.
# Must comfortably exceed the sequencing insert size so that some read pairs
# straddle the origin; SPAdes then sees end→start k-mer continuity and reports
# the contig as a closed (self-looping) segment in the GFA — the evidence the
# ``graph_circular`` rescue signal reads.
_CIRC_OVERLAP = 1000


def simulation_template(spec: TruthGenome, seq: str, *,
                        overlap: int = _CIRC_OVERLAP) -> str:
    """Return the sequence to simulate reads *from* (not the ground truth).

    For a **circular** genome the read library must contain fragments that span
    the origin, otherwise the assembler cannot detect closure and the
    ``graph_circular`` signal never fires even for a perfectly complete genome.
    We model this faithfully — exactly as a circular molecule is sequenced — by
    appending a copy of the genome's own prefix (an origin-spanning overlap).
    The assembler collapses the redundancy, so the assembled contig length still
    matches the unique genome; only the read starts change.

    For a **linear** genome the template is the genome unchanged: no origin to
    span, and ``graph_circular`` is correctly expected not to fire.

    The ground-truth sequence (and the length used to label completeness) stays
    ``seq``; this is only the read-simulation input.
    """
    if spec.topology != "circular":
        return seq
    ov = min(overlap, len(seq) // 2)
    return seq + seq[:ov] if ov > 0 else seq
