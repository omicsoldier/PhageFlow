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
