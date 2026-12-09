"""Isotonic calibration of the raw rescue confidence to a completeness probability.

The raw noisy-OR confidence (:mod:`phageflow.rescue.score`) *ranks* completeness
well — benchmark AUROC ≈ 0.91 — but is not itself a probability. At the low end
many fragments fire the two supporting signals (coherent GC skew + uniform
coverage) and floor near 0.30, yet only ~2 % are truly complete; at the high end
a score ≥ 0.9 is essentially always complete. This module maps the raw
confidence through a monotone (isotonic) curve fit on the synthetic rescue
benchmark, yielding a **calibrated probability** reported *alongside* the raw
confidence and the completeness class, which are left unchanged.

Adopted curve — provenance
--------------------------
Fit on::

    phageflow bench --mode assembly --replicates 5

the 12-genome panel over seeds 0–4 (n = 528 contigs, 67 complete; Brier 0.0998,
AUROC 0.9116). Each benchmark run also writes the regenerated curve to
``benchmark_calibration_curve.tsv``; replace :data:`_ADOPTED_CURVE` from that
file to re-adopt after a larger or real-data run. The anchors are
``(raw_confidence, calibrated_probability)``, monotone non-decreasing; a query
is piecewise-linearly interpolated between them and clamped at the ends.

Only the standard library is used here.
"""

from __future__ import annotations

from typing import Optional, Sequence

# (raw_confidence, calibrated_probability), monotone non-decreasing.
# From the 12-genome × 5-seed assembly benchmark (see module docstring):
#   raw 0.30 → 2.4 % complete   (the supporting-signal floor on fragments)
#   raw 0.51 → 41.4 % complete  (linear completes mixed with large fragments)
#   raw ≥ 0.895 → 100 % complete
_ADOPTED_CURVE: list[tuple[float, float]] = [
    (0.30, 0.0244),
    (0.51, 0.4138),
    (0.895, 1.0),
]


def calibrated_probability(
    raw: float,
    curve: Optional[Sequence[tuple[float, float]]] = None,
) -> float:
    """Map a raw rescue confidence to its calibrated completeness probability.

    Piecewise-linear interpolation between the monotone *curve* anchors
    (default: :data:`_ADOPTED_CURVE`), clamped to the endpoint values outside
    the fitted range. An empty curve returns the raw value unchanged.
    """
    c = list(curve) if curve is not None else _ADOPTED_CURVE
    if not c:
        return raw
    if raw <= c[0][0]:
        return c[0][1]
    if raw >= c[-1][0]:
        return c[-1][1]
    for (x0, y0), (x1, y1) in zip(c, c[1:]):
        if x0 <= raw <= x1:
            if x1 == x0:
                return y1
            return y0 + (raw - x0) * (y1 - y0) / (x1 - x0)
    return c[-1][1]


def load_curve(path) -> list[tuple[float, float]]:
    """Load a calibration curve from a ``benchmark_calibration_curve.tsv``.

    Reads the ``raw_confidence`` and ``calibrated`` columns (ignoring any count
    columns), returning monotone-sorted anchors suitable for
    :func:`calibrated_probability`. A missing/empty file yields an empty list.
    """
    from pathlib import Path
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return []
    anchors: list[tuple[float, float]] = []
    with open(p) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            i_raw = header.index("raw_confidence")
            i_cal = header.index("calibrated")
        except ValueError:
            return []
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(i_raw, i_cal):
                continue
            try:
                anchors.append((float(parts[i_raw]), float(parts[i_cal])))
            except ValueError:
                continue
    anchors.sort()
    return anchors
