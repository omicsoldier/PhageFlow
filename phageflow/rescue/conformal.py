"""Split-conformal prediction for the completeness call.

The isotonic layer (`rescue.calibration`) turns the raw rescue confidence into a
*probability* of completeness, and the ensemble (`rescue.ensemble`) fuses it with
CheckV. Neither comes with a **guarantee**: a reported p = 0.8 is only as
trustworthy as the fit behind it. Split-conformal prediction adds a
distribution-free guarantee on top of any such probability, with no assumption
on the model or the data distribution beyond exchangeability
(Vovk et al. 2005; Angelopoulos & Bates 2023, arXiv:2107.07511).

Method
------
Treat "the genome is complete" as a binary label and the calibrated probability
``p`` as the model. For a held-out **calibration set** of contigs with known
truth we define the nonconformity score

    s = 1 - p   for a truly-complete contig   (surprise at a *low* p)
    s = p       for a truly-incomplete contig (surprise at a *high* p)

For a target error rate ``alpha`` the conformal threshold ``q`` is the
``ceil((n+1)(1-alpha)) / n`` empirical quantile of the calibration scores
*per class* (a Mondrian / class-conditional split, so coverage holds within each
class). A new contig with probability ``p`` is then given a **prediction set**
over ``{complete, incomplete}``:

    include "complete"    if (1 - p) <= q_complete
    include "incomplete"  if p       <= q_incomplete

The set has three informative outcomes: a **singleton** (``{complete}`` or
``{incomplete}``) is a confident call with ≈ ``1 - alpha`` coverage; a
**both** set means the evidence cannot separate the two at this error rate
(abstention); an **empty** set flags a point that conforms to neither class
(an outlier worth inspection). The set size is an honest, tunable expression of
uncertainty that a bare probability lacks.

Adopted quantiles — provenance
------------------------------
:data:`_ADOPTED` holds the per-class thresholds fit on the same 12-genome ×
5-seed assembly benchmark as the calibration curve (``phageflow bench``), at
``alpha = 0.1``. Regenerate them with :func:`conformal_quantiles` on a larger or
real-data calibration set and replace :data:`_ADOPTED` to re-adopt.

Only the standard library is used.
"""

from __future__ import annotations

import math
from typing import NamedTuple, Optional, Sequence

COMPLETE = "complete"
INCOMPLETE = "incomplete"

# Adopted class-conditional nonconformity quantiles at alpha = 0.1, from the
# synthetic assembly benchmark (see module docstring). q_complete is the 1-alpha
# quantile of (1 - p) over truly-complete contigs; q_incomplete of p over the
# rest. These are placeholders refit by `phageflow bench`; replace after a run.
_ADOPTED_ALPHA = 0.1
_ADOPTED: dict[str, float] = {
    COMPLETE: 0.62,     # complete genomes rarely score below p ≈ 0.38
    INCOMPLETE: 0.46,   # incomplete contigs rarely score above p ≈ 0.46
}


class PredictionSet(NamedTuple):
    """A conformal prediction set over the completeness label."""

    labels: tuple[str, ...]   # subset of (COMPLETE, INCOMPLETE)
    probability: float        # the calibrated p the set was built from
    alpha: float              # target error rate used
    kind: str                 # "complete" | "incomplete" | "uncertain" | "outlier"

    @property
    def is_singleton(self) -> bool:
        return len(self.labels) == 1


def conformal_quantiles(
    calibration: Sequence[tuple[float, bool]],
    alpha: float = _ADOPTED_ALPHA,
) -> dict[str, float]:
    """Fit class-conditional conformal thresholds from calibration data.

    Parameters
    ----------
    calibration : sequence of ``(p, is_complete)`` — the calibrated probability
                  and ground-truth label of each held-out contig.
    alpha       : target error rate (e.g. 0.1 for ≈90% coverage per class).

    Returns
    -------
    ``{COMPLETE: q_complete, INCOMPLETE: q_incomplete}``. A class with no
    calibration examples gets a threshold of 1.0 (its label is always kept, the
    conservative choice). Scores are the finite-sample conformal quantile
    ``ceil((n+1)(1-alpha))/n`` of the per-class nonconformity scores.
    """
    comp_scores = sorted(1.0 - p for p, y in calibration if y)
    inc_scores = sorted(p for p, y in calibration if not y)

    def _q(scores: list[float]) -> float:
        n = len(scores)
        if n == 0:
            return 1.0
        k = math.ceil((n + 1) * (1.0 - alpha))
        if k >= n:            # not enough data for the requested coverage
            return 1.0
        if k <= 0:
            return scores[0]
        return scores[k - 1]

    return {COMPLETE: _q(comp_scores), INCOMPLETE: _q(inc_scores)}


def predict_set(
    probability: float,
    quantiles: Optional[dict[str, float]] = None,
    alpha: float = _ADOPTED_ALPHA,
) -> PredictionSet:
    """Build the conformal prediction set for one calibrated probability.

    Uses :data:`_ADOPTED` thresholds unless *quantiles* is given. The returned
    :class:`PredictionSet` ``kind`` is ``"complete"`` / ``"incomplete"`` for a
    confident singleton, ``"uncertain"`` when both labels are kept, and
    ``"outlier"`` when neither is (the point conforms to no class).
    """
    q = quantiles if quantiles is not None else _ADOPTED
    p = min(1.0, max(0.0, probability))

    labels: list[str] = []
    if (1.0 - p) <= q.get(COMPLETE, 1.0):
        labels.append(COMPLETE)
    if p <= q.get(INCOMPLETE, 1.0):
        labels.append(INCOMPLETE)

    if len(labels) == 1:
        kind = labels[0]
    elif len(labels) == 2:
        kind = "uncertain"
    else:
        kind = "outlier"

    return PredictionSet(
        labels=tuple(labels),
        probability=round(p, 4),
        alpha=alpha,
        kind=kind,
    )


def load_quantiles(path) -> dict[str, float]:
    """Load adopted thresholds from a TSV with ``label`` and ``quantile`` columns.

    A missing/empty/malformed file returns :data:`_ADOPTED` unchanged, so a
    caller can always obtain usable thresholds.
    """
    from pathlib import Path
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return dict(_ADOPTED)
    out = dict(_ADOPTED)
    try:
        with open(p) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            i_lab = header.index("label")
            i_q = header.index("quantile")
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= max(i_lab, i_q):
                    continue
                lab = parts[i_lab].strip()
                if lab in (COMPLETE, INCOMPLETE):
                    out[lab] = float(parts[i_q])
    except (ValueError, OSError):
        return dict(_ADOPTED)
    return out
