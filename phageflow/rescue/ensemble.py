"""Ensemble completeness — combine independent completeness estimators.

PhageFlow estimates genome completeness from two *independent* lines of
evidence that fail in different ways:

* **CheckV** completeness (%), an **alignment-based** estimate — it compares the
  contig against a reference database (AAI to the closest complete genome, or an
  HMM-based estimate), and is blind on a genuinely novel genome with no close
  reference (Nayfach et al. 2021, Nat Biotechnol 39:578).
* **Genome-rescue** calibrated completeness probability, an **assembly-/signal-
  based** estimate — terminal repeats, GC-skew, assembly-graph circularity,
  coverage uniformity and packaging, mapped through the isotonic calibration
  (`rescue.calibration`). It is reference-free and so complements CheckV exactly
  where CheckV is weakest.

A third signal, **geNomad**'s virus score (0–1), is not a completeness estimate
but a *confidence* that the contig is a bona-fide virus (Camargo et al. 2024,
Nat Biotechnol 42:1303); a low score means the completeness estimates are being
applied to something that may not be a phage genome at all, so it tempers the
ensemble toward 0.5 (maximum uncertainty) rather than voting on completeness.

Combination model
-----------------
The two completeness probabilities are pooled in **log-odds (logit) space** — a
*logarithmic opinion pool*, the standard way to fuse independent probabilistic
estimators::

    logit(p) = ln(p / (1 - p))
    logit(p_ens) = Σ w_i · logit(p_i) / Σ w_i

A weighted average of logits is a weighted **geometric mean of the odds**: it is
symmetric, stays in (0, 1), and lets two confident-and-agreeing estimators
reinforce while a confident disagreement pulls toward the middle. CheckV is
given the larger weight as the community-standard estimator; rescue carries the
reference-free evidence. The geNomad score multiplies the pooled logit by a
factor in (0, 1], shrinking an uncertain-virus call toward p = 0.5.

Only the standard library is used; every input is optional and the function
never raises.
"""

from __future__ import annotations

import math
from typing import NamedTuple, Optional

# Pool weights (literature-informed priors, not fitted): CheckV is the
# community-standard estimator; rescue adds the orthogonal reference-free
# evidence. Their ratio, not their absolute scale, is what matters.
_W_CHECKV = 0.6
_W_RESCUE = 0.4

# Numerical guard so logit() stays finite for p at the 0/1 boundaries.
_EPS = 1e-6

# geNomad scores below this contribute full tempering; at 1.0 there is none.
_GENOMAD_FLOOR = 0.5

# |p_checkv - p_rescue| at or above this is reported as estimator disagreement.
_DISAGREE_DELTA = 0.4


class EnsembleCompleteness(NamedTuple):
    """Fused completeness probability from the available estimators."""

    probability: float            # ensemble completeness in [0, 1]
    n_sources: int                # how many completeness estimators contributed
    checkv_p: Optional[float]     # CheckV completeness as a probability, or None
    rescue_p: Optional[float]     # rescue calibrated completeness, or None
    genomad_score: Optional[float]
    agreement: str                # "agree" | "disagree" | "single" | "none"
    rationale: str


def _clip01(x: float) -> float:
    return min(1.0 - _EPS, max(_EPS, x))


def _logit(p: float) -> float:
    p = _clip01(p)
    return math.log(p / (1.0 - p))


def _sigmoid(z: float) -> float:
    return 1.0 / (1.0 + math.exp(-z))


def ensemble_completeness(
    checkv_completeness: Optional[float] = None,
    rescue_calibrated: Optional[float] = None,
    genomad_score: Optional[float] = None,
) -> EnsembleCompleteness:
    """Fuse completeness estimators into one probability.

    Parameters
    ----------
    checkv_completeness : CheckV completeness in **percent** (0–100), or None.
    rescue_calibrated   : rescue calibrated completeness probability (0–1), None.
    genomad_score       : geNomad virus score (0–1), used only to temper the
                          ensemble toward 0.5 when low; None means no tempering.

    Returns
    -------
    An :class:`EnsembleCompleteness`. With no completeness estimator present the
    probability is 0.5 and ``agreement`` is ``"none"``; with one, that estimator
    is returned (still tempered by geNomad if given).
    """
    checkv_p = (
        _clip01(checkv_completeness / 100.0)
        if checkv_completeness is not None else None
    )
    rescue_p = _clip01(rescue_calibrated) if rescue_calibrated is not None else None

    terms: list[tuple[float, float]] = []  # (weight, logit)
    if checkv_p is not None:
        terms.append((_W_CHECKV, _logit(checkv_p)))
    if rescue_p is not None:
        terms.append((_W_RESCUE, _logit(rescue_p)))

    n_sources = len(terms)
    if n_sources == 0:
        pooled_logit = 0.0  # logit(0.5)
    else:
        wsum = sum(w for w, _ in terms)
        pooled_logit = sum(w * z for w, z in terms) / wsum

    # geNomad tempering: shrink the pooled logit toward 0 (p = 0.5) when the
    # contig is an uncertain virus. factor = floor + (1 - floor) * score.
    if genomad_score is not None:
        g = min(1.0, max(0.0, genomad_score))
        factor = _GENOMAD_FLOOR + (1.0 - _GENOMAD_FLOOR) * g
        pooled_logit *= factor

    probability = round(_sigmoid(pooled_logit), 4)

    if n_sources == 0:
        agreement = "none"
    elif n_sources == 1:
        agreement = "single"
    else:
        agreement = (
            "disagree" if abs(checkv_p - rescue_p) >= _DISAGREE_DELTA else "agree"
        )

    bits = []
    if checkv_p is not None:
        bits.append(f"checkv={checkv_p:.3f}")
    if rescue_p is not None:
        bits.append(f"rescue={rescue_p:.3f}")
    if genomad_score is not None:
        bits.append(f"genomad={genomad_score:.3f}")
    rationale = ", ".join(bits) or "no estimators"

    return EnsembleCompleteness(
        probability=probability,
        n_sources=n_sources,
        checkv_p=round(checkv_p, 4) if checkv_p is not None else None,
        rescue_p=round(rescue_p, 4) if rescue_p is not None else None,
        genomad_score=genomad_score,
        agreement=agreement,
        rationale=rationale,
    )
