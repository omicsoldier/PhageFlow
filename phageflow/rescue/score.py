"""Evidence integration — the rescue-confidence score and completeness class.

The signal modules *measure* orthogonal rescue signals per contig. This module
*integrates* them into a single rescue-confidence score and a completeness
class, keeping measurement and scoring deliberately separate so the score is
auditable against the raw signals table (the paper's Figure 1).

Combination model
-----------------
The signals are approximately **independent** lines of evidence (sequence,
assembly graph, read depth, read-start packaging), so a *noisy-OR* is the
natural way to combine them::

    confidence = 1 - Π (1 - p_i)   over the signals that fired

where ``p_i`` is the evidence strength of signal *i*: the probability that this
signal, on its own, indicates a complete genome. Noisy-OR is bounded to
``[0, 1]``, monotone (adding agreeing evidence never lowers the score), and
fully transparent — every contribution can be read off the rationale string.

The per-signal strengths below are **literature-informed priors**, not values
fitted to data. The simulation benchmark does not refit them; it instead fits a
monotone isotonic recalibration applied *on top* of the combined score (the
``calibrated_confidence`` layer, see ``calibration.py``). They are ordered by how
specifically each signal implies a *complete* genome:

  DTR            0.85  direct terminal repeat — CheckV's near-definitive
                       completeness/circularity marker (Nayfach et al. 2021)
  graph_circular 0.70  closed assembly-graph component (cf. Phables)
  ITR            0.70  inverted terminal repeat — complete linear genome
  terminus       0.60  fixed packaging terminus / read-start peak (PhageTerm,
                       Garneau et al. 2017)
  skew_coherent  0.30  two-domain GC-skew — supporting only
  coverage_cv    0.30  uniform depth — supporting only

A completeness class is then assigned from the confidence *and* whether a
"strong" (structural/terminal) signal is present, so that two weak supporting
signals alone cannot label a contig complete.
"""

from __future__ import annotations

from typing import NamedTuple

from phageflow.rescue.signals import RescueSignal

# Per-signal evidence strengths (literature-informed priors; the benchmark
# recalibrates the combined score on top via isotonic regression, not these).
_P_DTR = 0.85
_P_ITR = 0.70
_P_GRAPH_CIRCULAR = 0.70
_P_TERMINUS = 0.60
_P_SKEW = 0.30
_P_COVERAGE = 0.30

# Completeness-class thresholds on the integrated confidence.
_COMPLETE_MIN = 0.90
_HQ_MIN = 0.70
_PARTIAL_MIN = 0.30

# Signals that are specific enough to anchor a complete/high-quality call.
_STRONG = ("terminal_repeat:DTR", "terminal_repeat:ITR", "graph_circular",
           "terminus_peak")


class RescueScore(NamedTuple):
    """Integrated rescue confidence for a single contig."""

    contig: str
    length: int
    confidence: float          # noisy-OR of the fired signals, in [0, 1]
    completeness_class: str     # complete | high-quality | partial | fragment
    strong_signals: int         # how many structural/terminal signals fired
    rationale: str              # "signal(p=..)" terms that built the score


def _contributions(sig: RescueSignal) -> list[tuple[str, float]]:
    """Return the (name, strength) evidence terms that fired for a contig."""
    terms: list[tuple[str, float]] = []
    if sig.terminal_repeat_kind == "DTR":
        terms.append(("terminal_repeat:DTR", _P_DTR))
    elif sig.terminal_repeat_kind == "ITR":
        terms.append(("terminal_repeat:ITR", _P_ITR))
    if sig.graph_circular is True:
        terms.append(("graph_circular", _P_GRAPH_CIRCULAR))
    if sig.has_terminus is True:
        terms.append(("terminus_peak", _P_TERMINUS))
    # The supporting signals fire from the same booleans used in signals.py.
    if "skew_coherent" in sig.signals.split(","):
        terms.append(("skew_coherent", _P_SKEW))
    if "coverage_uniform" in sig.signals.split(","):
        terms.append(("coverage_uniform", _P_COVERAGE))
    return terms


def _classify(confidence: float, strong: int) -> str:
    """Assign a completeness class from confidence and strong-signal support."""
    if strong >= 1 and confidence >= _COMPLETE_MIN:
        return "complete"
    if strong >= 1 and confidence >= _HQ_MIN:
        return "high-quality"
    if confidence >= _PARTIAL_MIN:
        return "partial"
    return "fragment"


def score_contig(sig: RescueSignal) -> RescueScore:
    """Integrate one contig's signals into a :class:`RescueScore`."""
    terms = _contributions(sig)

    product = 1.0
    for _, p in terms:
        product *= (1.0 - p)
    confidence = round(1.0 - product, 4)

    strong = sum(1 for name, _ in terms if name in _STRONG)
    rationale = ", ".join(f"{name}(p={p:g})" for name, p in terms) or "none"

    return RescueScore(
        contig=sig.contig,
        length=sig.length,
        confidence=confidence,
        completeness_class=_classify(confidence, strong),
        strong_signals=strong,
        rationale=rationale,
    )


def score_all(signals: list[RescueSignal]) -> list[RescueScore]:
    """Score every contig; returned in the same order as ``signals``."""
    return [score_contig(s) for s in signals]


_TSV_HEADERS = [
    "contig", "length", "confidence", "calibrated_confidence",
    "conformal_set", "completeness_class", "strong_signals", "rationale",
]


def write_scores_tsv(scores: list[RescueScore], path) -> "object":
    """Write the per-contig rescue scores to a TSV. Returns the path.

    Each row carries the raw noisy-OR ``confidence``, its isotonic
    ``calibrated_confidence`` (a probability), and the split-conformal
    ``conformal_set`` label at the adopted error rate — ``complete`` /
    ``incomplete`` for a confident singleton, ``uncertain`` when both labels are
    admissible, ``outlier`` when neither is. The raw confidence and completeness
    class are left unchanged.
    """
    from pathlib import Path
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    from phageflow.rescue.calibration import calibrated_probability
    from phageflow.rescue.conformal import predict_set
    with open(path, "w") as fh:
        fh.write("\t".join(_TSV_HEADERS) + "\n")
        for s in scores:
            d = s._asdict()
            cal = round(calibrated_probability(s.confidence), 4)
            d["calibrated_confidence"] = cal
            d["conformal_set"] = predict_set(cal).kind
            fh.write("\t".join(str(d[h]) for h in _TSV_HEADERS) + "\n")
    return path
