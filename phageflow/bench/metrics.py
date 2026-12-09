"""Calibration metrics for the rescue-confidence score.

Given paired ``(predicted_confidence, ground_truth_label)`` observations — the
rescue score vs. the known completeness of each benchmark fragment — these pure
functions quantify how well the noisy-OR confidence behaves *as a probability*
and derive a recalibration map:

  - :func:`brier_score`     — mean squared error of the probabilities;
  - :func:`auroc`           — ranking separation (ties averaged);
  - :func:`reliability_bins`— predicted vs. observed frequency per bin, the
    reliability-diagram data;
  - :func:`pav_isotonic` / :func:`apply_isotonic` — a monotone isotonic
    recalibration (pool-adjacent-violators), the empirical map from raw
    confidence to calibrated probability;
  - :func:`confusion_at`    — precision/recall at a decision threshold.

These are the measurement half of the benchmark; fitting the per-signal
strengths to maximise calibration is a later step that consumes these outputs.

Only the standard library is used here.
"""

from __future__ import annotations

from typing import NamedTuple, Sequence


def _check(probs: Sequence[float], labels: Sequence[int]) -> None:
    if len(probs) != len(labels):
        raise ValueError("probs and labels must have equal length")


def brier_score(probs: Sequence[float], labels: Sequence[int]) -> float:
    """Mean squared error between predicted probabilities and 0/1 labels."""
    _check(probs, labels)
    if not probs:
        return float("nan")
    return sum((p - y) ** 2 for p, y in zip(probs, labels)) / len(probs)


def auroc(probs: Sequence[float], labels: Sequence[int]) -> float:
    """Area under the ROC curve via the rank-sum identity (ties averaged).

    Returns ``nan`` when one class is absent (AUROC undefined).
    """
    _check(probs, labels)
    n_pos = sum(1 for y in labels if y == 1)
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")

    order = sorted(range(len(probs)), key=lambda i: probs[i])
    ranks = [0.0] * len(probs)
    j = 0
    while j < len(order):
        k = j
        while k + 1 < len(order) and probs[order[k + 1]] == probs[order[j]]:
            k += 1
        avg_rank = (j + k) / 2 + 1  # 1-based average rank over the tie group
        for m in range(j, k + 1):
            ranks[order[m]] = avg_rank
        j = k + 1

    sum_ranks_pos = sum(r for r, y in zip(ranks, labels) if y == 1)
    return (sum_ranks_pos - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)


class ReliabilityBin(NamedTuple):
    lo: float
    hi: float
    n: int
    mean_pred: float     # mean predicted confidence in the bin
    frac_pos: float      # observed fraction of positives in the bin


def reliability_bins(
    probs: Sequence[float], labels: Sequence[int], n_bins: int = 10,
) -> list[ReliabilityBin]:
    """Group observations into ``n_bins`` equal-width bins over [0, 1]."""
    _check(probs, labels)
    bins: list[ReliabilityBin] = []
    for b in range(n_bins):
        lo = b / n_bins
        hi = (b + 1) / n_bins
        # Last bin is closed on the right so confidence == 1.0 is included.
        members = [(p, y) for p, y in zip(probs, labels)
                   if (lo <= p < hi) or (b == n_bins - 1 and p == hi)]
        if members:
            mp = sum(p for p, _ in members) / len(members)
            fp = sum(y for _, y in members) / len(members)
        else:
            mp = fp = 0.0
        bins.append(ReliabilityBin(round(lo, 4), round(hi, 4), len(members),
                                   round(mp, 4), round(fp, 4)))
    return bins


def pav_isotonic(
    probs: Sequence[float], labels: Sequence[int],
) -> list[tuple[float, float]]:
    """Pool-adjacent-violators isotonic fit → monotone calibration breakpoints.

    Returns ``(x_right, value)`` blocks sorted by ``x_right``; use
    :func:`apply_isotonic` to map a raw confidence to its calibrated value.
    """
    _check(probs, labels)
    if not probs:
        return []
    order = sorted(range(len(probs)), key=lambda i: probs[i])
    # Each block: [sum_y, weight, value, x_right].
    blocks: list[list[float]] = []
    for i in order:
        blocks.append([float(labels[i]), 1.0, float(labels[i]), float(probs[i])])
        while len(blocks) >= 2 and blocks[-2][2] > blocks[-1][2]:
            s2, w2, _v2, x2 = blocks.pop()
            s1, w1, _v1, _x1 = blocks.pop()
            s, w = s1 + s2, w1 + w2
            blocks.append([s, w, s / w, x2])
    return [(round(b[3], 6), round(b[2], 6)) for b in blocks]


def apply_isotonic(mapping: list[tuple[float, float]], p: float) -> float:
    """Map a raw confidence through an isotonic ``mapping`` (step function)."""
    if not mapping:
        return p
    for x_right, value in mapping:
        if p <= x_right:
            return value
    return mapping[-1][1]


def calibration_curve(
    probs: Sequence[float], labels: Sequence[int],
) -> list[tuple[float, int, int, float]]:
    """Clean per-level calibration curve: one anchor per distinct raw score.

    Unlike the per-point :func:`pav_isotonic` output, this groups observations by
    their (discrete) raw confidence, takes each level's observed completeness
    fraction, then runs a weighted pool-adjacent-violators pass so the result is
    monotone non-decreasing. Returns ``(raw_confidence, n, n_positive,
    calibrated)`` per distinct raw level — directly adoptable as the calibration
    curve and ready to plot as a reliability curve.
    """
    _check(probs, labels)
    if not probs:
        return []

    groups: dict[float, list[int]] = {}
    for p, y in zip(probs, labels):
        g = groups.setdefault(round(float(p), 6), [0, 0])
        g[0] += 1
        g[1] += int(y)

    xs = sorted(groups)
    # Weighted PAV blocks: [sum_positive, n, value, members...].
    blocks: list[list] = []
    for x in xs:
        n, pos = groups[x]
        blocks.append([float(pos), float(n), pos / n, [x]])
        while len(blocks) >= 2 and blocks[-2][2] > blocks[-1][2]:
            s2, w2, _v2, m2 = blocks.pop()
            s1, w1, _v1, m1 = blocks.pop()
            s, w = s1 + s2, w1 + w2
            blocks.append([s, w, s / w, m1 + m2])

    out: list[tuple[float, int, int, float]] = []
    for s_pos, w, value, members in blocks:
        for x in members:
            n, pos = groups[x]
            out.append((x, n, pos, round(value, 6)))
    return out


class Confusion(NamedTuple):
    threshold: float
    tp: int
    fp: int
    tn: int
    fn: int

    @property
    def precision(self) -> float:
        d = self.tp + self.fp
        return self.tp / d if d else float("nan")

    @property
    def recall(self) -> float:
        d = self.tp + self.fn
        return self.tp / d if d else float("nan")


def confusion_at(
    probs: Sequence[float], labels: Sequence[int], threshold: float,
) -> Confusion:
    """Confusion counts calling positive when ``prob >= threshold``."""
    _check(probs, labels)
    tp = fp = tn = fn = 0
    for p, y in zip(probs, labels):
        pred = p >= threshold
        if pred and y == 1:
            tp += 1
        elif pred and y == 0:
            fp += 1
        elif not pred and y == 1:
            fn += 1
        else:
            tn += 1
    return Confusion(threshold, tp, fp, tn, fn)
