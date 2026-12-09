"""Tie rescue scores to ground truth and produce a calibration report.

This is the benchmark entry point that joins the rescue subsystem's output
(:class:`phageflow.rescue.score.RescueScore`) with the known fragment labels
(:mod:`phageflow.bench.fragment`) and summarises calibration with
:mod:`phageflow.bench.metrics`. It never changes the scoring; it only measures
it, so it is safe to run alongside the pipeline.

Only the standard library is used here.
"""

from __future__ import annotations

from typing import Iterable

from phageflow.bench.metrics import (
    auroc,
    brier_score,
    calibration_curve,
    pav_isotonic,
    reliability_bins,
)


def pair_confidence_with_truth(
    scores: Iterable, truth: dict[str, int],
) -> tuple[list[float], list[int]]:
    """Align each score's confidence with its ground-truth label.

    ``scores`` is any iterable of objects exposing ``.contig`` and
    ``.confidence`` (e.g. ``RescueScore``); only contigs present in ``truth`` are
    kept. Returns parallel ``(confidences, labels)`` lists.
    """
    probs: list[float] = []
    labels: list[int] = []
    for s in scores:
        if s.contig in truth:
            probs.append(float(s.confidence))
            labels.append(int(truth[s.contig]))
    return probs, labels


def calibration_report(
    probs: list[float], labels: list[int], n_bins: int = 10,
) -> dict:
    """Summarise calibration of the confidences against the labels."""
    return {
        "n": len(probs),
        "n_positive": sum(labels),
        "brier": brier_score(probs, labels),
        "auroc": auroc(probs, labels),
        "reliability": reliability_bins(probs, labels, n_bins=n_bins),
        "isotonic": pav_isotonic(probs, labels),
        "calibration_curve": calibration_curve(probs, labels),
    }
