"""Tests for split-conformal completeness prediction (rescue.conformal)."""
from __future__ import annotations

import random

from phageflow.rescue import conformal
from phageflow.rescue.conformal import (
    COMPLETE,
    INCOMPLETE,
    conformal_quantiles,
    load_quantiles,
    predict_set,
)


def test_confident_high_probability_is_complete_singleton():
    ps = predict_set(0.97)
    assert ps.labels == (COMPLETE,)
    assert ps.kind == "complete"
    assert ps.is_singleton


def test_confident_low_probability_is_incomplete_singleton():
    ps = predict_set(0.02)
    assert ps.labels == (INCOMPLETE,)
    assert ps.kind == "incomplete"


def test_uncertain_region_keeps_both_labels():
    # thresholds that keep both labels around the middle
    q = {COMPLETE: 0.9, INCOMPLETE: 0.9}
    ps = predict_set(0.5, quantiles=q)
    assert set(ps.labels) == {COMPLETE, INCOMPLETE}
    assert ps.kind == "uncertain"
    assert not ps.is_singleton


def test_outlier_when_neither_label_fits():
    # very tight thresholds → a mid probability conforms to neither class
    q = {COMPLETE: 0.1, INCOMPLETE: 0.1}
    ps = predict_set(0.5, quantiles=q)
    assert ps.labels == ()
    assert ps.kind == "outlier"


def test_quantiles_small_sample_is_conservative():
    # too few points for the requested coverage → threshold 1.0 (keep label)
    q = conformal_quantiles([(0.9, True), (0.1, False)], alpha=0.1)
    assert q[COMPLETE] == 1.0
    assert q[INCOMPLETE] == 1.0


def test_quantiles_empty_class_defaults_to_one():
    q = conformal_quantiles([(0.9, True)] * 50, alpha=0.1)
    assert q[INCOMPLETE] == 1.0  # no incomplete examples
    assert q[COMPLETE] < 1.0


def test_marginal_coverage_holds_on_synthetic_data():
    # A well-separated model: complete ~ Beta-ish high, incomplete ~ low.
    rng = random.Random(0)
    def gen(n):
        data = []
        for _ in range(n):
            if rng.random() < 0.5:
                data.append((min(1.0, max(0.0, rng.gauss(0.8, 0.15))), True))
            else:
                data.append((min(1.0, max(0.0, rng.gauss(0.2, 0.15))), False))
        return data

    calib = gen(500)
    test = gen(2000)
    alpha = 0.1
    q = conformal_quantiles(calib, alpha=alpha)

    # Per-class coverage: the true label is in the set at least ~1-alpha.
    for truth in (True, False):
        pts = [(p, y) for p, y in test if y is truth]
        covered = sum(1 for p, y in pts
                      if (COMPLETE if y else INCOMPLETE) in predict_set(p, q, alpha).labels)
        coverage = covered / len(pts)
        assert coverage >= 1 - alpha - 0.05, (truth, coverage)


def test_load_quantiles_missing_file_returns_adopted(tmp_path):
    q = load_quantiles(tmp_path / "nope.tsv")
    assert q == dict(conformal._ADOPTED)


def test_load_quantiles_reads_tsv(tmp_path):
    p = tmp_path / "q.tsv"
    p.write_text("label\tquantile\ncomplete\t0.55\nincomplete\t0.40\n")
    q = load_quantiles(p)
    assert q[COMPLETE] == 0.55
    assert q[INCOMPLETE] == 0.40
