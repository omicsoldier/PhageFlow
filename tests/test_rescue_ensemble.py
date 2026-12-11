"""Tests for ensemble completeness (phageflow.rescue.ensemble)."""
from __future__ import annotations

from phageflow.rescue.ensemble import ensemble_completeness


def test_no_estimators_is_maximum_uncertainty():
    e = ensemble_completeness(None, None, None)
    assert e.probability == 0.5
    assert e.agreement == "none"
    assert e.n_sources == 0


def test_single_estimator_returns_that_estimator():
    e = ensemble_completeness(checkv_completeness=90.0)
    assert e.n_sources == 1
    assert e.agreement == "single"
    # with one source and no tempering, p ≈ the source probability
    assert abs(e.probability - 0.9) < 0.02


def test_two_agreeing_estimators_reinforce():
    # both high → ensemble at least as high as the weaker, pulled up
    e = ensemble_completeness(checkv_completeness=95.0, rescue_calibrated=0.9)
    assert e.agreement == "agree"
    assert e.probability > 0.9


def test_two_disagreeing_estimators_pull_to_middle():
    e = ensemble_completeness(checkv_completeness=95.0, rescue_calibrated=0.1)
    assert e.agreement == "disagree"
    # neither extreme survives a confident disagreement
    assert 0.3 < e.probability < 0.9


def test_checkv_weighted_more_than_rescue():
    # same pair of probabilities, swapped between the two sources: CheckV's
    # value should dominate, so (checkv=high, rescue=low) > (checkv=low, rescue=high)
    hi_checkv = ensemble_completeness(checkv_completeness=90.0, rescue_calibrated=0.1)
    hi_rescue = ensemble_completeness(checkv_completeness=10.0, rescue_calibrated=0.9)
    assert hi_checkv.probability > hi_rescue.probability


def test_low_genomad_tempers_toward_half():
    strong = ensemble_completeness(checkv_completeness=95.0, rescue_calibrated=0.9,
                                   genomad_score=1.0)
    tempered = ensemble_completeness(checkv_completeness=95.0, rescue_calibrated=0.9,
                                     genomad_score=0.0)
    assert tempered.probability < strong.probability
    # tempering shrinks toward 0.5, never past it
    assert tempered.probability > 0.5


def test_probability_bounds_and_rounding():
    e = ensemble_completeness(checkv_completeness=100.0, rescue_calibrated=1.0)
    assert 0.0 <= e.probability <= 1.0
    assert e.probability == round(e.probability, 4)


def test_agreement_threshold_is_symmetric():
    a = ensemble_completeness(checkv_completeness=80.0, rescue_calibrated=0.4)
    b = ensemble_completeness(checkv_completeness=40.0, rescue_calibrated=0.8)
    assert a.agreement == b.agreement  # |0.8-0.4| == |0.4-0.8|
