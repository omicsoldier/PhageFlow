"""Unit tests for rescue-confidence scoring (phageflow.rescue.score)."""

from __future__ import annotations

import pytest

from phageflow.rescue.score import score_all, score_contig, write_scores_tsv
from phageflow.rescue.signals import RescueSignal


def mk(kind=None, graph=None, terminus=None, skew=False, cov=False,
       length=5000, contig="c"):
    """Build a RescueSignal with a consistent ``signals`` string."""
    sigs = []
    if kind:
        sigs.append(f"terminal_repeat:{kind}")
    if skew:
        sigs.append("skew_coherent")
    if cov:
        sigs.append("coverage_uniform")
    if graph:
        sigs.append("graph_circular")
    if terminus:
        sigs.append("terminus_peak")
    return RescueSignal(
        contig=contig, length=length,
        terminal_repeat_kind=kind, terminal_repeat_len=(40 if kind else 0),
        gc_skew_sign_changes=(1 if skew else 30), gc_skew_amplitude=0.1,
        gc_content=0.5,
        coverage_cv=(0.5 if cov else None),
        graph_circular=(True if graph else None),
        terminus_tau=(50.0 if terminus else None),
        has_terminus=(True if terminus else None),
        n_signals=len(sigs), signals=",".join(sigs),
    )


def test_noisy_or_single_dtr():
    s = score_contig(mk(kind="DTR"))
    assert s.confidence == 0.85
    assert s.strong_signals == 1
    assert s.completeness_class == "high-quality"   # 0.70 <= 0.85 < 0.90


def test_noisy_or_combines_independent_evidence():
    # DTR (0.85) + graph_circular (0.70): 1 - 0.15*0.30 = 0.955 → complete.
    s = score_contig(mk(kind="DTR", graph=True))
    assert s.confidence == 0.955
    assert s.completeness_class == "complete"


def test_full_evidence_is_complete():
    s = score_contig(mk(kind="DTR", graph=True, terminus=True, skew=True, cov=True))
    # 1 - 0.15*0.30*0.40*0.70*0.70 = 0.9912
    assert s.confidence == 0.9912
    assert s.completeness_class == "complete"
    assert s.strong_signals == 3


def test_itr_is_high_quality():
    s = score_contig(mk(kind="ITR"))
    assert s.confidence == 0.70
    assert s.completeness_class == "high-quality"


def test_terminus_alone_is_partial():
    s = score_contig(mk(terminus=True))
    assert s.confidence == 0.60
    assert s.completeness_class == "partial"        # strong present but < 0.70


def test_supporting_only_cannot_be_complete():
    # skew + coverage only: 1 - 0.7*0.7 = 0.51, but no strong signal → partial.
    s = score_contig(mk(skew=True, cov=True))
    assert s.confidence == 0.51
    assert s.strong_signals == 0
    assert s.completeness_class == "partial"


def test_no_evidence_is_fragment():
    s = score_contig(mk())
    assert s.confidence == 0.0
    assert s.completeness_class == "fragment"
    assert s.rationale == "none"


def test_score_all_and_tsv(tmp_path):
    sigs = [mk(kind="DTR", contig="a"), mk(contig="b")]
    scores = score_all(sigs)
    assert [s.contig for s in scores] == ["a", "b"]
    out = write_scores_tsv(scores, tmp_path / "scored.tsv")
    lines = out.read_text().splitlines()
    header = lines[0].split("\t")
    assert header == [
        "contig", "length", "confidence", "calibrated_confidence",
        "conformal_set", "completeness_class", "strong_signals", "rationale",
    ]
    # Calibrated column is a valid probability derived from the raw confidence.
    row = dict(zip(header, lines[1].split("\t")))
    assert 0.0 <= float(row["calibrated_confidence"]) <= 1.0
    # Conformal label is one of the four prediction-set outcomes.
    assert row["conformal_set"] in {"complete", "incomplete", "uncertain", "outlier"}
    assert len(lines) == 3


# ── Isotonic calibration layer ────────────────────────────────────────────────

from phageflow.rescue.calibration import (                          # noqa: E402
    _ADOPTED_CURVE,
    calibrated_probability,
    load_curve,
)


def test_calibrated_probability_monotone_and_clamped():
    # Anchors are monotone; endpoints clamp; interior interpolates linearly.
    assert calibrated_probability(0.0) == _ADOPTED_CURVE[0][1]      # clamp low
    assert calibrated_probability(1.0) == _ADOPTED_CURVE[-1][1]     # clamp high
    assert calibrated_probability(0.30) == pytest.approx(0.0244)
    assert calibrated_probability(0.51) == pytest.approx(0.4138)
    assert calibrated_probability(0.895) == pytest.approx(1.0)
    # The low-end floor is pulled far down (0.30 raw -> ~2% complete).
    assert calibrated_probability(0.30) < 0.1
    # Monotone non-decreasing across the range.
    xs = [i / 100 for i in range(0, 101)]
    ys = [calibrated_probability(x) for x in xs]
    assert all(b >= a - 1e-9 for a, b in zip(ys, ys[1:]))
    # Interior point interpolates strictly between its anchors.
    mid = calibrated_probability(0.70)
    assert 0.4138 < mid < 1.0


def test_calibrated_probability_empty_curve_is_identity():
    assert calibrated_probability(0.42, curve=[]) == 0.42


def test_load_curve_roundtrip(tmp_path):
    tsv = tmp_path / "benchmark_calibration_curve.tsv"
    tsv.write_text(
        "raw_confidence\tn\tn_positive\tcalibrated\n"
        "0.30\t455\t11\t0.0244\n"
        "0.51\t29\t12\t0.4138\n"
        "0.895\t2\t2\t1.0\n")
    curve = load_curve(tsv)
    assert curve == [(0.30, 0.0244), (0.51, 0.4138), (0.895, 1.0)]
    # Usable as a drop-in curve.
    assert calibrated_probability(0.51, curve=curve) == pytest.approx(0.4138)
    assert load_curve(tmp_path / "missing.tsv") == []
