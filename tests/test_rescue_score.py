"""Unit tests for rescue-confidence scoring (phageflow.rescue.score)."""

from __future__ import annotations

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
    assert lines[0].split("\t") == [
        "contig", "length", "confidence", "completeness_class",
        "strong_signals", "rationale",
    ]
    assert len(lines) == 3
