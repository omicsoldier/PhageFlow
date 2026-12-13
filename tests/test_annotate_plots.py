"""Plot gating in Module 07 (_should_plot): skip the single-threaded plot for
lesser candidates on many-candidate runs, keep it for isolates / top quality."""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from phageflow.modules.annotate import _should_plot, _candidate_tier
from phageflow.utils import logger as L


@pytest.fixture(autouse=True)
def _restore_summary():
    saved = L.is_summary()
    yield
    L.set_summary(saved)


def _cfg(tmp_path: Path, plots: str):
    root = tmp_path / "reports"
    return SimpleNamespace(
        annotate=SimpleNamespace(plots=plots),
        reports=lambda step: root / step,
    )


def _rename_map(tmp_path: Path, rows: dict):
    d = tmp_path / "reports" / "06_quality" / "s1"
    d.mkdir(parents=True, exist_ok=True)
    lines = ["candidate_id\ttier"]
    lines += [f"{cid}\t{tier}" for cid, tier in rows.items()]
    (d / "rename_map.tsv").write_text("\n".join(lines) + "\n")


def test_plots_all_always_true(tmp_path):
    L.set_summary(True)
    _rename_map(tmp_path, {"s1_001": "medium-quality"})
    assert _should_plot(_cfg(tmp_path, "all"), "s1", "s1_001") is True


def test_plots_none_always_false(tmp_path):
    L.set_summary(False)
    assert _should_plot(_cfg(tmp_path, "none"), "s1", "s1_001") is False


def test_plots_top_keeps_complete_and_hq_only(tmp_path):
    _rename_map(tmp_path, {"s1_001": "complete", "s1_002": "high-quality",
                           "s1_003": "medium-quality", "s1_004": "bin-rescue"})
    cfg = _cfg(tmp_path, "top")
    assert _should_plot(cfg, "s1", "s1_001") is True
    assert _should_plot(cfg, "s1", "s1_002") is True
    assert _should_plot(cfg, "s1", "s1_003") is False
    assert _should_plot(cfg, "s1", "s1_004") is False


def test_plots_auto_small_run_draws_all(tmp_path):
    L.set_summary(False)                         # few candidates → not summary
    _rename_map(tmp_path, {"s1_003": "medium-quality"})
    assert _should_plot(_cfg(tmp_path, "auto"), "s1", "s1_003") is True


def test_plots_auto_many_candidate_run_restricts_to_top(tmp_path):
    L.set_summary(True)                          # virome → summary mode
    _rename_map(tmp_path, {"s1_001": "complete", "s1_003": "medium-quality"})
    cfg = _cfg(tmp_path, "auto")
    assert _should_plot(cfg, "s1", "s1_001") is True
    assert _should_plot(cfg, "s1", "s1_003") is False


def test_unknown_tier_defaults_to_plot(tmp_path):
    # No rename_map → tier unknown → never silently drop the plot.
    L.set_summary(True)
    assert _should_plot(_cfg(tmp_path, "top"), "s1", "s1_999") is True
    assert _candidate_tier(_cfg(tmp_path, "top"), "s1", "s1_999") == ""
