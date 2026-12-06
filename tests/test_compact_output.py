"""Tests for compact per-candidate console output (modules 07-14).

Compact mode must: print one concise OK/WARN line per candidate instead of a
full Rich panel, suppress the per-candidate section rules, and never alter the
TSV outputs. Full mode (the default for a single candidate) keeps the panels.
"""
import pytest

from phageflow.utils import logger


@pytest.fixture(autouse=True)
def _reset_compact():
    logger.set_compact(False)
    yield
    logger.set_compact(False)


def test_set_and_is_compact():
    assert logger.is_compact() is False
    logger.set_compact(True)
    assert logger.is_compact() is True
    logger.set_compact(False)
    assert logger.is_compact() is False


def test_log_completion_compact_prints_line_not_panel(capsys):
    """Compact: the one-line summary is printed; the panel callable is NOT run."""
    logger.set_compact(True)
    called = {"panel": False}

    def _panel():
        called["panel"] = True

    logger.log_completion("cand_001", "LYTIC  PhaStyle=0.99", _panel)
    out = capsys.readouterr().out
    assert "cand_001" in out and "LYTIC" in out
    assert called["panel"] is False, "panel must not render in compact mode"


def test_log_completion_full_renders_panel(capsys):
    """Full (default): the panel callable runs; no one-line summary is emitted."""
    logger.set_compact(False)
    called = {"panel": False}

    def _panel():
        called["panel"] = True
        logger.console.print("THE-PANEL")

    logger.log_completion("cand_001", "one-line-summary", _panel)
    out = capsys.readouterr().out
    assert called["panel"] is True
    assert "THE-PANEL" in out
    assert "one-line-summary" not in out


def test_log_completion_warn_uses_warning_channel(capsys):
    """A warn=True completion prints even at QUIET (warnings are never silenced)."""
    logger.set_compact(True)
    logger.set_verbosity(logger.VERBOSITY_QUIET)
    try:
        logger.log_completion("cand_002", "REVIEW (completeness 13%)",
                              lambda: None, warn=True)
        out = capsys.readouterr().out
        assert "cand_002" in out and "REVIEW" in out
    finally:
        logger.set_verbosity(logger.VERBOSITY_NORMAL)


def test_module_header_prints_once(capsys):
    logger.set_compact(True)
    logger.log_module_header("Module 09 — lifestyle prediction (5 candidates)")
    out = capsys.readouterr().out
    assert "lifestyle" in out and "5 candidates" in out
