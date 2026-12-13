"""Console verbosity behaviour for phageflow.utils.logger."""
from __future__ import annotations

import pytest

from phageflow.utils import logger as L


@pytest.fixture(autouse=True)
def _restore_verbosity():
    saved = L.get_verbosity()
    saved_compact = L.is_compact()
    saved_summary = L.is_summary()
    yield
    L.set_verbosity(saved)
    L.set_compact(saved_compact)
    L.set_summary(saved_summary)


def _emit_all():
    L.log_info("INFO_LINE")
    L.log_detail("DETAIL_LINE")
    L.log_ok("OK_LINE")
    L.log_warn("WARN_LINE")
    L.log_error("ERROR_LINE")


def test_normal_hides_detail_shows_info(capsys):
    L.set_verbosity(L.VERBOSITY_NORMAL)
    _emit_all()
    out = capsys.readouterr().out
    assert "INFO_LINE" in out
    assert "OK_LINE" in out
    assert "DETAIL_LINE" not in out      # per-item detail suppressed at NORMAL


def test_verbose_shows_detail(capsys):
    L.set_verbosity(L.VERBOSITY_VERBOSE)
    _emit_all()
    out = capsys.readouterr().out
    assert "DETAIL_LINE" in out


def test_quiet_only_warn_and_error(capsys):
    L.set_verbosity(L.VERBOSITY_QUIET)
    _emit_all()
    out = capsys.readouterr().out
    assert "WARN_LINE" in out
    assert "ERROR_LINE" in out
    assert "INFO_LINE" not in out
    assert "OK_LINE" not in out
    assert "DETAIL_LINE" not in out


def test_compact_completion_prints_one_ok_line(capsys):
    L.set_verbosity(L.VERBOSITY_NORMAL)
    L.set_summary(False)
    L.set_compact(True)
    called = []
    L.log_completion("CAND_A", "SUMMARY_A", lambda: called.append(True))
    out = capsys.readouterr().out
    assert "CAND_A" in out and "SUMMARY_A" in out   # one line, not the panel
    assert called == []                              # render_full not invoked


def test_summary_hides_ok_completion_but_keeps_warn(capsys):
    L.set_verbosity(L.VERBOSITY_NORMAL)
    L.set_compact(True)
    L.set_summary(True)
    panel = []
    L.log_completion("CAND_OK", "all good", lambda: panel.append(True))
    L.log_completion("CAND_BAD", "needs review", lambda: panel.append(True), warn=True)
    out = capsys.readouterr().out
    assert "CAND_OK" not in out       # routine OK collapsed to a hidden detail line
    assert "CAND_BAD" in out          # WARN completion still surfaces
    assert panel == []                # never renders the full panel in summary mode


def test_summary_ok_completion_visible_with_verbose(capsys):
    L.set_verbosity(L.VERBOSITY_VERBOSE)
    L.set_compact(True)
    L.set_summary(True)
    L.log_completion("CAND_OK", "all good", lambda: None)
    out = capsys.readouterr().out
    assert "CAND_OK" in out           # -v restores the per-candidate detail line


def test_console_width_bounded_and_panel_width_matches():
    # Floor 120 (readable under a pipe), cap 200 (no over-stretch on wide screens).
    assert 120 <= L.console.width <= 200
    assert L.panel_width() == L.console.width


def test_make_progress_is_noop_in_summary_mode():
    from rich.progress import Progress
    L.set_summary(True)
    p = L.make_progress()
    assert isinstance(p, L._NullProgress)
    with p as prog:                   # the add/update/advance API must not raise
        t = prog.add_task("x", total=2)
        prog.update(t, description="y")
        prog.advance(t)
    L.set_summary(False)
    assert isinstance(L.make_progress(), Progress)   # real widget otherwise


def test_make_progress_noop_when_disabled():
    # enabled=False forces the no-op even outside summary mode, so concurrent
    # callers do not fight over rich's single live-display slot.
    L.set_summary(False)
    assert isinstance(L.make_progress(enabled=False), L._NullProgress)
    from rich.progress import Progress
    assert isinstance(L.make_progress(enabled=True), Progress)
