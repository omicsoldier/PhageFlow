"""Console verbosity behaviour for phageflow.utils.logger."""
from __future__ import annotations

import pytest

from phageflow.utils import logger as L


@pytest.fixture(autouse=True)
def _restore_verbosity():
    saved = L.get_verbosity()
    yield
    L.set_verbosity(saved)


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
