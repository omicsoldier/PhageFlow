"""Tests for Pharokka invocation resilience in Module 07 (annotate)."""
from pathlib import Path
from types import SimpleNamespace

from phageflow.modules import annotate
from phageflow.utils.config import Config


def _done(returncode: int = 0) -> SimpleNamespace:
    """Minimal stand-in for subprocess.CompletedProcess."""
    return SimpleNamespace(returncode=returncode)


def _cfg(tmp_path: Path) -> Config:
    db = tmp_path / "pharokka_db"
    db.mkdir()
    cfg = Config(workdir=tmp_path)
    cfg.databases.pharokka = db
    return cfg


def test_pharokka_retries_without_dnaapler_on_failure(tmp_path, monkeypatch):
    """dnaapler fails to reorient genome fragments (no terminase anchor) and
    aborts Pharokka. The single-contig path must retry once WITHOUT --dnaapler
    rather than lose the whole annotation."""
    genome = tmp_path / "s_001.fasta"
    genome.write_text(">s_001\nACGTACGT\n")
    pharokka_dir = tmp_path / "pharokka"; pharokka_dir.mkdir()
    rpt = tmp_path / "rpt"; rpt.mkdir()

    calls = []

    def fake_run_silent(cmd, log_file=None, check=True, **_):
        calls.append(list(cmd))
        # dnaapler probe exits non-zero (no terminase); plain run succeeds.
        return _done(1 if "--dnaapler" in cmd else 0)

    monkeypatch.setattr(annotate, "run_silent", fake_run_silent)

    annotate._run_pharokka(_cfg(tmp_path), "s_001", genome, pharokka_dir,
                           pharokka_dir / "s_001.gbk", 1, rpt, force=False)

    assert len(calls) == 2, "must attempt with --dnaapler, then retry without it"
    assert "--dnaapler" in calls[0]
    assert "--dnaapler" not in calls[1]


def test_pharokka_single_success_no_retry(tmp_path, monkeypatch):
    """When --dnaapler succeeds, Pharokka runs exactly once."""
    genome = tmp_path / "s_001.fasta"
    genome.write_text(">s_001\nACGTACGT\n")
    pharokka_dir = tmp_path / "pharokka"; pharokka_dir.mkdir()
    rpt = tmp_path / "rpt"; rpt.mkdir()

    calls = []

    def fake_run_silent(cmd, log_file=None, check=True, **_):
        calls.append(list(cmd))
        return _done(0)

    monkeypatch.setattr(annotate, "run_silent", fake_run_silent)

    annotate._run_pharokka(_cfg(tmp_path), "s_001", genome, pharokka_dir,
                           pharokka_dir / "s_001.gbk", 1, rpt, force=False)

    assert len(calls) == 1
    assert "--dnaapler" in calls[0]


def test_pharokka_meta_mode_no_dnaapler(tmp_path, monkeypatch):
    """Multi-contig (meta) mode never adds --dnaapler and runs once."""
    genome = tmp_path / "s_001.fasta"
    genome.write_text(">c1\nACGT\n>c2\nTTTT\n")
    pharokka_dir = tmp_path / "pharokka"; pharokka_dir.mkdir()
    rpt = tmp_path / "rpt"; rpt.mkdir()

    calls = []

    def fake_run_silent(cmd, log_file=None, check=True, **_):
        calls.append(list(cmd))
        return _done(0)

    monkeypatch.setattr(annotate, "run_silent", fake_run_silent)

    annotate._run_pharokka(_cfg(tmp_path), "s_001", genome, pharokka_dir,
                           pharokka_dir / "s_001.gbk", 2, rpt, force=False)

    assert len(calls) == 1
    assert "--dnaapler" not in calls[0]
    assert "-m" in calls[0] and "--meta_hmm" in calls[0]
