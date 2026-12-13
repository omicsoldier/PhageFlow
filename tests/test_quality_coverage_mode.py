"""Module 06 coverage mode inference: metagenomic (Kraken2) vs purified (bwa)."""
from __future__ import annotations

from pathlib import Path

from phageflow.modules.quality import _is_metagenomic


class _Cfg:
    """Minimal cfg stub exposing reports(step) -> <root>/<step>."""
    def __init__(self, root: Path):
        self._root = root

    def reports(self, step: str) -> Path:
        return self._root / step


def _write_summary(root: Path, sample_id: str, mode: str):
    d = root / "02_host_removal" / sample_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "host_removal_summary.tsv").write_text(
        "sample\tmode\treads_in\n"
        f"{sample_id}\t{mode}\t1000\n"
    )


def test_kraken2_mode_is_metagenomic(tmp_path):
    _write_summary(tmp_path, "gutvir03", "kraken2")
    assert _is_metagenomic(_Cfg(tmp_path), "gutvir03") is True


def test_bwa_mode_is_not_metagenomic(tmp_path):
    _write_summary(tmp_path, "uisek04", "bwa-mem2")
    assert _is_metagenomic(_Cfg(tmp_path), "uisek04") is False


def test_missing_summary_defaults_to_purified(tmp_path):
    # No host_removal_summary.tsv written → conservative default (full validation)
    assert _is_metagenomic(_Cfg(tmp_path), "nope") is False


def test_other_sample_row_does_not_leak(tmp_path):
    # Summary exists but only for a different sample → default purified
    _write_summary(tmp_path, "other", "kraken2")
    assert _is_metagenomic(_Cfg(tmp_path), "gutvir03") is False


def _write_summary_sm(root: Path, sample_id: str, mode: str, sample_mode: str):
    d = root / "02_host_removal" / sample_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "host_removal_summary.tsv").write_text(
        "sample\tmode\tsample_mode\treads_in\n"
        f"{sample_id}\t{mode}\t{sample_mode}\t1000\n"
    )


def test_explicit_sample_mode_overrides_engine(tmp_path):
    # Engine is Kraken2 but --mode isolate was recorded → treat as purified.
    _write_summary_sm(tmp_path, "iso01", "kraken2", "isolate")
    assert _is_metagenomic(_Cfg(tmp_path), "iso01") is False


def test_explicit_metagenome_mode_with_bwa_engine(tmp_path):
    _write_summary_sm(tmp_path, "mg01", "bwa-mem2", "metagenome")
    assert _is_metagenomic(_Cfg(tmp_path), "mg01") is True


def test_blank_sample_mode_falls_back_to_engine(tmp_path):
    _write_summary_sm(tmp_path, "fb01", "kraken2", "")
    assert _is_metagenomic(_Cfg(tmp_path), "fb01") is True


def test_multi_sample_summary_picks_correct_row(tmp_path):
    d = tmp_path / "02_host_removal" / "gutvir03"
    d.mkdir(parents=True, exist_ok=True)
    (d / "host_removal_summary.tsv").write_text(
        "sample\tmode\treads_in\n"
        "isolateA\tbwa-mem2\t500\n"
        "gutvir03\tkraken2\t2000\n"
    )
    assert _is_metagenomic(_Cfg(tmp_path), "gutvir03") is True
