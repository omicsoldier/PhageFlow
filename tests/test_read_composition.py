"""Tests for read-level taxonomic composition parsing (module read_composition).

The parser reads the Kraken2 report that host-removal already produces and
derives a super-kingdom breakdown + viral read fraction. It must never raise
and must degrade to None on missing/garbage input.
"""
from __future__ import annotations

from pathlib import Path

from phageflow.modules import read_composition
from phageflow.modules.read_composition import parse_report, write_composition


# A minimal but realistic Kraken2 report. Columns:
# pct, clade_reads, direct_reads, rank, taxid, indented_name
_REPORT = "\t".join
_SAMPLE_REPORT = "\n".join([
    _REPORT(["18.00", "18000", "18000", "U", "0", "unclassified"]),
    _REPORT(["82.00", "82000", "0", "R", "1", "root"]),
    _REPORT(["60.00", "60000", "100", "D", "2", "  Bacteria"]),
    _REPORT(["45.00", "45000", "0", "G", "570", "    Klebsiella"]),
    _REPORT(["44.00", "44000", "44000", "S", "573", "      Klebsiella pneumoniae"]),
    _REPORT(["20.00", "20000", "50", "D", "10239", "  Viruses"]),
    _REPORT(["19.00", "19000", "19000", "S", "10662", "    Taipeivirus"]),
    _REPORT(["1.50", "1500", "0", "D", "2759", "  Eukaryota"]),
    _REPORT(["1.00", "1000", "1000", "S", "9606", "    Homo sapiens"]),
]) + "\n"


def _write_report(tmp_path: Path) -> Path:
    rpt = tmp_path / "S1_k2.report"
    rpt.write_text(_SAMPLE_REPORT)
    return rpt


def test_parse_domain_breakdown(tmp_path):
    comp = parse_report(_write_report(tmp_path), "S1")
    assert comp is not None
    assert comp.unclassified_pct == 18.00
    assert comp.viral_pct == 20.00
    assert comp.bacterial_pct == 60.00
    assert comp.eukaryota_pct == 1.50
    assert comp.archaea_pct == 0.0


def test_viral_read_fraction(tmp_path):
    comp = parse_report(_write_report(tmp_path), "S1")
    assert comp.viral_read_fraction == 0.20


def test_classified_pct_complements_unclassified(tmp_path):
    comp = parse_report(_write_report(tmp_path), "S1")
    assert comp.classified_pct == 82.00


def test_top_species_ranked_desc(tmp_path):
    comp = parse_report(_write_report(tmp_path), "S1")
    names = [s[0] for s in comp.top_species]
    # three species present, ordered by pct desc
    assert names[0] == "Klebsiella pneumoniae"   # 44%
    assert names[1] == "Taipeivirus"             # 19%
    assert names[2] == "Homo sapiens"            # 1%


def test_total_reads_from_root_plus_unclassified(tmp_path):
    comp = parse_report(_write_report(tmp_path), "S1")
    assert comp.total_reads == 100000  # 18000 unclassified + 82000 root


def test_missing_report_returns_none(tmp_path):
    assert parse_report(tmp_path / "nope.report", "S1") is None
    assert write_composition(tmp_path / "nope.report", tmp_path, "S1") is None


def test_malformed_lines_are_skipped(tmp_path):
    rpt = tmp_path / "bad_k2.report"
    rpt.write_text("not\ta\treport\nalso bad\n\t\t\t\t\t\n")
    comp = parse_report(rpt, "S1")
    # no valid rows -> empty composition, but never raises
    assert comp is not None
    assert comp.viral_pct == 0.0
    assert comp.top_species == []


def test_write_composition_persists_tsv(tmp_path):
    rpt = _write_report(tmp_path)
    comp = write_composition(rpt, tmp_path, "S1")
    assert comp is not None
    out = tmp_path / "S1_read_composition.tsv"
    assert out.exists()
    text = out.read_text()
    assert "viral_read_fraction" in text
    assert "Viruses\t20.0000" in text
    assert "Klebsiella pneumoniae" in text
    # header present
    assert text.splitlines()[0] == "category\trank\tname\tpct_reads\tclade_reads"


def test_write_composition_never_raises_on_oserror(tmp_path, monkeypatch):
    rpt = _write_report(tmp_path)

    def _boom(*a, **k):
        raise OSError("disk full")

    monkeypatch.setattr(read_composition.Path, "write_text", _boom, raising=False)
    # even if the TSV cannot be written, metrics still return
    comp = write_composition(rpt, tmp_path, "S1")
    assert comp is not None
    assert comp.viral_pct == 20.00
