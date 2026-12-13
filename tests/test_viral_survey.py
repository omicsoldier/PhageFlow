"""Module 02 informational viral survey (second Kraken2 pass, viral DB).

The survey classifies the reads retained after host removal against a
viral-specific Kraken2 database. It is strictly read-only: it never filters or
rewrites reads, and every failure path degrades to ``None`` rather than
aborting the pipeline.
"""
from __future__ import annotations

from phageflow.modules.host_removal import (
    _parse_viral_survey_report,
    _write_viral_survey_tsv,
    _viral_survey,
)
from phageflow.utils.config import Config


def _write_report(tmp_path, body: str):
    p = tmp_path / "sample_viral_survey.report"
    p.write_text(body)
    return p


# ── report parsing ─────────────────────────────────────────────────────────

def test_parse_report_splits_known_vs_unknown(tmp_path):
    report = _write_report(
        tmp_path,
        "\t".join(["80.00", "800", "800", "U", "0", "unclassified"]) + "\n"
        + "\t".join(["20.00", "200", "0", "R", "1", "root"]) + "\n"
        + "\t".join(["18.00", "180", "0", "D", "10239", "  Viruses"]) + "\n"
        + "\t".join(["12.00", "120", "120", "S", "2731", "    Escherichia virus T4"]) + "\n"
        + "\t".join(["6.00", "60", "60", "S", "10760", "    Escherichia virus T7"]) + "\n",
    )
    s = _parse_viral_survey_report(report)
    assert s["total"] == 1000              # 800 unclassified + 200 root-clade
    assert s["classified"] == 200          # everything under root = known viral
    assert s["unclassified"] == 800
    assert round(s["pct_known"], 2) == 20.0
    # Species sorted by clade count, descending.
    assert [n for n, _, _ in s["top"]] == [
        "Escherichia virus T4", "Escherichia virus T7"]
    assert s["top"][0][2] == 120


def test_parse_report_empty_returns_none(tmp_path):
    # No reads at all (total 0) → nothing to report.
    report = _write_report(tmp_path, "0.00\t0\t0\tU\t0\tunclassified\n")
    assert _parse_viral_survey_report(report) is None


def test_parse_report_missing_file_returns_none(tmp_path):
    assert _parse_viral_survey_report(tmp_path / "nope.report") is None


def test_parse_report_caps_top_species(tmp_path):
    rows = ["\t".join(["10.00", "100", "100", "U", "0", "unclassified"]),
            "\t".join(["90.00", "900", "0", "R", "1", "root"])]
    for i in range(20):
        rows.append("\t".join(["4.00", str(90 - i), str(90 - i),
                                "S", str(1000 + i), f"    Virus sp. {i}"]))
    s = _parse_viral_survey_report(_write_report(tmp_path, "\n".join(rows) + "\n"))
    assert len(s["top"]) == 8              # _VIRAL_SURVEY_TOP


# ── TSV output ──────────────────────────────────────────────────────────────

def test_write_tsv_has_headline_and_species(tmp_path):
    survey = {
        "total": 1000, "classified": 200, "unclassified": 800,
        "pct_known": 20.0, "db": "k2_viral_db",
        "top": [("Escherichia virus T4", 12.0, 120)],
    }
    out = tmp_path / "s_viral_survey.tsv"
    _write_viral_survey_tsv(out, survey)
    text = out.read_text()
    assert "total_pairs\t1000" in text
    assert "known_viral\t200\t20.00" in text
    assert "unknown\t800\t80.00" in text
    assert "Escherichia virus T4\t120\t12.00" in text
    assert text.startswith("#")           # explanatory header comment


# ── graceful skips ───────────────────────────────────────────────────────────

def test_survey_skips_when_no_db(tmp_path):
    cfg = Config()
    assert cfg.databases.kraken2_viral is None
    r1 = tmp_path / "r1.fastq.gz"; r1.write_text("x")
    r2 = tmp_path / "r2.fastq.gz"; r2.write_text("x")
    # No viral DB configured → returns None without invoking kraken2.
    assert _viral_survey(cfg, "s", r1, r2, tmp_path, 1, tmp_path / "log") is None


def test_survey_skips_when_db_path_absent(tmp_path):
    cfg = Config()
    cfg.databases.kraken2_viral = tmp_path / "does_not_exist"
    r1 = tmp_path / "r1.fastq.gz"; r1.write_text("x")
    r2 = tmp_path / "r2.fastq.gz"; r2.write_text("x")
    assert _viral_survey(cfg, "s", r1, r2, tmp_path, 1, tmp_path / "log") is None
