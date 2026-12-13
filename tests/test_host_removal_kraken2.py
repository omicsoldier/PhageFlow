"""Kraken2 read-count parsing in Module 02 (host removal).

Regression guard for the completion panel showing ``0 → N  phage=N/A host=N/A``
when Kraken2 classifies nothing: ``n_total`` must be derived from
``unclassified + root`` so it is correct even when the report has no ``root``
row (100 % unclassified).
"""
from __future__ import annotations

from phageflow.modules.host_removal import _count_kraken2_reads


def _write_report(tmp_path, body: str):
    p = tmp_path / "sample_k2.report"
    p.write_text(body)
    return p


def test_all_unclassified_has_nonzero_total(tmp_path):
    # Nothing classified → Kraken2 emits only the 'unclassified' row, no 'root'.
    report = _write_report(
        tmp_path,
        "100.00\t3325912\t3325912\tU\t0\tunclassified\n",
    )
    n_total, n_unclass, n_viral = _count_kraken2_reads(report)
    assert n_total == 3325912          # not 0 — the whole point of the fix
    assert n_unclass == 3325912
    assert n_viral == 0


def test_mixed_report_total_is_unclassified_plus_root(tmp_path):
    report = _write_report(
        tmp_path,
        "\t".join(["40.00", "400", "400", "U", "0", "unclassified"]) + "\n"
        + "\t".join(["60.00", "600", "0", "R", "1", "root"]) + "\n"
        + "\t".join(["50.00", "500", "0", "D", "10239", "  Viruses"]) + "\n"
        + "\t".join(["10.00", "100", "100", "G", "999", "    Bacteria"]) + "\n",
    )
    n_total, n_unclass, n_viral = _count_kraken2_reads(report)
    assert n_unclass == 400
    assert n_total == 1000             # 400 unclassified + 600 root-clade
    assert n_viral == 500


def test_missing_report_returns_zeros(tmp_path):
    n_total, n_unclass, n_viral = _count_kraken2_reads(tmp_path / "absent.report")
    assert (n_total, n_unclass, n_viral) == (0, 0, 0)


def test_malformed_rows_are_skipped(tmp_path):
    report = _write_report(
        tmp_path,
        "garbage line without tabs\n"
        + "\t".join(["x", "notanint", "0", "U", "0", "unclassified"]) + "\n"
        + "\t".join(["100.00", "42", "42", "U", "0", "unclassified"]) + "\n",
    )
    n_total, n_unclass, n_viral = _count_kraken2_reads(report)
    assert n_total == 42 and n_unclass == 42
