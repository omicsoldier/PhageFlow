"""Module 14 (genome synthesis) batch summary panel.

In summary mode (many candidates) the per-candidate "partial"/"unknown" lines
are suppressed and replaced by one aggregated class/lifestyle/feature panel.
"""
from __future__ import annotations

from phageflow.modules import therapeutic
from phageflow.utils.config import Config


def _write_aggregate(cfg, sample_id, rows):
    agg = cfg.reports(therapeutic.STEP) / "therapeutic_aggregate.tsv"
    agg.parent.mkdir(parents=True, exist_ok=True)
    with open(agg, "w") as f:
        f.write("\t".join(therapeutic._HEADERS) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(h, "")) for h in therapeutic._HEADERS) + "\n")
    return agg


def _cfg(tmp_path):
    cfg = Config(workdir=tmp_path)
    cfg.set_output_dir(tmp_path / "work")
    cfg.set_reports_dir(tmp_path / "reports")
    return cfg


def test_batch_summary_aggregates_classes_and_features(tmp_path, capsys):
    cfg = _cfg(tmp_path)
    _write_aggregate(cfg, "ds6", [
        {"sample_id": "ds6", "candidate_id": "ds6_001", "genome_class": "complete",
         "lifestyle": "lytic", "genus": "Tequatrovirus", "n_amr": 0},
        {"sample_id": "ds6", "candidate_id": "ds6_002", "genome_class": "partial",
         "lifestyle": "temperate", "genus": "", "n_defense": 2, "n_counterdefense": 1},
        {"sample_id": "ds6", "candidate_id": "ds6_003", "genome_class": "partial",
         "lifestyle": "lytic", "genus": "", "n_depolymerase": 1},
        # a different sample must be ignored
        {"sample_id": "other", "candidate_id": "x_001", "genome_class": "complete",
         "lifestyle": "lytic", "genus": "Foo"},
    ])
    therapeutic.print_batch_summary(cfg, "ds6")
    out = capsys.readouterr().out
    assert "Module 14 summary" in out
    assert "ds6" in out
    assert "Recovery" in out        # the class breakdown line


def test_batch_summary_no_aggregate_is_silent(tmp_path, capsys):
    cfg = _cfg(tmp_path)
    therapeutic.print_batch_summary(cfg, "ds6")   # no aggregate written
    assert capsys.readouterr().out == ""


def test_batch_summary_ignores_other_samples(tmp_path, capsys):
    cfg = _cfg(tmp_path)
    _write_aggregate(cfg, "ds6", [
        {"sample_id": "other", "candidate_id": "x_001", "genome_class": "complete",
         "lifestyle": "lytic", "genus": "Foo"},
    ])
    therapeutic.print_batch_summary(cfg, "ds6")   # no rows for ds6
    assert capsys.readouterr().out == ""
