"""Module 15 — CRISPR spacer host prediction (SpacePHARER).

Covers config parsing, the SpacePHARER-output parser (no tool needed), the
self-skip paths, and that Module 14 surfaces the predicted host.
"""
from __future__ import annotations

from phageflow.modules import host_prediction as hp
from phageflow.modules import therapeutic
from phageflow.utils.config import Config, load_config


def _cfg(tmp_path):
    cfg = Config(workdir=tmp_path)
    cfg.set_output_dir(tmp_path / "work")
    cfg.set_reports_dir(tmp_path / "reports")
    return cfg


# ── Config ──────────────────────────────────────────────────────────────────

def test_config_defaults():
    cfg = Config()
    assert cfg.host_prediction.enabled is True
    assert cfg.host_prediction.fdr == 0.05
    assert cfg.databases.spacepharer is None


def test_config_parse(tmp_path):
    p = tmp_path / "config.yaml"
    p.write_text(
        "databases:\n"
        "  spacepharer: dbs/querySetDB\n"
        "host_prediction:\n"
        "  enabled: false\n"
        "  fdr: 0.01\n"
    )
    cfg = load_config(p, workdir=tmp_path)
    assert cfg.databases.spacepharer == tmp_path / "dbs" / "querySetDB"
    assert cfg.host_prediction.enabled is False
    assert cfg.host_prediction.fdr == 0.01


# ── Self-skip paths (never fatal, never write a result) ───────────────────────

def test_run_skips_without_db(tmp_path):
    cfg = _cfg(tmp_path)                       # databases.spacepharer is None
    g = tmp_path / "ds_001.fasta"
    g.write_text(">ds_001_c1\nACGT\n")
    hp.run(cfg, sample_id="ds", genomes=[g], force=True)
    assert not (cfg.reports(hp.STEP) / "host_prediction_aggregate.tsv").exists()


def test_run_skips_when_disabled(tmp_path):
    cfg = _cfg(tmp_path)
    cfg.databases.spacepharer = tmp_path / "db"   # present-but-irrelevant
    cfg.host_prediction.enabled = False
    hp.run(cfg, sample_id="ds", genomes=[], force=True)
    assert not (cfg.reports(hp.STEP) / "host_prediction_aggregate.tsv").exists()


# ── Output parser (synthetic SpacePHARER files; no tool invoked) ──────────────

def _candidates(tmp_path):
    c1 = tmp_path / "cand" / "ds_001.fasta"
    c2 = tmp_path / "cand" / "ds_002.fasta"
    c1.parent.mkdir(parents=True, exist_ok=True)
    c1.write_text(">ds_001_c1 some desc\nACGTACGT\n")
    c2.write_text(">ds_002_c1\nACGTACGT\n")
    return [c1, c2]


def test_parse_predictions_maps_host_and_scores(tmp_path):
    genomes = _candidates(tmp_path)
    out = tmp_path / "out"
    out.mkdir()
    preds = out / "predictions.tsv"
    # Match lines start with '#'; a non-'#' hit line must be ignored. ds_001 has
    # two host matches — the higher S_comb (0.95) wins; ds_002 has none.
    preds.write_text(
        "#GCF_HOST1\tds_001_c1\t0.95\t3\t562\tspecies\tEscherichia coli\n"
        "some_hit_line\tignored\n"
        "#GCF_HOST2\tds_001_c1\t0.80\t1\t561\tgenus\tEscherichia\n"
    )
    (out / "predictions.tsv_lca_per_target.tsv").write_text(
        "ds_001.fasta\t562\tspecies\tEscherichia coli\n"
    )

    rows = hp._parse_predictions("ds", genomes, preds)
    by_id = {r["candidate_id"]: r for r in rows}

    assert by_id["ds_001"]["predicted_host"] == "Escherichia coli"
    assert by_id["ds_001"]["host_rank"] == "species"
    assert by_id["ds_001"]["host_taxid"] == "562"
    assert by_id["ds_001"]["s_comb"] == "0.950"        # best of the two matches
    assert by_id["ds_001"]["n_spacer_hits"] == "3"
    assert by_id["ds_001"]["n_host_matches"] == "2"

    assert by_id["ds_002"]["predicted_host"] == ""      # no spacer hit
    assert by_id["ds_002"]["status"] == "ok"
    assert by_id["ds_002"]["n_host_matches"] == "0"


def test_parse_predictions_falls_back_to_accession_without_lca(tmp_path):
    genomes = _candidates(tmp_path)
    out = tmp_path / "out"
    out.mkdir()
    preds = out / "predictions.tsv"
    # No taxonomy columns and no _lca file → report the matched host accession.
    preds.write_text("#GCF_HOST1\tds_001_c1\t0.70\t2\n")
    rows = hp._parse_predictions("ds", genomes, preds)
    by_id = {r["candidate_id"]: r for r in rows}
    assert by_id["ds_001"]["predicted_host"] == "GCF_HOST1"
    assert by_id["ds_001"]["host_rank"] == ""


# ── Module 14 surfaces the prediction ─────────────────────────────────────────

def test_therapeutic_reports_predicted_host():
    cfg = Config()
    row = therapeutic._score(
        cfg, "ds", "ds_001",
        life={}, res={}, tax={}, qual={},
        host={"predicted_host": "Escherichia coli", "host_rank": "species"},
    )
    assert row["predicted_host"] == "Escherichia coli"
    assert row["host_rank"] == "species"
    assert "predicted host: Escherichia coli (species)" in row["features"]
