"""Tests for the per-sample mini-summary (phageflow.modules.sample_summary)."""
from pathlib import Path

from phageflow.modules import sample_summary as ss
from phageflow.modules.manifest import MANIFEST_NAME
from phageflow.utils.config import Config


def _cfg(tmp_path: Path) -> Config:
    cfg = Config(workdir=tmp_path)
    cfg.set_output_dir(tmp_path / "results")
    cfg.set_reports_dir(tmp_path / "reports")
    cfg.reports_dir.mkdir(parents=True, exist_ok=True)
    return cfg


def _manifest(cfg: Config, *rows: dict) -> None:
    cols = ["sample_id", "candidate_id", "display_name", "length_bp",
            "completeness_pct", "topology", "checkv_quality", "tier",
            "species_cluster", "taxmyphage_genus", "taxmyphage_species",
            "genomad_family", "lifestyle"]
    path = cfg.reports_dir / MANIFEST_NAME
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def _reconciliation(cfg: Config, sample: str, n_contigs: list[int]) -> None:
    d = cfg.results("rescue_signals") / sample
    d.mkdir(parents=True, exist_ok=True)
    with open(d / f"{sample}_reconciliation.tsv", "w") as f:
        f.write("group\tn_contigs\tstructure\ttotal_length\n")
        for i, n in enumerate(n_contigs, 1):
            f.write(f"G{i}\t{n}\tlinear\t1000\n")


def test_manifest_rows_filtered_by_sample_and_order(tmp_path):
    cfg = _cfg(tmp_path)
    _manifest(cfg,
              {"sample_id": "s1", "candidate_id": "s1_002", "length_bp": "2"},
              {"sample_id": "s1", "candidate_id": "s1_001", "length_bp": "1"},
              {"sample_id": "other", "candidate_id": "x_001"})
    cands = [tmp_path / "s1_001.fasta", tmp_path / "s1_002.fasta"]
    rows = ss._manifest_rows(cfg, "s1", cands)
    assert [r["candidate_id"] for r in rows] == ["s1_001", "s1_002"]


def test_fragment_note_from_reconciliation(tmp_path):
    # Two groups link multiple contigs → "possibly parts of one genome".
    rows = [{"tier": "complete"}, {"tier": "complete"}]
    note = ss._fragment_note(rows, recon=[3, 2, 1], n_candidates=2)
    assert any("reconciliation" in n for n in note)
    assert any("3 contigs" in n for n in note)


def test_fragment_note_from_redundancy_clusters(tmp_path):
    rows = [
        {"species_cluster": "C1", "tier": "complete"},
        {"species_cluster": "C1", "tier": "partial"},
        {"species_cluster": "C1", "tier": "partial"},
    ]
    note = ss._fragment_note(rows, recon=[], n_candidates=3)
    assert any("1 genome" in n for n in note)


def test_fragment_note_fallback_incompletes(tmp_path):
    rows = [{"tier": "medium-quality"}, {"tier": "low-quality"}]
    note = ss._fragment_note(rows, recon=[], n_candidates=2)
    assert any("incomplete candidates" in n for n in note)


def test_no_note_single_complete(tmp_path):
    rows = [{"tier": "complete"}]
    assert ss._fragment_note(rows, recon=[1], n_candidates=1) == []


def test_summarize_is_silent_without_candidates(tmp_path):
    cfg = _cfg(tmp_path)
    ss.summarize(cfg, "s1", [])  # must not raise


def test_summarize_end_to_end_prints(tmp_path, capsys):
    cfg = _cfg(tmp_path)
    _manifest(cfg, {"sample_id": "uce04", "candidate_id": "uce04_001",
                    "display_name": "Taipeivirus sp. uce04_001",
                    "length_bp": "45000", "completeness_pct": "100",
                    "topology": "circular", "tier": "complete",
                    "taxmyphage_genus": "Taipeivirus", "lifestyle": "Lytic"})
    _reconciliation(cfg, "uce04", [3, 2])
    ss.summarize(cfg, "uce04", [tmp_path / "uce04_001.fasta"],
                 host_label="bwa-mem2 (3 accessions)")
    out = capsys.readouterr().out
    assert "Summary" in out and "uce04" in out
