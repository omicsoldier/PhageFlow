"""Tests for the stable candidate naming scheme and the run-level manifest."""
from __future__ import annotations

from pathlib import Path

from phageflow.modules import manifest, quality
from phageflow.utils.config import Config


def _ann_contig(family: str, completeness: float, length: int) -> dict:
    return {
        "tier":            quality._TIER_COMPLETE,
        "naming_level":    family,
        "genomad_family":  family,
        "genetic_code":    11,
        "contig_length":   length,
        "completeness":    completeness,
        "topology":        "DTR",
        "checkv_quality":  "Complete",
        "viral_genes":     20,
        "host_genes":      0,
        "kmer_freq":       1.0,
        "genome_copies":   1.0,
        "termini_type":    "DTR",
        "checkv_warnings": "",
        "completeness_method": "aai",
    }


def test_candidate_ids_are_stable_and_taxonomy_free(tmp_path: Path):
    # Two annotation-ready contigs of *different* geNomad families.
    contigs = {
        "ctgA": _ann_contig("Ackermannviridae", completeness=100.0, length=157_000),
        "ctgB": _ann_contig("Drexlerviridae",   completeness=95.0,  length=48_000),
    }
    seqs = {"ctgA": "ACGT" * 10, "ctgB": "TTGG" * 10}
    phages = tmp_path / "phages"; phages.mkdir()
    prov   = tmp_path / "prov";   prov.mkdir()
    drafts = tmp_path / "drafts"; drafts.mkdir()
    rpt    = tmp_path / "rpt";    rpt.mkdir()

    quality._write_outputs(contigs, seqs, phages, prov, drafts, rpt, sample_id="S1")

    # IDs carry the sample, not the family, and are ordered best-first.
    assert contigs["ctgA"]["candidate_id"] == "S1_candidate_001"
    assert contigs["ctgB"]["candidate_id"] == "S1_candidate_002"
    assert {p.name for p in phages.glob("*.fasta")} == {
        "S1_candidate_001.fasta", "S1_candidate_002.fasta",
    }
    # geNomad family is preserved as metadata in rename_map.tsv.
    text = (rpt / "rename_map.tsv").read_text()
    assert "genomad_family" in text.splitlines()[0]
    assert "Ackermannviridae" in text


def test_label_precedence_and_source():
    f = manifest._label
    assert f("S1_candidate_001", "Taipeivirus", "Ackermannviridae", "Ackermannviridae") \
        == ("Taipeivirus sp. S1_candidate_001", "taxmyphage_genus")
    # no genus, taxmyPHAGE family present
    assert f("S1_candidate_002", "", "Ackermannviridae", "Ackermannviridae") \
        == ("Ackermannviridae phage S1_candidate_002", "taxmyphage_family")
    # only geNomad family (taxmyPHAGE not run)
    assert f("S1_candidate_003", "", "", "Drexlerviridae") \
        == ("Drexlerviridae phage S1_candidate_003", "genomad_family")
    # nothing resolved
    assert f("S1_candidate_004", "", "", "Unknown") \
        == ("unclassified phage S1_candidate_004", "unclassified")


def _write_tsv(path: Path, header: list[str], row: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\t".join(header) + "\n" + "\t".join(row) + "\n")


def test_manifest_build_joins_quality_and_taxonomy(tmp_path: Path):
    cfg = Config()
    cfg.workdir = tmp_path
    cfg._output_dir  = tmp_path / "results"
    cfg._reports_dir = tmp_path / "reports"
    sid = "S1"
    cid = "S1_candidate_001"

    # Candidate FASTA (only its stem is read).
    genome = tmp_path / f"{cid}.fasta"
    genome.write_text(">x\nACGT\n")

    _write_tsv(
        cfg.reports("06_quality") / sid / "rename_map.tsv",
        ["seq_name", "candidate_id", "tier", "topology", "genomad_family",
         "checkv_quality", "completeness", "contig_length"],
        ["ctgA", cid, "complete", "DTR", "Ackermannviridae",
         "Complete", "100.0", "157511"],
    )
    _write_tsv(
        cfg.reports("10_taxonomy") / sid / cid / f"{cid}_taxonomy_summary.tsv",
        ["sample_id", "candidate_id", "status", "family", "genus", "species"],
        [sid, cid, "ok", "Ackermannviridae", "Taipeivirus", "Taipeivirus new_name"],
    )
    _write_tsv(
        cfg.reports("14_therapeutic") / sid / cid / f"{cid}_therapeutic_summary.tsv",
        ["sample_id", "candidate_id", "verdict"],
        [sid, cid, "REVIEW"],
    )

    path = manifest.build(cfg, sample_id=sid, candidates=[genome])
    assert path is not None and path.exists()

    import csv
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 1
    r = rows[0]
    assert r["candidate_id"] == cid
    # name evolution is tracked: geNomad family → taxmyPHAGE genus
    assert r["provisional_name"] == "Ackermannviridae phage S1_candidate_001"
    assert r["display_name"] == "Taipeivirus sp. S1_candidate_001"
    assert r["name_source"] == "taxmyphage_genus"
    assert r["name_changed"] == "YES"
    assert r["genomad_family"] == "Ackermannviridae"
    assert r["taxmyphage_genus"] == "Taipeivirus"
    assert r["length_bp"] == "157511"
    assert r["therapeutic_verdict"] == "REVIEW"


def test_manifest_build_no_candidates_returns_none(tmp_path: Path):
    cfg = Config()
    cfg.workdir = tmp_path
    cfg._reports_dir = tmp_path / "reports"
    assert manifest.build(cfg, sample_id="S1", candidates=[]) is None
