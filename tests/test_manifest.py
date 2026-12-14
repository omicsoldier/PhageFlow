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
    # Two annotation-ready contigs of *different* geNomad families + one draft.
    contigs = {
        "ctgA": _ann_contig("Ackermannviridae", completeness=100.0, length=157_000),
        "ctgB": _ann_contig("Drexlerviridae",   completeness=95.0,  length=48_000),
        "ctgC": {**_ann_contig("Phage", completeness=30.0, length=9_000),
                 "tier": quality._TIER_LQ_DRAFT},
    }
    seqs = {"ctgA": "ACGT" * 10, "ctgB": "TTGG" * 10, "ctgC": "AATT" * 10}
    phages = tmp_path / "phages"; phages.mkdir()
    prov   = tmp_path / "prov";   prov.mkdir()
    drafts = tmp_path / "drafts"; drafts.mkdir()
    rpt    = tmp_path / "rpt";    rpt.mkdir()

    quality._write_outputs(contigs, seqs, phages, prov, drafts, rpt, sample_id="S1")

    # Short IDs carry the sample, not the family, and are ordered best-first.
    assert contigs["ctgA"]["candidate_id"] == "S1_001"
    assert contigs["ctgB"]["candidate_id"] == "S1_002"
    assert {p.name for p in phages.glob("*.fasta")} == {
        "S1_001.fasta", "S1_002.fasta",
    }
    # Drafts keep a distinguishing tag and number independently of candidates.
    assert contigs["ctgC"]["candidate_id"] == "S1_draft_001"
    assert {p.name for p in drafts.glob("*.fasta")} == {"S1_draft_001.fasta"}
    # geNomad family is preserved in its own rename_map.tsv column (not just
    # incidentally present via naming_level).
    import csv as _csv
    with open(rpt / "rename_map.tsv", newline="") as fh:
        by_cid = {r["candidate_id"]: r for r in _csv.DictReader(fh, delimiter="\t")}
    assert by_cid["S1_001"]["genomad_family"] == "Ackermannviridae"
    assert by_cid["S1_002"]["genomad_family"] == "Drexlerviridae"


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
        ["sample_id", "candidate_id", "genome_class"],
        [sid, cid, "draft"],
    )
    _write_tsv(
        cfg.reports("13_compare") / sid / "compare_clusters.tsv",
        ["sample_id", "candidate_id", "species_cluster", "genus_cluster",
         "representative", "n_redundant_with"],
        [sid, cid, "1", "1", "YES", "0"],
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
    assert r["genome_class"] == "draft"
    # Module 13 cluster assignment is folded in (multi-phage disambiguation).
    assert r["species_cluster"] == "1"
    assert r["is_representative"] == "YES"
    assert r["n_redundant_with"] == "0"
    # Content fingerprint is a stable 12-hex identity, independent of _NNN order.
    assert len(r["genome_sha1"]) == 12
    assert all(c in "0123456789abcdef" for c in r["genome_sha1"])
    # Ensemble completeness with only CheckV present: one source, "single".
    assert r["ensemble_agreement"] == "single"
    assert float(r["ensemble_completeness"]) > 0.9


def test_manifest_ensemble_fuses_checkv_rescue_and_genomad(tmp_path: Path):
    cfg = Config()
    cfg.workdir = tmp_path
    cfg._output_dir  = tmp_path / "results"
    cfg._reports_dir = tmp_path / "reports"
    sid, cid = "S1", "S1_candidate_001"

    genome = tmp_path / f"{cid}.fasta"
    genome.write_text(">x\nACGT\n")

    # rename_map carries the representative contig (seq_name), CheckV
    # completeness and the geNomad virus score.
    _write_tsv(
        cfg.reports("06_quality") / sid / "rename_map.tsv",
        ["seq_name", "candidate_id", "tier", "topology", "genomad_family",
         "virus_score", "checkv_quality", "completeness", "contig_length"],
        ["NODE_1", cid, "complete", "DTR", "Ackermannviridae",
         "0.98", "Complete", "95.0", "157511"],
    )
    # rescue scored TSV, keyed by the same contig name.
    _write_tsv(
        cfg.results("rescue_signals") / sid / f"{sid}_rescue_scored.tsv",
        ["contig", "length", "confidence", "calibrated_confidence",
         "conformal_set", "completeness_class", "strong_signals", "rationale"],
        ["NODE_1", "157511", "0.95", "0.97", "complete", "complete", "1", "DTR"],
    )

    path = manifest.build(cfg, sample_id=sid, candidates=[genome])
    import csv
    with open(path, newline="") as f:
        r = list(csv.DictReader(f, delimiter="\t"))[0]
    # Two agreeing high estimators (CheckV 0.95, rescue 0.97) → high & "agree".
    assert r["ensemble_agreement"] == "agree"
    assert float(r["ensemble_completeness"]) > 0.95


def test_manifest_ensemble_blank_without_completeness_evidence(tmp_path: Path):
    cfg = Config()
    cfg.workdir = tmp_path
    cfg._output_dir  = tmp_path / "results"
    cfg._reports_dir = tmp_path / "reports"
    sid, cid = "S1", "S1_candidate_001"
    genome = tmp_path / f"{cid}.fasta"
    genome.write_text(">x\nACGT\n")
    # rename_map with no completeness and no rescue TSV → ensemble blank.
    _write_tsv(
        cfg.reports("06_quality") / sid / "rename_map.tsv",
        ["seq_name", "candidate_id", "tier", "completeness"],
        ["NODE_1", cid, "complete", ""],
    )
    path = manifest.build(cfg, sample_id=sid, candidates=[genome])
    import csv
    with open(path, newline="") as f:
        r = list(csv.DictReader(f, delimiter="\t"))[0]
    assert r["ensemble_completeness"] == ""
    assert r["ensemble_agreement"] == ""


def test_genome_sha1_is_order_independent(tmp_path: Path):
    # Same sequence, different candidate_id / header → same fingerprint.
    a = tmp_path / "S1_candidate_001.fasta"
    b = tmp_path / "S2_candidate_007.fasta"
    a.write_text(">one\nACGTACGTAC\nGTACGT\n")
    b.write_text(">another header\nacgtacgtacgtacgt\n")
    assert manifest._genome_sha1(a) == manifest._genome_sha1(b)


def test_manifest_build_no_candidates_returns_none(tmp_path: Path):
    cfg = Config()
    cfg.workdir = tmp_path
    cfg._reports_dir = tmp_path / "reports"
    assert manifest.build(cfg, sample_id="S1", candidates=[]) is None


# ── Relative abundance (RPKM/TPM-style from mean depth) ──────────────────────────

def test_relative_abundance_normalises_depth(tmp_path: Path):
    cands = [tmp_path / "S1_candidate_001.fasta",
             tmp_path / "S1_candidate_002.fasta",
             tmp_path / "S1_candidate_003.fasta"]
    for c in cands:
        c.write_text(">x\nACGT\n")
    rename = {
        "S1_candidate_001": {"mean_depth": "300.0"},
        "S1_candidate_002": {"mean_depth": "100.0"},
        "S1_candidate_003": {"mean_depth": "100.0"},
    }
    pct, tpm = manifest._relative_abundance(cands, rename)
    assert pct["S1_candidate_001"] == "60.00"
    assert pct["S1_candidate_002"] == "20.00"
    # TPM sums to 1e6 across candidates with coverage
    assert abs(sum(float(v) for v in tpm.values()) - 1_000_000.0) < 1.0
    assert tpm["S1_candidate_001"] == "600000.0"


def test_relative_abundance_blank_without_depth(tmp_path: Path):
    cands = [tmp_path / "S1_candidate_001.fasta"]
    cands[0].write_text(">x\nACGT\n")
    # No mean_depth column at all → no coverage data → blank
    pct, tpm = manifest._relative_abundance(cands, {"S1_candidate_001": {}})
    assert pct == {} and tpm == {}


def test_relative_abundance_skips_zero_depth(tmp_path: Path):
    cands = [tmp_path / "S1_candidate_001.fasta",
             tmp_path / "S1_candidate_002.fasta"]
    for c in cands:
        c.write_text(">x\nACGT\n")
    rename = {
        "S1_candidate_001": {"mean_depth": "0.0"},
        "S1_candidate_002": {"mean_depth": "50.0"},
    }
    pct, tpm = manifest._relative_abundance(cands, rename)
    # candidate with zero depth is excluded; the covered one is 100%
    assert "S1_candidate_001" not in pct
    assert pct["S1_candidate_002"] == "100.00"


def test_manifest_build_writes_relative_abundance(tmp_path: Path):
    cfg = Config()
    cfg.workdir = tmp_path
    cfg._output_dir  = tmp_path / "results"
    cfg._reports_dir = tmp_path / "reports"
    sid = "S1"
    genomes = []
    rows_rm = [["seq_name", "candidate_id", "tier", "completeness",
                "contig_length", "mean_depth"]]
    for i, depth in enumerate((750.0, 250.0), start=1):
        cid = f"S1_candidate_{i:03d}"
        g = tmp_path / f"{cid}.fasta"
        g.write_text(">x\nACGT\n")
        genomes.append(g)
        rows_rm.append([f"ctg{i}", cid, "medium-quality", "60.0", "40000", str(depth)])

    rm_path = cfg.reports("06_quality") / sid / "rename_map.tsv"
    rm_path.parent.mkdir(parents=True, exist_ok=True)
    rm_path.write_text("\n".join("\t".join(r) for r in rows_rm) + "\n")

    path = manifest.build(cfg, sample_id=sid, candidates=genomes)
    import csv
    with open(path, newline="") as f:
        rows = {r["candidate_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    assert rows["S1_candidate_001"]["rel_abundance_pct"] == "75.00"
    assert rows["S1_candidate_002"]["rel_abundance_pct"] == "25.00"
    assert rows["S1_candidate_001"]["mean_depth"] == "750.0"
    assert rows["S1_candidate_001"]["rel_abundance_tpm"] == "750000.0"
