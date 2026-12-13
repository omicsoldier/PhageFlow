"""Tests for the final per-candidate output bundle (phageflow bundle)."""
import json
from pathlib import Path

from click.testing import CliRunner

from phageflow.cli import cli
from phageflow.modules import bundle
from phageflow.utils.config import Config


def _make_tree(base: Path, sample="uce01", cid="uce01_001"):
    """Lay down a minimal results/reports tree for one candidate."""
    results = base / "results"
    reports = base / "reports"

    # annotation-ready genome
    phages = results / "06_quality" / sample / "annotation_ready" / "phages"
    phages.mkdir(parents=True)
    (phages / f"{cid}.fasta").write_text(">c1\nACGTACGTACGT\n")

    # annotation artifacts
    ann = results / "07_annotation" / sample / cid
    (ann / "pharokka").mkdir(parents=True)
    (ann / "plots").mkdir(parents=True)
    (ann / "pharokka" / f"{cid}.gbk").write_text("LOCUS pharokka\n")
    (ann / "pharokka" / f"{cid}.gff").write_text("##gff-version 3\n")
    (ann / "pharokka" / "phanotate.faa").write_text(">p1\nMKV\n")
    (ann / "pharokka" / f"{cid}_cds_final_merged_output.tsv").write_text("gene\tannot\n")
    (ann / "plots" / f"{cid}.png").write_text("PNG")
    (ann / "plots" / f"{cid}.svg").write_text("<svg/>")

    # per-candidate report summaries (08..14)
    for step, kind in (("08_resistance", "resistance"), ("09_lifestyle", "lifestyle"),
                       ("10_taxonomy", "taxonomy"), ("14_therapeutic", "therapeutic")):
        d = reports / step / sample / cid
        d.mkdir(parents=True)
        (d / f"{cid}_{kind}_summary.tsv").write_text("status\nok\n")

    # manifest with a display_name + taxon (genus) + Module 06 quality tier
    reports.mkdir(parents=True, exist_ok=True)
    (reports / "candidates_manifest.tsv").write_text(
        "candidate_id\tdisplay_name\ttaxmyphage_genus\ttier\tgenome_class\tlifestyle\n"
        f"{cid}\tTaipeivirus sp. {cid}\tTaipeivirus\tcomplete\tcomplete\tLytic\n")

    cfg = Config(workdir=base)
    cfg.set_output_dir(results)
    cfg.set_reports_dir(reports)
    return cfg, sample, cid


def test_bundle_collects_and_names_by_display_name(tmp_path: Path):
    cfg, sample, cid = _make_tree(tmp_path)
    dests = bundle.run(cfg, sample_id=sample)
    assert len(dests) == 1
    dest = dests[0]
    # folder named {candidate_id}-{taxon} (id first → sorts by quality order),
    # grouped under its numbered Module 06 quality-tier subfolder
    assert dest.name == f"{cid}-Taipeivirus"
    assert dest.parent == tmp_path / "final" / sample / "1_complete"

    # the expected artifacts landed
    assert (dest / "sequence" / f"{cid}.fasta").exists()
    assert (dest / "annotation" / f"{cid}.gbk").read_text() == "LOCUS pharokka\n"
    assert (dest / "annotation" / f"{cid}.gff").exists()
    assert (dest / "annotation" / f"{cid}_proteins.faa").exists()
    assert (dest / "plots" / f"{cid}.png").exists()
    assert (dest / "plots" / f"{cid}.svg").exists()
    assert (dest / "reports" / f"{cid}_resistance_summary.tsv").exists()
    assert (dest / "reports" / f"{cid}_therapeutic_summary.tsv").exists()

    # generated files
    assert "Taipeivirus sp." in (dest / "REPORT.md").read_text()
    data = json.loads((dest / "candidate.json").read_text())
    assert data["candidate"]["genome_class"] == "complete"
    assert any("sequence" in p for p in data["files"])


def test_bundle_links_by_default_no_copy(tmp_path: Path):
    """Default mode must not duplicate bytes: the genome is a hard link or symlink."""
    cfg, sample, cid = _make_tree(tmp_path)
    dest = bundle.run(cfg, sample_id=sample)[0]
    linked = dest / "sequence" / f"{cid}.fasta"
    src = tmp_path / "results" / "06_quality" / sample / "annotation_ready" / "phages" / f"{cid}.fasta"
    assert linked.is_symlink() or linked.stat().st_ino == src.stat().st_ino


def test_bundle_copy_is_independent(tmp_path: Path):
    cfg, sample, cid = _make_tree(tmp_path)
    dest = bundle.run(cfg, sample_id=sample, copy=True)[0]
    linked = dest / "sequence" / f"{cid}.fasta"
    assert not linked.is_symlink()
    src = tmp_path / "results" / "06_quality" / sample / "annotation_ready" / "phages" / f"{cid}.fasta"
    assert linked.stat().st_ino != src.stat().st_ino


def test_bundle_is_idempotent(tmp_path: Path):
    cfg, sample, cid = _make_tree(tmp_path)
    first = bundle.run(cfg, sample_id=sample)[0]
    # second run must not raise and must leave the bundle intact
    second = bundle.run(cfg, sample_id=sample)[0]
    assert first == second
    assert (second / "sequence" / f"{cid}.fasta").exists()


def test_bundle_missing_module_is_skipped_not_fatal(tmp_path: Path):
    cfg, sample, cid = _make_tree(tmp_path)
    # remove taxonomy summary: bundle must still succeed, just without that file
    (tmp_path / "reports" / "10_taxonomy" / sample / cid
     / f"{cid}_taxonomy_summary.tsv").unlink()
    dest = bundle.run(cfg, sample_id=sample)[0]
    assert not (dest / "reports" / f"{cid}_taxonomy_summary.tsv").exists()
    assert (dest / "reports" / f"{cid}_resistance_summary.tsv").exists()


def test_bundle_cli_requires_sample_or_genome(tmp_path: Path):
    res = CliRunner().invoke(cli, ["bundle", "-o", str(tmp_path / "o")])
    assert res.exit_code == 1
    assert "--sample-id" in res.output


def test_bundle_unknown_candidate_falls_back_to_unclassified(tmp_path: Path):
    """A candidate absent from the manifest gets the 'unclassified' taxon slug
    and lands in the trailing '9_other' tier bucket."""
    cfg, sample, cid = _make_tree(tmp_path)
    (tmp_path / "reports" / "candidates_manifest.tsv").unlink()
    dest = bundle.run(cfg, sample_id=sample)[0]
    assert dest.name == f"{cid}-unclassified"
    assert dest.parent == tmp_path / "final" / sample / "9_other"


def test_tier_dir_maps_all_quality_tiers():
    # each Module 06 tier → its numbered subfolder; unknown/missing → 9_other
    assert bundle._tier_dir({"tier": "complete"}) == "1_complete"
    assert bundle._tier_dir({"tier": "high-quality"}) == "2_high-quality"
    assert bundle._tier_dir({"tier": "medium-quality"}) == "3_medium-quality"
    assert bundle._tier_dir({"tier": "large-nd"}) == "4_large-nd"
    assert bundle._tier_dir({"tier": "bin-rescue"}) == "5_bin-rescue"
    assert bundle._tier_dir({}) == "9_other"
    # falls back to checkv_quality when tier is absent
    assert bundle._tier_dir({"checkv_quality": "complete"}) == "1_complete"


def test_bundle_backs_up_assembly_graph(tmp_path: Path):
    """The retained SPAdes GFA/FASTG is backed up once per sample for Bandage."""
    cfg, sample, cid = _make_tree(tmp_path)
    spades = cfg.results("03_assembly") / f"{sample}_spades"
    spades.mkdir(parents=True)
    (spades / "assembly_graph_with_scaffolds.gfa").write_text("H\tVN:Z:1.0\n")
    (spades / "assembly_graph.fastg").write_text(">node\n")

    bundle.run(cfg, sample_id=sample)

    gdir = tmp_path / "final" / sample / "assembly_graph"
    assert (gdir / "assembly_graph_with_scaffolds.gfa").exists()
    assert (gdir / "assembly_graph.fastg").exists()


def test_bundle_no_assembly_graph_dir_is_silent(tmp_path: Path):
    """No SPAdes dir → no assembly_graph folder and no crash."""
    cfg, sample, cid = _make_tree(tmp_path)
    bundle.run(cfg, sample_id=sample)
    assert not (tmp_path / "final" / sample / "assembly_graph").exists()


def test_taxon_slug_rank_precedence():
    # genus > family > genomad_family > unclassified
    assert bundle._taxon_slug({"taxmyphage_genus": "Taipeivirus",
                               "taxmyphage_family": "Zobellviridae"}) == "Taipeivirus"
    assert bundle._taxon_slug({"taxmyphage_family": "Zobellviridae"}) == "Zobellviridae"
    assert bundle._taxon_slug({"genomad_family": "Siphoviridae"}) == "Siphoviridae"
    assert bundle._taxon_slug({}) == "unclassified"
    # "Unknown" and blanks are ignored, falling through to the next rank
    assert bundle._taxon_slug({"taxmyphage_genus": "Unknown",
                               "genomad_family": "Myoviridae"}) == "Myoviridae"
    assert bundle._taxon_slug({"taxmyphage_genus": "  ",
                               "taxmyphage_family": "Unknown"}) == "unclassified"
    # slugified (spaces/punctuation → underscore)
    assert bundle._taxon_slug({"taxmyphage_genus": "Candidatus Foo-bar"}) == "Candidatus_Foo_bar"
