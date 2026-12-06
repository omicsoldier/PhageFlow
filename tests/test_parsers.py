"""Tests for output parsers in the pipeline modules (no external tools needed)."""
import json
from pathlib import Path

from phageflow.modules import coverage, host_removal, qc, viral_id
from phageflow.utils import status
from phageflow.utils.tools import fasta_stats, q


# ── coverage ──────────────────────────────────────────────────────────────────

def test_coverm_header_trimmed_mean_not_confused_with_mean(tmp_path: Path):
    tsv = tmp_path / "cov.tsv"
    prefix = "s_contigs.fasta/s_R1.fastq.gz"
    tsv.write_text(
        f"Contig\t{prefix} Mean\t{prefix} Trimmed Mean\t{prefix} Covered Bases\t{prefix} Variance\n"
        "c1\t100.0\t90.0\t5000\t400.0\n"
    )
    (m,) = coverage._parse_coverage(tsv)
    assert m["mean_cov"] == 100.0
    assert m["trimmed_mean"] == 90.0
    assert m["covered_bases"] == 5000
    assert abs(m["cv"] - 0.2) < 1e-9


def test_coverage_breadth_computed_from_contig_length(tmp_path: Path):
    prefix = "s_contigs.fasta/s_R1.fastq.gz"
    tsv = tmp_path / "cov.tsv"
    tsv.write_text(
        f"Contig\t{prefix} Mean\t{prefix} Trimmed Mean\t{prefix} Covered Bases\t{prefix} Variance\n"
        "c1\t100.0\t90.0\t7000\t400.0\n"      # 7000 / 10000 = 0.70 breadth (< 0.80)
        "c2\t100.0\t90.0\t9500\t400.0\n"      # 9500 / 10000 = 0.95 breadth (ok)
    )
    fasta = tmp_path / "contigs.fasta"
    fasta.write_text(
        ">c1 some description\n" + "A" * 10000 + "\n"
        ">c2\n" + "A" * 10000 + "\n"
    )

    metrics = coverage._parse_coverage(tsv, fasta)
    by = {m["contig"]: m for m in metrics}
    assert by["c1"]["length"] == 10000
    assert abs(by["c1"]["breadth"] - 0.70) < 1e-9
    assert abs(by["c2"]["breadth"] - 0.95) < 1e-9

    warns: list = []
    stats = coverage._evaluate_coverage(metrics, warns)
    assert stats["n_low_breadth"] == "1"          # only c1 is below 80%



# ── qc ────────────────────────────────────────────────────────────────────────

def test_fastp_json_and_summary_tsv(tmp_path: Path):
    j = tmp_path / "fastp.json"
    j.write_text(json.dumps({
        "summary": {
            "before_filtering": {"total_reads": 1_000_000},
            "after_filtering": {"total_reads": 900_000, "total_bases": 5_000_000,
                                "gc_content": 0.5, "q20_rate": 0.98, "q30_rate": 0.9},
        },
        "duplication": {"rate": 0.1},
    }))
    m = qc._parse_fastp_json(j)
    assert m["pct_pass"] == "90.0%"
    assert m["est_coverage_typical"] == "100x"
    out = tmp_path / "qc_summary.tsv"
    qc._save_tsv("s1", m, out)
    header, row = out.read_text().splitlines()
    rec = dict(zip(header.split("\t"), row.split("\t")))
    assert rec["est_coverage_50kb"] == "100x"


def test_read_length_detection(tmp_path: Path):
    fq = tmp_path / "r.fastq"
    fq.write_text("".join(f"@r{i}\n{'A' * 250}\n+\n{'I' * 250}\n" for i in range(10)))
    assert qc._detect_read_length(fq) == 250
    assert qc._read_length_params(250)["length_required"] == 75
    assert qc._read_length_params(150) == {}


# ── host removal (Kraken2 reports) ────────────────────────────────────────────

K2_REPORT = "\n".join([
    " 10.00\t100\t100\tU\t0\tunclassified",
    " 90.00\t900\t0\tR\t1\troot",
    " 60.00\t600\t0\tD\t2\t  Bacteria",
    " 60.00\t600\t0\tP\t1224\t    Pseudomonadota",
    " 50.00\t500\t0\tG\t561\t      Escherichia",
    " 50.00\t500\t500\tS\t562\t        Escherichia coli",
    "  5.00\t50\t50\tS\t573\t        Klebsiella pneumoniae",
    " 30.00\t300\t0\tD\t10239\t  Viruses",
    " 30.00\t300\t300\tS\t10710\t    Escherichia phage lambda",
]) + "\n"


def test_contaminant_taxids_are_species_only(tmp_path: Path):
    rep = tmp_path / "k2.report"
    rep.write_text(K2_REPORT)
    taxids = host_removal._parse_contaminants_from_report(rep, min_pct=1.0)
    # phylum (1224) and genus (561) must not be downloaded as references
    assert taxids == [562, 573]


def test_viral_taxids(tmp_path: Path):
    rep = tmp_path / "k2.report"
    rep.write_text(K2_REPORT)
    assert host_removal._parse_viral_taxids(rep) == {10239, 10710}


def test_level_a_genus_detection(tmp_path: Path, monkeypatch):
    from phageflow.utils.config import Config

    k2_db = tmp_path / "k2"; k2_db.mkdir()
    cfg = Config(workdir=tmp_path)
    cfg.databases.kraken2 = k2_db
    r1 = tmp_path / "r1.fq.gz"; r1.write_bytes(b"x")
    r2 = tmp_path / "r2.fq.gz"; r2.write_bytes(b"x")
    rpt = tmp_path / "rpt"; rpt.mkdir()

    def fake_run(cmd, **kw):
        if cmd[0] == "bash":  # seqtk subsample
            (rpt / "s_la_sub_R1.fq").write_text("@a\nA\n+\nI\n")
            (rpt / "s_la_sub_R2.fq").write_text("@a\nA\n+\nI\n")
        else:  # kraken2
            (rpt / "s_levelA_contamination.report").write_text(K2_REPORT)

    monkeypatch.setattr(host_removal.subprocess, "run", fake_run)
    warnings: list[str] = []
    host_removal._level_a_check(r1, r2, rpt, "s", cfg, warnings)
    assert len(warnings) == 1
    assert "Escherichia (50.0%)" in warnings[0]


# ── viral id ──────────────────────────────────────────────────────────────────

def test_virus_summary_tiers(tmp_path: Path):
    tsv = tmp_path / "x_virus_summary.tsv"
    tsv.write_text(
        "seq_name\tlength\ttopology\tcoordinates\tn_genes\tgenetic_code\tvirus_score\t"
        "fdr\tn_hallmarks\tmarker_enrichment\ttaxonomy\n"
        "SPAdes|NODE_1\t40000\tDTR\tNA\t50\t11\t0.95\tNA\t5\t10\t"
        "Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;Drexlerviridae\n"
        "MEGAHIT|k141_2\t5000\tNo terminal repeats\tNA\t5\t15\t0.5\tNA\t0\t1\t\n"
        "MEGAHIT|k141_3\t1000\tNo terminal repeats\tNA\t1\t11\t0.5\tNA\t0\t1\t\n"
    )
    hits = viral_id._parse_virus_summary(tsv, 0.7, 0.4, 3000)
    assert hits["SPAdes|NODE_1"]["status"] == "main"
    assert hits["SPAdes|NODE_1"]["family"] == "Drexlerviridae"
    assert hits["MEGAHIT|k141_2"]["status"] == "rescued"
    assert hits["MEGAHIT|k141_2"]["genetic_code"] == 15
    assert "MEGAHIT|k141_3" not in hits  # too short to rescue


def test_genetic_codes_from_genes_handles_pipes(tmp_path: Path):
    tsv = tmp_path / "x_virus_genes.tsv"
    tsv.write_text(
        "gene\tstart\tend\tlength\tstrand\tgc_content\tgenetic_code\n"
        "SPAdes|NODE_1_length_100_1\t1\t90\t90\t1\t0.5\t15\n"
        "SPAdes|NODE_1_length_100_2\t100\t190\t90\t1\t0.5\t15\n"
        "other_1\t1\t90\t90\t1\t0.5\t11\n"
    )
    codes = viral_id._parse_genetic_codes_from_genes(tsv, {"SPAdes|NODE_1_length_100"})
    assert codes == {"SPAdes|NODE_1_length_100": 15}


def test_genomad_min_score_uses_rescue_threshold(tmp_path: Path, monkeypatch):
    from phageflow.utils.config import Config

    captured = {}
    monkeypatch.setattr(viral_id, "run_silent", lambda cmd, **kw: captured.setdefault("cmd", cmd))
    cfg = Config(workdir=tmp_path)
    contigs = tmp_path / "s_contigs.fasta"; contigs.write_text(">a\nACGT\n")
    viral_id._run_genomad(contigs, tmp_path / "g", tmp_path / "db", cfg, tmp_path / "log", True)
    cmd = captured["cmd"]
    assert cmd[cmd.index("--min-score") + 1] == str(cfg.genomad.rescue_min_score)


def test_parse_taxonomy():
    t = viral_id._parse_taxonomy("Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes")
    assert t == {"family": "Unknown", "finest": "Caudoviricetes", "naming_level": "Caudoviricetes"}
    assert viral_id._parse_taxonomy("")["naming_level"] == "Phage"


def test_virsorter2_scores_parsing(tmp_path: Path):
    tsv = tmp_path / "final-viral-score.tsv"
    tsv.write_text(
        "seqname\tdsDNAphage\tssDNA\tmax_score\tmax_score_group\tlength\thallmark\tviral\tcellular\n"
        "SPAdes|NODE_1||full\t0.98\t0.1\t0.98\tdsDNAphage\t40000\t5\t0.9\t0.1\n"
        "SPAdes|NODE_1||1_partial\t0.80\t0.1\t0.80\tdsDNAphage\t20000\t2\t0.8\t0.2\n"
        "MEGAHIT|k141_2||full\t0.2\t0.75\t0.75\tssDNA\t5000\t1\t0.7\t0.3\n"
    )
    hits = viral_id._parse_virsorter2_scores(tsv)
    # base contig id = part before '||'; fragments collapse to the highest score
    assert set(hits) == {"SPAdes|NODE_1", "MEGAHIT|k141_2"}
    assert hits["SPAdes|NODE_1"]["score"] == 0.98
    assert hits["MEGAHIT|k141_2"]["group"] == "ssDNA"


def test_apply_consensus_tiers():
    hits = {
        "A": {"status": "main"},     # geNomad main + VS2 → high
        "B": {"status": "main"},     # geNomad main, no VS2 → medium
        "C": {"status": "rescued"},  # geNomad rescued + VS2 → medium
        "D": {"status": "rescued"},  # geNomad rescued, no VS2 → low
    }
    vs2 = {"A": {"score": 0.9, "group": "dsDNAphage"},
           "C": {"score": 0.6, "group": "ssDNA"}}
    counts = viral_id._apply_consensus(hits, vs2)
    assert hits["A"]["viral_confidence"] == "high"
    assert hits["B"]["viral_confidence"] == "medium"
    assert hits["C"]["viral_confidence"] == "medium"
    assert hits["D"]["viral_confidence"] == "low"
    assert counts["high"] == 1 and counts["medium"] == 2 and counts["low"] == 1
    assert counts["vs2_confirmed"] == 2
    assert hits["A"]["vs2_called"] == "yes" and hits["A"]["vs2_score"] == "0.900"
    assert hits["B"]["vs2_called"] == "no"


def test_apply_consensus_genomad_only():
    hits = {"A": {"status": "main"}, "B": {"status": "rescued"}}
    counts = viral_id._apply_consensus(hits, None)
    assert all(v["viral_confidence"] == "genomad_only" for v in hits.values())
    assert counts["genomad_only"] == 2
    assert hits["A"]["vs2_called"] == "NA"


def test_apply_consensus_provirus_matches_parent_contig():
    # geNomad provirus seq_name carries a |provirus suffix; VS2 scores the
    # whole parent contig, so the consensus must match it to the parent id.
    hits = {"contig7|provirus_1_5000": {"status": "main"}}
    vs2 = {"contig7": {"score": 0.8, "group": "dsDNAphage"}}
    counts = viral_id._apply_consensus(hits, vs2)
    assert hits["contig7|provirus_1_5000"]["viral_confidence"] == "high"
    assert hits["contig7|provirus_1_5000"]["vs2_called"] == "yes"
    assert counts["vs2_confirmed"] == 1


# ── utils ─────────────────────────────────────────────────────────────────────

def test_fasta_stats(tmp_path: Path):
    fa = tmp_path / "a.fa"
    fa.write_text(">a\nAAAA\nAA\n>b\nAAAA\n>c\nAA\n")
    assert fasta_stats(fa) == {"n": 3, "total_bp": 12, "largest_bp": 6, "n50": 6}


def test_shell_quote():
    assert q(Path("/a b/c")) == "'/a b/c'"


def test_status_roundtrip(tmp_path: Path):
    status.mark(tmp_path, "s1", "qc", "running")
    status.mark(tmp_path, "s1", "qc", "completed", notes="ok")
    status.mark(tmp_path, "s2", "qc", "failed")
    assert status.is_completed(tmp_path, "s1", "qc")
    assert not status.is_completed(tmp_path, "s2", "qc")
    rows = status.get_all(tmp_path)
    assert [r["status"] for r in rows] == ["completed", "failed"]
    assert rows[0]["started_at"] and rows[0]["finished_at"]


# ── provenance ──────────────────────────────────────────────────────────────

def test_provenance_write_and_collect(tmp_path: Path):
    from phageflow.utils import provenance
    from phageflow.utils.config import Config

    cfg = Config()
    out = provenance.write(cfg, tmp_path)
    assert out.exists()
    text = out.read_text()
    assert "phageflow_version" in text
    assert "\ntool\t" in text

    rows = provenance.collect(cfg)
    cats = {r["category"] for r in rows}
    assert {"run", "tool", "database"} <= cats
    # Absent tools are reported, never crash the collector.
    assert any(r["name"] == "fastp" for r in rows)


# ── safe zip extraction ───────────────────────────────────────────────────────

def test_safe_extract_zip_blocks_traversal(tmp_path: Path):
    import zipfile
    import pytest
    from phageflow.utils.tools import safe_extract_zip

    good = tmp_path / "good.zip"
    with zipfile.ZipFile(good, "w") as z:
        z.writestr("genome/seq.fna", ">c1\nACGT\n")
    dest = tmp_path / "out_good"
    safe_extract_zip(good, dest)
    assert (dest / "genome" / "seq.fna").exists()

    evil = tmp_path / "evil.zip"
    with zipfile.ZipFile(evil, "w") as z:
        z.writestr("../escape.fna", "x")
    with pytest.raises(ValueError):
        safe_extract_zip(evil, tmp_path / "out_evil")


# ── lifestyle ──────────────────────────────────────────────────────────────

# Real PhaStyle output header (bin/PhaStyle.py, verified by running it).
_PHASTYLE_HDR = "sequence_id\tfasta_id\tpredicted_label\tscore_temperate\tscore_virulent\n"


def test_lifestyle_parse_phastyle_single_contig(tmp_path: Path):
    from phageflow.modules import lifestyle
    tsv = tmp_path / "pred.tsv"
    tsv.write_text(_PHASTYLE_HDR + "0\tc1\tvirulent\t0.08\t0.92\n")
    r = lifestyle._parse_phastyle(tsv)
    assert r == {"call": "lytic", "prob": "0.9200", "status": "ok"}


def test_lifestyle_parse_phastyle_multi_contig_mean(tmp_path: Path):
    # A fragmented candidate is summarised by the mean class score.
    from phageflow.modules import lifestyle
    tsv = tmp_path / "pred.tsv"
    tsv.write_text(_PHASTYLE_HDR
                   + "0\tc1\ttemperate\t0.90\t0.10\n"
                   + "1\tc2\tvirulent\t0.40\t0.60\n")
    r = lifestyle._parse_phastyle(tsv)
    assert r["status"] == "ok" and r["call"] == "temperate" and r["prob"] == "0.6500"


def test_lifestyle_parse_phastyle_missing_or_empty(tmp_path: Path):
    from phageflow.modules import lifestyle
    assert lifestyle._parse_phastyle(tmp_path / "nope.tsv")["status"] == "error"
    empty = tmp_path / "e.tsv"
    empty.write_text(_PHASTYLE_HDR)
    assert lifestyle._parse_phastyle(empty)["status"] == "error"


def test_lifestyle_run_phastyle_skips_when_unconfigured(tmp_path: Path):
    from types import SimpleNamespace
    from phageflow.modules import lifestyle
    cfg = SimpleNamespace(lifestyle=SimpleNamespace(phastyle_path=None), threads=1)
    r = lifestyle._run_phastyle(tmp_path / "g.fasta", tmp_path, cfg, tmp_path / "l.log")
    assert r["status"] == "missing_tool"


def test_lifestyle_phastyle_env_disables_tensorflow():
    from phageflow.modules import lifestyle
    env = lifestyle._phastyle_env()
    assert env["USE_TF"] == "0" and env["USE_TORCH"] == "1"


def test_lifestyle_run_phastyle_missing_accelerate(tmp_path, monkeypatch):
    """A configured PhaStyle with prokbert present but accelerate absent must be
    caught up front (status missing_accelerate), not left to crash at exit 1."""
    import importlib.util as _ilu
    from types import SimpleNamespace
    from phageflow.modules import lifestyle

    script = tmp_path / "PhaStyle" / "bin" / "PhaStyle.py"
    script.parent.mkdir(parents=True)
    script.write_text("# stub\n")
    cfg = SimpleNamespace(
        lifestyle=SimpleNamespace(phastyle_path=tmp_path / "PhaStyle"), threads=1)

    # prokbert present, accelerate absent — regardless of what the test env has.
    def _fake_spec(name):
        if name == "accelerate":
            return None
        if name == "prokbert":
            return object()
        return _ilu.find_spec(name)

    monkeypatch.setattr(lifestyle.importlib.util, "find_spec", _fake_spec)
    r = lifestyle._run_phastyle(tmp_path / "g.fasta", tmp_path, cfg, tmp_path / "l.log")
    assert r["status"] == "missing_accelerate"


def _ann_cfg(tmp_path: Path):
    from types import SimpleNamespace
    return SimpleNamespace(results=lambda step: tmp_path / "results" / step)


def test_lifestyle_integrase_from_phold_and_category(tmp_path: Path):
    from phageflow.modules import lifestyle
    ann = tmp_path / "results" / "07_annotation" / "s1" / "c1"
    (ann / "pharokka").mkdir(parents=True)
    (ann / "phold").mkdir()
    (ann / "pharokka" / "c1_cds_final_merged_output.tsv").write_text(
        "gene\tannot\tcategory\ng1\thypothetical protein\tunknown function\n")
    (ann / "phold" / "c1_per_cds_predictions.tsv").write_text(
        "cds_id\tfunction\tproduct\ng1\tintegration and excision\ttyrosine integrase\n")
    r = lifestyle._integrase_evidence(_ann_cfg(tmp_path), "s1", "c1")
    assert r["found"] and r["annotation_found"]
    assert r["hits"] == ["integration and excision (phold)"]


def test_lifestyle_integrase_ignores_homologous_recombinases(tmp_path: Path):
    # T4's UvsX-like recombinase is homologous recombination in a lytic phage.
    from phageflow.modules import lifestyle
    ann = tmp_path / "results" / "07_annotation" / "s1" / "c1" / "pharokka"
    ann.mkdir(parents=True)
    (ann / "c1_cds_final_merged_output.tsv").write_text(
        "gene\tannot\tcategory\n"
        "g1\tUvsX-like recombinase\tDNA, RNA and nucleotide metabolism\n"
        "g2\tRecT-like recombinase\tDNA, RNA and nucleotide metabolism\n")
    r = lifestyle._integrase_evidence(_ann_cfg(tmp_path), "s1", "c1")
    assert r["found"] is False and r["annotation_found"] is True


def test_lifestyle_integrase_no_annotation(tmp_path: Path):
    from phageflow.modules import lifestyle
    r = lifestyle._integrase_evidence(_ann_cfg(tmp_path), "s1", "c1")
    assert r == {"found": False, "hits": [], "annotation_found": False}


def test_lifestyle_consensus_integrase_forces_temperate():
    from phageflow.modules import lifestyle
    # Integrase annotated overrides even a high-confidence PhaStyle lytic call.
    pred = {"call": "lytic", "prob": "0.99", "status": "ok"}
    integ = {"found": True, "hits": ["integrase (pharokka)"]}
    call, rationale, flag = lifestyle._consensus(pred, integ, 0.5)
    assert call == "temperate" and flag is True
    assert "integrase" in rationale


def test_lifestyle_consensus_lytic_agreement():
    from phageflow.modules import lifestyle
    pred = {"call": "lytic", "prob": "0.80", "status": "ok"}
    integ = {"found": False, "hits": []}
    call, _r, flag = lifestyle._consensus(pred, integ, 0.5)
    assert call == "lytic" and flag is False


def test_lifestyle_consensus_low_confidence_is_uncertain():
    from phageflow.modules import lifestyle
    pred = {"call": "lytic", "prob": "0.40", "status": "ok"}
    integ = {"found": False, "hits": []}
    call, rationale, flag = lifestyle._consensus(pred, integ, 0.5)
    assert call == "uncertain" and flag is False and "low-conf" in rationale


def test_lifestyle_consensus_no_predictor_uncertain():
    from phageflow.modules import lifestyle
    empty = {"call": "", "prob": "", "status": "missing_tool"}
    integ = {"found": False, "hits": []}
    call, r, flag = lifestyle._consensus(empty, integ, 0.5)
    assert call == "uncertain" and flag is False and "no predictor" in r


# ── taxonomy (taxmyPHAGE) ──────────────────────────────────────────────────

# Real taxmyPHAGE 0.3.x Summary_taxonomy.tsv: pandas to_csv(sep="\t") with its
# unnamed index column, then Genome … Full_taxonomy, Message (actions.py).
_TAX_HDR = ("\tGenome\tRealm\tKingdom\tPhylum\tClass\tOrder\tFamily\t"
            "Subfamily\tGenus\tSpecies\tFull_taxonomy\tMessage\n")


def test_taxonomy_parse_summary(tmp_path: Path):
    from phageflow.modules import taxonomy
    out = tmp_path / "tax"
    out.mkdir()
    (out / "Summary_taxonomy.tsv").write_text(
        _TAX_HDR
        + "0\tc1\tDuplodnaviria\tHeunggongvirae\tUroviricota\tCaudoviricetes\t"
          "Not Defined Yet\tDrexlerviridae\tNot Defined Yet\tWarwickvirus\t"
          "Warwickvirus ccl11\tr__Duplodnaviria;g__Warwickvirus\tGenus+species assigned\n"
    )
    r = taxonomy._parse_summary(out)
    assert r["status"] == "ok"
    assert r["ranks"]["genus"] == "Warwickvirus"
    assert r["ranks"]["species"] == "Warwickvirus ccl11"
    assert r["ranks"]["family"] == "Drexlerviridae"
    assert r["ranks"]["order"] == "" and r["ranks"]["subfamily"] == ""  # placeholders dropped
    assert r["full"].startswith("r__Duplodnaviria")                     # Full_taxonomy read
    assert "assigned" in r["message"]


def test_taxonomy_no_hits_is_novel_genus_not_a_genus(tmp_path: Path):
    # "No hits" is reported inside a normal summary, not via a non-zero exit.
    from phageflow.modules import taxonomy
    (tmp_path / "Summary_taxonomy.tsv").write_text(
        _TAX_HDR
        + "0\tc1\tUnknown\tUnknown\tUnknown\tUnknown\tUnknown\tUnknown\tUnknown\t"
          "New_genus\tNew_species\tr__;g__New_genus\tNo hits were found with the default settings\n"
    )
    r = taxonomy._parse_summary(tmp_path)
    assert r["status"] == "novel_genus"
    assert r["ranks"]["genus"] == "" and r["ranks"]["species"] == ""


def test_taxonomy_current_genus_new_species_new_name_placeholder(tmp_path: Path):
    # taxmyPHAGE writes "<Genus> new_name" in Species for a new species within a
    # known genus (observed on uce01_001: genus Taipeivirus, species
    # "Taipeivirus new_name"). It must read as novel_species with no species,
    # not as an assigned species ("ok").
    from phageflow.modules import taxonomy
    (tmp_path / "Summary_taxonomy.tsv").write_text(
        _TAX_HDR
        + "0\tc1\tDuplodnaviria\tHeunggongvirae\tUroviricota\tCaudoviricetes\t"
          "Pantevenvirales\tAckermannviridae\tNot Defined Yet\tTaipeivirus\t"
          "Taipeivirus new_name\tr__Duplodnaviria;g__Taipeivirus;s__Taipeivirus new_name\t"
          "consistent at the genus level\n"
    )
    r = taxonomy._parse_summary(tmp_path)
    assert r["status"] == "novel_species"
    assert r["ranks"]["genus"] == "Taipeivirus"
    assert r["ranks"]["species"] == ""
    assert r["ranks"]["family"] == "Ackermannviridae"


def test_taxonomy_multi_contig_uses_longest_record(tmp_path: Path):
    from phageflow.modules import taxonomy
    genome = tmp_path / "cand.fasta"
    genome.write_text(">frag_1 small\nACGT\n>big:contig 2\n" + "A" * 500 + "\n")
    (tmp_path / "Summary_taxonomy.tsv").write_text(
        _TAX_HDR
        + "0\tfrag_1\tU\tU\tU\tU\tU\tU\tU\tNew_genus\tNew_species\t\tNo hits\n"
        + "1\tbig_contig\tD\tH\tU\tC\tO\tF\tS\tTequatrovirus\tNew_species\t\tgenus\n"
    )
    r = taxonomy._parse_summary(tmp_path, genome)
    assert r["ranks"]["genus"] == "Tequatrovirus" and r["status"] == "novel_species"


def test_taxonomy_failure_is_error_not_unclassified(tmp_path: Path, monkeypatch):
    from phageflow.modules import taxonomy
    from phageflow.utils.config import Config
    import subprocess
    monkeypatch.setattr(taxonomy, "check_tool", lambda name: True)
    seen = {}
    def boom(cmd, **kw):
        seen["cmd"] = cmd
        raise subprocess.CalledProcessError(1, cmd)
    monkeypatch.setattr(taxonomy, "run_silent", boom)
    warns: list = []
    out = tmp_path / "out"; out.mkdir()
    res = taxonomy._run_taxmyphage(tmp_path / "g.fasta", "cand", out, Config(),
                                   tmp_path / "log", True, warns)
    assert res["status"] == "error" and warns
    assert "-f" in seen["cmd"]   # otherwise taxmyPHAGE skips existing results on --force


def test_taxonomy_no_output(tmp_path: Path):
    from phageflow.modules import taxonomy
    assert taxonomy._parse_summary(tmp_path)["status"] == "no_output"


def test_taxonomy_skipped_when_tool_missing(tmp_path: Path, monkeypatch):
    from phageflow.modules import taxonomy
    from phageflow.utils.config import Config
    monkeypatch.setattr(taxonomy, "check_tool", lambda name: False)
    warns: list = []
    res = taxonomy._run_taxmyphage(
        tmp_path / "g.fasta", "cand", tmp_path / "out",
        Config(), tmp_path / "log", False, warns,
    )
    assert res["status"] == "missing_tool" and warns


def test_coverage_parse_with_prebuilt_lengths(tmp_path: Path):
    prefix = "s_contigs.fasta/s_R1.fastq.gz"
    tsv = tmp_path / "cov.tsv"
    tsv.write_text(
        f"Contig\t{prefix} Mean\t{prefix} Trimmed Mean\t{prefix} Covered Bases\t{prefix} Variance\n"
        "c1\t50.0\t48.0\t4000\t100.0\n"
    )
    # Prebuilt lengths avoid re-scanning the FASTA (the run() optimization path).
    (m,) = coverage._parse_coverage(tsv, lengths={"c1": 5000})
    assert m["length"] == 5000
    assert abs(m["breadth"] - 0.8) < 1e-9


# ── therapeutic suitability scorecard ──────────────────────────────────────

def test_therapeutic_parse_header(tmp_path: Path):
    from phageflow.modules import therapeutic
    g = tmp_path / "cand.fasta"
    g.write_text(">cand  [original=c1]  [genetic_code=11]  [length=50000]  "
                 "[completeness=97.3%]  [topology=DTR]  [checkv=Complete]\nACGT\n")
    h = therapeutic._parse_header(g)
    assert abs(h["completeness"] - 97.3) < 1e-9
    assert h["topology"] == "DTR"
    assert h["checkv"] == "Complete"
    # Bin-rescue candidate with a plain header → no tags, no crash
    g2 = tmp_path / "bin.fasta"
    g2.write_text(">contig_1 some original header\nACGT\n")
    assert therapeutic._parse_header(g2) == {}


def test_therapeutic_lookup(tmp_path: Path):
    from phageflow.modules import therapeutic
    agg = tmp_path / "res.tsv"
    agg.write_text("sample_id\tcandidate_id\tn_amr\n"
                   "S1\tcand_a\t0\nS1\tcand_b\t3\n")
    assert therapeutic._lookup(agg, "S1", "cand_b")["n_amr"] == "3"
    assert therapeutic._lookup(agg, "S1", "missing") == {}
    assert therapeutic._lookup(tmp_path / "absent.tsv", "S1", "cand_a") == {}


def _score(**kw):
    from phageflow.modules import therapeutic
    from phageflow.utils.config import Config
    life = kw.get("life", {"final_call": "lytic", "temperate_flag": "NO"})
    res  = kw.get("res", {"n_amr": "0", "n_virulence": "0", "n_toxin_antitoxin": "0",
                          "n_acr": "0", "n_defense": "0"})
    tax  = kw.get("tax", {"status": "classified", "genus": "Tequatrovirus"})
    qual = kw.get("qual", {"completeness": 99.0})
    cdef = kw.get("cdef", {})
    rbp  = kw.get("rbp", {})
    cfg  = kw.get("cfg", Config())
    return therapeutic._score(cfg, "S1", "cand", life, res, tax, qual, cdef, rbp)


def test_therapeutic_verdict_pass():
    assert _score()["verdict"] == "PASS"


def test_therapeutic_verdict_fail_on_temperate():
    r = _score(life={"final_call": "temperate", "temperate_flag": "YES"})
    assert r["verdict"] == "FAIL"
    assert "temperate" in r["reasons"]


def test_therapeutic_verdict_fail_on_amr():
    r = _score(res={"n_amr": "2", "n_virulence": "0", "n_toxin_antitoxin": "0",
                    "n_acr": "0", "n_defense": "0"})
    assert r["verdict"] == "FAIL" and "AMR" in r["reasons"]


def test_therapeutic_verdict_review_on_incomplete_genome():
    r = _score(qual={"completeness": 70.0})
    assert r["verdict"] == "REVIEW" and "completeness" in r["reasons"]


def test_therapeutic_missing_upstream_is_review_not_crash():
    # No lifestyle/resistance/taxonomy rows and no completeness → cautions only.
    r = _score(life={}, res={}, tax={}, qual={})
    assert r["verdict"] == "REVIEW"
    assert r["lifestyle_gate"] == "unknown"


def test_therapeutic_temperate_not_disqualifying_when_configured():
    from phageflow.utils.config import Config
    cfg = Config()
    cfg.therapeutic.temperate_fails = False
    r = _score(cfg=cfg, life={"final_call": "temperate", "temperate_flag": "YES"})
    # Temperate no longer a hard fail → downgraded to REVIEW
    assert r["verdict"] == "REVIEW"


def test_therapeutic_counterdefense_note_is_informative_not_gating():
    # A clean PASS candidate with anti-defense hits stays PASS, but the arsenal
    # is surfaced in the reasons as a positive note.
    r = _score(cdef={"n_anti_defense": "3", "systems_targeted": "CRISPR-Cas; RM"})
    assert r["verdict"] == "PASS"
    assert r["n_counterdefense"] == "3"
    assert "anti-defense" in r["reasons"] and "host range" in r["reasons"]


# ── counter-defense (dbAPIS) ───────────────────────────────────────────────

def test_counterdefense_parse_tblout_best_hit_per_protein(tmp_path: Path):
    from phageflow.modules import counterdefense
    tbl = tmp_path / "hits.tbl"
    tbl.write_text(
        "# target name  acc  query name  acc ...\n"
        "P1  -  AcrIIA4  APIS1  1e-30  120.0  0.1\n"
        "P1  -  AcrIIA2  APIS2  1e-10   60.0  0.1\n"
        "P2  -  ArdA     APIS3  1e-20   90.0  0.1\n"
    )
    hits = counterdefense._parse_tblout(tbl, {"AcrIIA4": "CRISPR-Cas"})
    assert len(hits) == 2
    by = {h["protein"]: h for h in hits}
    assert by["P1"]["family"] == "AcrIIA4"               # lowest E-value wins
    assert by["P1"]["immune_system"] == "CRISPR-Cas"
    assert by["P2"]["immune_system"] == ""               # unmapped family → blank
    assert hits[0]["evalue"] <= hits[1]["evalue"]        # sorted


def test_counterdefense_summarise_counts_unique():
    from phageflow.modules import counterdefense
    hits = [
        {"protein": "P1", "family": "AcrIIA4", "immune_system": "CRISPR-Cas", "evalue": 1e-30, "score": 1},
        {"protein": "P2", "family": "ArdA", "immune_system": "RM", "evalue": 1e-20, "score": 1},
    ]
    row = counterdefense._summarise("S1", "cand", hits)
    assert row["n_anti_defense"] == "2" and row["n_families"] == "2"
    assert "CRISPR-Cas" in row["systems_targeted"] and "RM" in row["systems_targeted"]


def test_counterdefense_resolve_hmm(tmp_path: Path):
    from phageflow.utils.tools import resolve_hmm
    prefer = ("dbAPIS.hmm", "dbapis.hmm", "all.hmm")
    assert resolve_hmm(None, prefer=prefer) is None
    d = tmp_path / "db"
    d.mkdir()
    (d / "dbAPIS.hmm").write_text("HMMER3/f\n")
    assert resolve_hmm(d, prefer=prefer) == d / "dbAPIS.hmm"
    assert resolve_hmm(d / "dbAPIS.hmm", prefer=prefer) == d / "dbAPIS.hmm"
    assert resolve_hmm(tmp_path / "missing", prefer=prefer) is None


def test_counterdefense_load_family_map(tmp_path: Path):
    from phageflow.modules import counterdefense
    d = tmp_path / "db"
    d.mkdir()
    hmm = d / "dbAPIS.hmm"
    hmm.write_text("x")
    (d / "family_info.tsv").write_text(
        "family\timmune_system\nAcrIIA4\tCRISPR-Cas\nArdA\tRestriction-modification\n")
    m = counterdefense._load_family_map(hmm)
    assert m["AcrIIA4"] == "CRISPR-Cas"
    assert m["ArdA"] == "Restriction-modification"


def test_counterdefense_skips_without_tool(tmp_path: Path, monkeypatch):
    from phageflow.modules import counterdefense
    from phageflow.utils.config import Config
    monkeypatch.setattr(counterdefense, "check_tool", lambda name: False)
    cfg = Config()
    cfg._output_dir = tmp_path / "o"
    cfg._reports_dir = tmp_path / "o" / "reports"
    g = tmp_path / "cand.fasta"
    g.write_text(">cand\nACGT\n")
    out = counterdefense.run(cfg, sample_id="S1", genome=g, force=True)
    import csv as _csv
    r = list(_csv.DictReader(open(out), delimiter="\t"))[0]
    assert r["status"] == "no_hmmsearch" and r["n_anti_defense"] == "0"


# ── RBP + depolymerase ──────────────────────────────────────────────────────

def test_rbp_classify_rbp_and_depolymerase():
    from phageflow.modules import rbp
    cds = [
        {"locus": "C1", "product": "tail fiber protein", "source": "phold", "confidence": "high"},
        {"locus": "C2", "product": "tailspike protein; pectin lyase domain", "source": "phold", "confidence": "high"},
        {"locus": "C3", "product": "capsule depolymerase", "source": "phold", "confidence": "medium"},
        {"locus": "C4", "product": "DNA polymerase", "source": "phold", "confidence": "high"},
        {"locus": "C5", "product": "hydrolase", "source": "phold", "confidence": "low"},
        {"locus": "C6", "product": "baseplate wedge subunit", "source": "phold", "confidence": "high"},
    ]
    hits = rbp._classify(cds)
    by = {h["locus"]: h["classes"] for h in hits}
    assert by == {"C1": "RBP", "C2": "RBP+depolymerase", "C3": "depolymerase", "C6": "RBP"}
    assert "C4" not in by and "C5" not in by   # polymerase + bare hydrolase excluded


def test_rbp_depolymerase_requires_tail_context_for_weak_terms():
    from phageflow.modules import rbp
    assert rbp._is_depolymerase("pectate lyase")[0] is True          # strong
    assert rbp._is_depolymerase("sialidase")[0] is True              # strong
    assert rbp._is_depolymerase("tailspike with hydrolase domain")[0] is True
    assert rbp._is_depolymerase("alpha/beta hydrolase")[0] is False  # weak, no context


def test_rbp_summarise_counts():
    from phageflow.modules import rbp
    hits = [
        {"locus": "C1", "classes": "RBP"},
        {"locus": "C2", "classes": "RBP+depolymerase"},
        {"locus": "C3", "classes": "depolymerase"},
    ]
    row = rbp._summarise("S1", "cand", hits)
    assert row["n_rbp"] == "2" and row["n_depolymerase"] == "2"
    assert row["has_depolymerase"] == "YES"


def test_rbp_load_cds_prefers_phold(tmp_path: Path):
    from phageflow.modules import rbp
    ann = tmp_path / "ann"
    (ann / "phold").mkdir(parents=True)
    (ann / "pharokka").mkdir(parents=True)
    (ann / "phold" / "cand_per_cds_predictions.tsv").write_text(
        "cds_id\tproduct\tannotation_confidence\nC1\ttail fiber protein\thigh\n")
    (ann / "pharokka" / "cand_cds_final_merged_output.tsv").write_text(
        "gene\tannot\nCX\ttail spike\n")
    loaded = rbp._load_cds(ann, "cand")
    assert [c["locus"] for c in loaded] == ["C1"] and loaded[0]["source"] == "phold"


def test_rbp_skips_without_annotation(tmp_path: Path):
    from phageflow.modules import rbp
    from phageflow.utils.config import Config
    cfg = Config()
    cfg._output_dir = tmp_path / "o"
    cfg._reports_dir = tmp_path / "o" / "reports"
    g = tmp_path / "cand.fasta"
    g.write_text(">cand\nACGT\n")
    out = rbp.run(cfg, sample_id="S1", genome=g, force=True)
    import csv as _csv
    r = list(_csv.DictReader(open(out), delimiter="\t"))[0]
    assert r["status"] == "no_annotation" and r["n_rbp"] == "0"


def test_therapeutic_depolymerase_note_is_positive():
    r = _score(rbp={"n_rbp": "4", "n_depolymerase": "2"})
    assert r["verdict"] == "PASS"
    assert r["n_depolymerase"] == "2" and r["n_rbp"] == "4"
    assert "depolymerase" in r["reasons"] and "anti-capsule" in r["reasons"]


# ── comparative genomics ────────────────────────────────────────────────────

def test_compare_merged_len():
    from phageflow.modules import compare
    assert compare._merged_len([(1, 10), (5, 20), (100, 110)]) == 20 + 11
    assert compare._merged_len([]) == 0
    assert compare._merged_len([(1, 10), (11, 20)]) == 20   # adjacent intervals merge


def test_compare_single_linkage_clusters():
    from phageflow.modules import compare
    cands = ["A", "B", "C", "D"]
    sim = {
        frozenset({"A", "B"}): 98.0, frozenset({"A", "C"}): 30.0,
        frozenset({"B", "C"}): 29.0, frozenset({"C", "D"}): 10.0,
        frozenset({"A", "D"}): 5.0,  frozenset({"B", "D"}): 6.0,
    }
    sp = compare._single_linkage(cands, sim, 95.0)
    assert sp["A"] == sp["B"] and sp["A"] != sp["C"]
    assert len(set(sp.values())) == 3           # {A,B}, {C}, {D}


def test_compare_representative_is_most_complete():
    from phageflow.modules import compare
    cands = ["A", "B", "C"]
    sim = {frozenset({"A", "B"}): 99.0, frozenset({"A", "C"}): 1.0, frozenset({"B", "C"}): 1.0}
    sp = compare._single_linkage(cands, sim, 95.0)
    gn = compare._single_linkage(cands, sim, 70.0)
    meta = {"A": {"completeness": 80.0, "length": 40000},
            "B": {"completeness": 99.0, "length": 41000},
            "C": {"completeness": 100.0, "length": 30000}}
    rows = {r["candidate_id"]: r for r in compare._cluster_rows("S1", cands, sp, gn, meta)}
    assert rows["B"]["representative"] == "YES"   # B beats A on completeness
    assert rows["A"]["representative"] == "NO"
    assert rows["A"]["n_redundant_with"] == "1"
    assert rows["C"]["representative"] == "YES" and rows["C"]["n_redundant_with"] == "0"


def test_compare_similarity_from_hsps():
    from phageflow.modules import compare
    seqid2cand = {"c0__0": "A", "c1__0": "B"}
    cand_len = {"A": 100, "B": 100}
    # A vs B: 80 bp aligned at 100% identity, both directions reported.
    rows = [
        ("c0__0", "c1__0", "100.0", "80", "1", "80"),
        ("c1__0", "c0__0", "100.0", "80", "1", "80"),
    ]
    sim = compare._similarity_from_hsps(rows, seqid2cand, cand_len)
    # aln_frac = (80 + 80) / (100 + 100) = 0.8 ; ani = 100 → 80.0
    assert sim[frozenset({"A", "B"})] == 80.0
    # overlapping HSPs on the query must not double-count coverage
    rows2 = [
        ("c0__0", "c1__0", "100.0", "50", "1", "50"),
        ("c0__0", "c1__0", "100.0", "50", "25", "74"),   # overlaps 25–50
        ("c1__0", "c0__0", "100.0", "74", "1", "74"),
    ]
    sim2 = compare._similarity_from_hsps(rows2, seqid2cand, cand_len)
    # covered A = merge(1-50, 25-74) = 74 ; covered B = 74 ; (74+74)/200 = 0.74 → 74.0
    assert sim2[frozenset({"A", "B"})] == 74.0


def test_compare_collect_lengths_and_seqids(tmp_path: Path):
    from phageflow.modules import compare
    g1 = tmp_path / "cand_001.fasta"
    g1.write_text(">cand_001 [completeness=95.0%] [length=20]\nACGTACGTAC\nGTACGTACGT\n")
    g2 = tmp_path / "cand_002.fasta"
    g2.write_text(">c1\nAAAA\n>c2\nTTTTTT\n")
    s2c, clen, cmeta, combined = compare._collect([g1, g2])
    assert clen == {"cand_001": 20, "cand_002": 10}
    assert cmeta["cand_001"]["completeness"] == 95.0
    assert set(s2c.values()) == {"cand_001", "cand_002"}
    assert combined.count(">") == 3


def test_compare_skips_with_one_candidate(tmp_path: Path):
    from phageflow.modules import compare
    from phageflow.utils.config import Config
    cfg = Config()
    cfg._output_dir = tmp_path / "o"
    cfg._reports_dir = tmp_path / "o" / "reports"
    g = tmp_path / "only.fasta"
    g.write_text(">only\nACGT\n")
    out = compare.run(cfg, sample_id="S1", genomes=[g], force=True)
    import csv as _csv
    rows = list(_csv.DictReader(open(out), delimiter="\t"))
    assert len(rows) == 1 and rows[0]["representative"] == "YES"


def test_count_noncds_gbk_single_pass(tmp_path: Path):
    # Indented feature lines are counted by first token; CDS and the sequence
    # body are ignored, and 'tmRNA' must not be miscounted as 'tRNA'.
    from phageflow.modules import annotate
    gbk = tmp_path / "x.gbk"
    gbk.write_text(
        "LOCUS       x   50 bp\n"
        "FEATURES             Location/Qualifiers\n"
        "     source          1..50\n"
        "     CDS             1..30\n"
        "     tRNA            31..40\n"
        "     tRNA            41..45\n"
        "     tmRNA           46..50\n"
        "     repeat_region   1..10\n"
        "ORIGIN\n"
        "        1 tRNA repeat_region acgt\n"   # sequence body: not indented-feature
        "//\n"
    )
    counts = annotate._count_noncds_gbk(gbk)
    assert counts == {"tRNA": 2, "tmRNA": 1, "repeat_region": 1, "misc_feature": 0}
    assert annotate._count_noncds_gbk(tmp_path / "missing.gbk") == {}


def test_run_phold_falls_back_to_pharokka_gbk_on_failure(tmp_path: Path, monkeypatch):
    # When phold fails (e.g. GPU unavailable), annotation must degrade to the
    # Pharokka GBK instead of crashing. Regression for an UnboundLocalError in
    # the exception handler and for a missing generic-failure fallback.
    import subprocess
    from phageflow.modules import annotate
    from phageflow.utils.config import Config

    cfg = Config()
    cfg.annotate.phold_gpu = False  # single CPU run, no GPU-retry branch

    input_gbk = tmp_path / "pharokka" / "cand.gbk"
    input_gbk.parent.mkdir(parents=True)
    input_gbk.write_text("LOCUS       cand   10 bp\n//\n")
    phold_dir = tmp_path / "phold"
    gbk_out   = tmp_path / "phold" / "cand.gbk"
    rpt_dir   = tmp_path / "rpt"; rpt_dir.mkdir()

    def _boom(*a, **k):
        raise subprocess.CalledProcessError(1, ["phold"])
    monkeypatch.setattr(annotate, "run_silent", _boom)

    # Must not raise, and must copy the Pharokka GBK to the Phold output path.
    annotate._run_phold(cfg, "cand", input_gbk, phold_dir, gbk_out, rpt_dir, force=False)
    assert gbk_out.exists()
    assert gbk_out.read_text() == input_gbk.read_text()


def test_pharokka_locustag_equals_contig_id(tmp_path: Path, monkeypatch):
    # Regression: --locustag MUST equal the contig id (candidate_id), not an
    # uppercased/stripped/8-char-truncated form. A divergent locustag (e.g.
    # "uce01_001" → "UCE0100") makes Phold's internal 3Di/foldseek path mangle
    # the contig name ("uce01_001" → "e01_001") and crash topfunction. Keeping
    # locustag == candidate_id yields the canonical "{contig}:{contig}_CDS_n"
    # convention Phold expects.
    from phageflow.modules import annotate
    from phageflow.utils.config import Config

    cfg = Config()
    genome = tmp_path / "uce01_001.fasta"
    genome.write_text(">uce01_001\nATGAAACCCGGGTTT\n")
    pharokka_dir = tmp_path / "pharokka"
    gbk_out      = pharokka_dir / "uce01_001.gbk"
    rpt_dir      = tmp_path / "rpt"; rpt_dir.mkdir()

    captured: dict = {}
    monkeypatch.setattr(annotate, "run_silent",
                        lambda cmd, **kw: captured.setdefault("cmd", cmd))

    annotate._run_pharokka(cfg, "uce01_001", genome, pharokka_dir, gbk_out,
                           n_ctg=1, rpt_dir=rpt_dir, force=False)

    cmd = captured["cmd"]
    assert "--locustag" in cmd
    locustag = cmd[cmd.index("--locustag") + 1]
    assert locustag == "uce01_001", (
        f"locustag {locustag!r} diverges from contig id — Phold will truncate "
        f"the contig name"
    )


def test_contig_alias_map_is_foldseek_safe():
    from phageflow.modules import annotate
    import re
    m = annotate._contig_alias_map(["uce01_001", "uisek02_003", "uce01_001"])
    # aliases are unique per distinct real id and purely pfctg + lowercase
    # letters (no digits, no separators) so Foldseek cannot read them as an
    # accession-like id and truncate the query.
    for real, alias in m.items():
        assert re.fullmatch(r"pfctg[a-z]+", alias), f"unsafe alias {alias!r}"
    assert len(set(m.values())) == len(m)


def test_run_phold_aliases_contig_and_restores_real_id(tmp_path: Path, monkeypatch):
    # Regression for the Foldseek contig-name truncation (uce01_001 -> e01_001).
    # _run_phold must (1) feed Phold a GBK whose contig id is a Foldseek-safe
    # alias, and (2) restore the real contig id in every Phold output file, so
    # downstream modules never see the alias.
    from phageflow.modules import annotate
    from phageflow.utils.config import Config
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.SeqFeature import SeqFeature, FeatureLocation
    from Bio import SeqIO

    cfg = Config()
    cfg.annotate.phold_gpu = False  # no GPU path in the test

    cdir = tmp_path / "uce01_001"; cdir.mkdir()
    phold_dir = cdir / "phold"; phold_dir.mkdir()
    rpt_dir   = tmp_path / "rpt"; rpt_dir.mkdir()
    input_gbk = cdir / "pharokka.gbk"
    gbk_out   = phold_dir / "uce01_001.gbk"

    rec = SeqRecord(Seq("ATG" * 40), id="uce01_001", name="uce01_001",
                    annotations={"molecule_type": "DNA", "topology": "linear"})
    rec.features = [SeqFeature(FeatureLocation(0, 90), type="CDS",
                    qualifiers={"locus_tag": ["uce01_001_CDS_0001"]})]
    SeqIO.write([rec], str(input_gbk), "genbank")

    def _fake_phold(cmd, **kw):
        # Simulate Phold: discover the aliased input it was given and write
        # outputs that carry the ALIAS as the contig id (as real Phold would).
        inp  = Path(cmd[cmd.index("-i") + 1])
        outd = Path(cmd[cmd.index("-o") + 1])
        pref = cmd[cmd.index("-p") + 1]
        alias = list(SeqIO.parse(str(inp), "genbank"))[0].id
        assert alias.startswith("pfctg") and alias.isalpha(), (
            f"Phold was handed an unsafe contig id {alias!r}"
        )
        outd.mkdir(parents=True, exist_ok=True)
        (outd / f"{pref}.gbk").write_text(f"LOCUS       {alias}   120 bp\n//\n")
        (outd / f"{pref}_per_cds_predictions.tsv").write_text(
            "contig_id\tcds_id\tproduct\n"
            f"{alias}\tuce01_001_CDS_0001\ttail protein\n"
        )

    monkeypatch.setattr(annotate, "run_silent", _fake_phold)

    annotate._run_phold(cfg, "uce01_001", input_gbk, phold_dir, gbk_out,
                        rpt_dir, force=False)

    # The real contig id must be restored in every Phold output.
    gbk_txt = (phold_dir / "uce01_001.gbk").read_text()
    tsv_txt = (phold_dir / "uce01_001_per_cds_predictions.tsv").read_text()
    assert "uce01_001" in gbk_txt and "pfctg" not in gbk_txt
    assert "uce01_001" in tsv_txt and "pfctg" not in tsv_txt


# ── Module 07 protein FASTA resolution (tools.find_annotation_proteins) ────────

def test_find_annotation_proteins_prefers_gene_caller_name(tmp_path: Path):
    from phageflow.utils.tools import find_annotation_proteins
    ann = tmp_path / "uce01_001"
    pk = ann / "pharokka"
    pk.mkdir(parents=True)
    # Real Pharokka genome mode writes <gene_caller>.faa, not <prefix>.faa.
    (pk / "phanotate.faa").write_text(">uce01_001_CDS_0001\nMAAA\n")
    got = find_annotation_proteins(ann, "uce01_001")
    assert got == pk / "phanotate.faa"


def test_find_annotation_proteins_meta_mode(tmp_path: Path):
    from phageflow.utils.tools import find_annotation_proteins
    ann = tmp_path / "uce01_001"
    pk = ann / "pharokka"
    pk.mkdir(parents=True)
    (pk / "prodigal-gv.faa").write_text(">uce01_001_CDS_0001\nMAAA\n")
    assert find_annotation_proteins(ann, "uce01_001") == pk / "prodigal-gv.faa"


def test_find_annotation_proteins_phold_fallback(tmp_path: Path):
    from phageflow.utils.tools import find_annotation_proteins
    ann = tmp_path / "uce01_001"
    (ann / "phold").mkdir(parents=True)
    (ann / "phold" / "uce01_001_aa.fasta").write_text(">x\nMAAA\n")
    assert find_annotation_proteins(ann, "uce01_001") == ann / "phold" / "uce01_001_aa.fasta"


def test_find_annotation_proteins_none_when_empty(tmp_path: Path):
    from phageflow.utils.tools import find_annotation_proteins
    ann = tmp_path / "uce01_001"
    pk = ann / "pharokka"
    pk.mkdir(parents=True)
    (pk / "phanotate.faa").write_text("")  # empty → not usable
    assert find_annotation_proteins(ann, "uce01_001") is None


# ── Re-run gating (tsv.summary_is_final) ───────────────────────────────────────

def test_summary_is_final_true_for_real_result(tmp_path: Path):
    from phageflow.utils.tsv import summary_is_final, write_row_tsv
    p = tmp_path / "s.tsv"
    write_row_tsv(p, ["sample_id", "candidate_id", "status"],
                  {"sample_id": "s", "candidate_id": "c", "status": "ok"})
    assert summary_is_final(p) is True


def test_summary_is_final_false_for_retryable_status(tmp_path: Path):
    from phageflow.utils.tsv import summary_is_final, write_row_tsv
    for st in ("missing_tool", "no_db", "error", "no_proteins", "skipped",
               "missing_accelerate", "no_predictor"):
        p = tmp_path / f"s_{st}.tsv"
        write_row_tsv(p, ["sample_id", "candidate_id", "status"],
                      {"sample_id": "s", "candidate_id": "c", "status": st})
        assert summary_is_final(p) is False, st


def test_summary_is_final_false_when_missing(tmp_path: Path):
    from phageflow.utils.tsv import summary_is_final
    assert summary_is_final(tmp_path / "nope.tsv") is False


def test_summary_is_final_true_when_no_status_column(tmp_path: Path):
    from phageflow.utils.tsv import summary_is_final, write_row_tsv
    p = tmp_path / "s.tsv"
    write_row_tsv(p, ["sample_id", "candidate_id"],
                  {"sample_id": "s", "candidate_id": "c"})
    assert summary_is_final(p) is True


# ── Therapeutic: a failed/missing taxonomy must not read as a placement ────────

def test_therapeutic_taxonomy_failure_is_unknown_not_pass():
    from phageflow.modules import therapeutic

    class _TC:
        enabled = True
        min_completeness = 90.0
        temperate_fails = True
        amr_fails = True
        virulence_fails = True

    class _Cfg:
        therapeutic = _TC()

    # taxmyPHAGE crashed: status=error, genus column blank. Must be "unknown",
    # never "pass", and must not claim the phage is placed.
    tax = {"status": "error", "genus": "", "species": "", "family": ""}
    row = therapeutic._score(_Cfg(), "uce01", "uce01_001",
                             life={"final_call": "lytic"}, res={}, tax=tax,
                             qual={"completeness": 95.0})
    assert row["taxonomy_gate"] == "unknown"
    assert row["genus"] == ""


def test_therapeutic_taxonomy_placeholder_genus_not_a_placement():
    from phageflow.modules import therapeutic

    class _TC:
        enabled = True
        min_completeness = 90.0
        temperate_fails = True
        amr_fails = True
        virulence_fails = True

    class _Cfg:
        therapeutic = _TC()

    # Older aggregate still carrying New_genus as the genus value.
    tax = {"status": "novel_genus", "genus": "New_genus", "species": "", "family": ""}
    row = therapeutic._score(_Cfg(), "uce01", "uce01_001",
                             life={"final_call": "lytic"}, res={}, tax=tax,
                             qual={"completeness": 95.0})
    assert row["genus"] == ""
    assert row["taxonomy_gate"] == "review"
