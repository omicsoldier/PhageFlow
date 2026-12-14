"""Tests for fragment reconciliation in Module 13 (compare).

A single phage genome that short reads cannot assemble across repeats shatters
into several non-overlapping candidates. Reconciliation groups candidates that
(a) are mutually dissimilar, (b) map to a CheckV reference of the same length,
and (c) share a compatible read depth — reporting them as ONE genome rather
than N distinct phages.
"""
from phageflow.modules import compare
from phageflow.utils.config import Config


# Coverage/length profile of the real uce04 run (3 fragments of one genome at
# ~250x + a lower-abundance pair at ~22x, all mapping to the same ~158 kb ref).
_UCE04 = {
    "uce04_001": {"completeness": 38.99, "contig_length": 61621, "depth": 250.8, "expected_len": 158024.0},
    "uce04_002": {"completeness": 31.21, "contig_length": 49344, "depth": 246.3, "expected_len": 158110.0},
    "uce04_003": {"completeness": 25.62, "contig_length": 40476, "depth": 251.0, "expected_len": 157996.0},
    "uce04_004": {"completeness": 13.51, "contig_length": 21357, "depth": 20.4, "expected_len": 158057.0},
    "uce04_005": {"completeness": 13.43, "contig_length": 21225, "depth": 24.7, "expected_len": 158021.0},
}


def test_fragments_compatible_predicate():
    a = _UCE04["uce04_001"]; b = _UCE04["uce04_002"]; c = _UCE04["uce04_004"]
    # same length + same coverage tier → compatible
    assert compare._fragments_compatible(a, b, 0.15, 4.0) is True
    # same length but 12x coverage gap → different populations → incompatible
    assert compare._fragments_compatible(a, c, 0.15, 4.0) is False
    # divergent expected length → incompatible
    far = {"expected_len": 40000.0, "depth": 250.0}
    assert compare._fragments_compatible(a, far, 0.15, 4.0) is False
    # coverage known for only one → cannot confirm
    one = {"expected_len": 158000.0, "depth": 0.0}
    assert compare._fragments_compatible(a, one, 0.15, 4.0) is False


def test_group_fragments_splits_by_coverage_tier():
    groups = compare._group_fragments(_UCE04, {}, 95.0, 0.15, 4.0)
    multi = [g for g in groups if len(g["members"]) >= 2]
    assert len(multi) == 2

    # Ordered by combined completeness: dominant genome first.
    g1, g2 = multi
    assert set(g1["members"]) == {"uce04_001", "uce04_002", "uce04_003"}
    assert round(g1["combined_completeness"], 1) == 95.8
    assert 240 <= g1["mean_depth"] <= 255
    assert abs(g1["expected_len"] - 158_000) < 1000

    assert set(g2["members"]) == {"uce04_004", "uce04_005"}
    assert round(g2["combined_completeness"], 1) == 26.9
    assert 20 <= g2["mean_depth"] <= 25


def test_group_fragments_no_coverage_groups_by_length_only():
    """When depth is unavailable, same-reference fragments still group."""
    frags = {k: {**v, "depth": 0.0} for k, v in _UCE04.items()}
    groups = compare._group_fragments(frags, {}, 95.0, 0.15, 4.0)
    multi = [g for g in groups if len(g["members"]) >= 2]
    # No coverage to separate the two populations → one length-based group.
    assert len(multi) == 1
    assert len(multi[0]["members"]) == 5


def test_high_similarity_pairs_not_grouped():
    """Two near-identical (redundant, overlapping) candidates are not fragments."""
    frags = {k: _UCE04[k] for k in ("uce04_001", "uce04_002")}
    sim = {frozenset({"uce04_001", "uce04_002"}): 99.0}  # near-identical
    groups = compare._group_fragments(frags, sim, 95.0, 0.15, 4.0)
    multi = [g for g in groups if len(g["members"]) >= 2]
    assert multi == [], "redundant pair must not be reported as one fragmented genome"


# ── File-loading + end-to-end reconciliation ────────────────────────────────────

def _write_uce04_reports(cfg: Config, sample: str) -> None:
    # Exactly where Module 06 (quality.py) writes these:
    #   rpt_dir = cfg.reports(STEP) / sample_id   → reports/06_quality/<sample>/
    #   out_dir = cfg.results(STEP) / sample_id   → results/06_quality/<sample>/
    rm_dir = cfg.reports("06_quality") / sample
    rm_dir.mkdir(parents=True, exist_ok=True)
    ckv_dir = cfg.results("06_quality") / sample / "checkv"
    ckv_dir.mkdir(parents=True, exist_ok=True)

    rm = ["\t".join(["seq_name", "candidate_id", "completeness",
                     "contig_length", "mean_depth"])]
    ckv = ["\t".join(["contig_id", "contig_length", "aai_expected_length"])]
    for cid, r in _UCE04.items():
        seq = f"CONTIG_{cid}"
        rm.append("\t".join([seq, cid, str(r["completeness"]),
                             str(r["contig_length"]), str(r["depth"])]))
        ckv.append("\t".join([seq, str(r["contig_length"]), str(r["expected_len"])]))
    (rm_dir / "rename_map.tsv").write_text("\n".join(rm) + "\n")
    (ckv_dir / "completeness.tsv").write_text("\n".join(ckv) + "\n")


def test_load_fragment_data(tmp_path):
    cfg = Config(workdir=tmp_path)
    _write_uce04_reports(cfg, "uce04")
    recs = compare._load_fragment_data(cfg, "uce04", set(_UCE04))
    assert set(recs) == set(_UCE04)
    assert abs(recs["uce04_001"]["expected_len"] - 158024.0) < 1
    assert recs["uce04_001"]["depth"] == 250.8
    assert recs["uce04_004"]["contig_length"] == 21357


def test_reconcile_end_to_end(tmp_path):
    cfg = Config(workdir=tmp_path)
    _write_uce04_reports(cfg, "uce04")
    recs, groups = compare._reconcile_fragments(
        cfg, "uce04", list(_UCE04), sim={}, species_t=95.0)
    assert recs
    assert len(groups) == 2
    assert round(groups[0]["combined_completeness"], 1) == 95.8


def test_checkv_located_from_genomes_when_cfg_results_redirected(tmp_path):
    """A user config.yaml can point cfg.results elsewhere than the run output.
    CheckV must still be found via the candidate FASTA paths, which live inside
    the quality results tree (.../06_quality/<sample>/annotation_ready/phages/)."""
    run_root = tmp_path / "results_datasets" / "uce04"
    sample = "uce04"
    # Real run layout:
    qdir = run_root / "results" / "06_quality" / sample
    phages = qdir / "annotation_ready" / "phages"
    phages.mkdir(parents=True)
    (qdir / "checkv").mkdir()
    genomes = []
    for cid, r in _UCE04.items():
        g = phages / f"{cid}.fasta"
        g.write_text(f">{cid}\nACGT\n")
        genomes.append(g)
    ckv = ["\t".join(["contig_id", "contig_length", "aai_expected_length"])]
    rm  = ["\t".join(["seq_name", "candidate_id", "completeness",
                      "contig_length", "mean_depth"])]
    for cid, r in _UCE04.items():
        seq = f"CONTIG_{cid}"
        ckv.append("\t".join([seq, str(r["contig_length"]), str(r["expected_len"])]))
        rm.append("\t".join([seq, cid, str(r["completeness"]),
                             str(r["contig_length"]), str(r["depth"])]))
    (qdir / "checkv" / "completeness.tsv").write_text("\n".join(ckv) + "\n")
    # rename_map lives in the reports tree:
    rpt = run_root / "reports" / "06_quality" / sample
    rpt.mkdir(parents=True)
    (rpt / "rename_map.tsv").write_text("\n".join(rm) + "\n")

    # config.yaml redirects cfg.results to an unrelated empty directory:
    cfg = Config(workdir=tmp_path)
    cfg.set_output_dir(tmp_path / "somewhere_else")
    cfg.set_reports_dir(run_root / "reports")

    recs, groups = compare._reconcile_fragments(
        cfg, sample, [g.stem for g in genomes], sim={}, species_t=95.0,
        genomes=genomes)
    assert len(recs) == 5
    assert all(recs[c]["expected_len"] > 0 for c in recs), \
        "CheckV expected length must be recovered via the genome-derived path"
    assert len(groups) == 2


def test_reconcile_missing_data_is_silent(tmp_path):
    cfg = Config(workdir=tmp_path)  # no reports written
    recs, groups = compare._reconcile_fragments(
        cfg, "uce04", list(_UCE04), sim={}, species_t=95.0)
    assert recs == {}
    assert groups == []


def test_write_fragments_tsv(tmp_path):
    cfg = Config(workdir=tmp_path)
    _write_uce04_reports(cfg, "uce04")
    recs, groups = compare._reconcile_fragments(
        cfg, "uce04", list(_UCE04), sim={}, species_t=95.0)
    out = tmp_path / "compare_fragments.tsv"
    compare._write_fragments(out, "uce04", list(_UCE04), recs, groups)
    lines = out.read_text().strip().splitlines()
    assert lines[0].split("\t") == compare._FRAGMENT_HEADERS
    assert len(lines) == 1 + len(_UCE04)
    body = out.read_text()
    assert "G1" in body and "G2" in body
    # every compared candidate appears exactly once
    for cid in _UCE04:
        assert body.count(cid) == 1


def test_median_member_ani():
    members = ["a", "b", "c"]
    ani = {
        frozenset({"a", "b"}): 98.0,
        frozenset({"a", "c"}): 96.0,
        frozenset({"b", "c"}): 80.0,
    }
    # median of [80, 96, 98] = 96
    assert compare._median_member_ani(members, ani) == 96.0
    # no ANI dict → 0.0
    assert compare._median_member_ani(members, None) == 0.0
    # members with no reported pair → 0.0 (skipped, not scored)
    assert compare._median_member_ani(["x", "y"], ani) == 0.0


def test_classify_colinear_fragments_not_over_complete():
    """Combined completeness ≈100% → one fragmented genome, needs long reads."""
    g = {"members": ["uce04_001", "uce04_002", "uce04_003"],
         "combined_completeness": 95.8}
    compare._classify_group(g, None)
    assert g["over_complete"] is False
    assert g["redundancy"] == 0.96
    assert "co-linear" in g["interpretation"]


def test_classify_over_complete_no_ani():
    """Huge combined completeness with no ANI → over-complete, cannot sub-type."""
    g = {"members": [f"ds6_{i:03d}" for i in range(16)],
         "combined_completeness": 1078.0}
    compare._classify_group(g, None)
    assert g["over_complete"] is True
    assert g["redundancy"] == 10.78
    assert g["median_ani"] == 0.0
    assert "over-complete" in g["interpretation"]
    assert "Pyskani" in g["interpretation"]


def test_classify_over_complete_high_ani_is_redundant():
    """Over-complete + near-identical members → redundant copies of one strain."""
    members = ["a", "b", "c"]
    ani = {frozenset({"a", "b"}): 99.0,
           frozenset({"a", "c"}): 97.0,
           frozenset({"b", "c"}): 98.0}
    g = {"members": members, "combined_completeness": 280.0}
    compare._classify_group(g, ani)
    assert g["over_complete"] is True
    assert g["median_ani"] == 98.0
    assert "redundant copies" in g["interpretation"]


def test_classify_over_complete_mid_ani_is_mixed_strains():
    """Over-complete + moderate ANI → distinct strains over one reference."""
    members = ["a", "b"]
    ani = {frozenset({"a", "b"}): 86.0}
    g = {"members": members, "combined_completeness": 190.0}
    compare._classify_group(g, ani)
    assert g["over_complete"] is True
    assert g["median_ani"] == 86.0
    assert "mixed strains" in g["interpretation"]


def test_reconcile_classifies_groups(tmp_path):
    """End-to-end: reconciliation annotates each group with an interpretation."""
    cfg = Config(workdir=tmp_path)
    _write_uce04_reports(cfg, "uce04")
    recs, groups = compare._reconcile_fragments(
        cfg, "uce04", list(_UCE04), sim={}, species_t=95.0)
    assert groups
    for g in groups:
        assert "interpretation" in g and g["interpretation"]
        assert "redundancy" in g and "over_complete" in g


def test_write_fragments_tsv_has_interpretation(tmp_path):
    cfg = Config(workdir=tmp_path)
    _write_uce04_reports(cfg, "uce04")
    recs, groups = compare._reconcile_fragments(
        cfg, "uce04", list(_UCE04), sim={}, species_t=95.0)
    out = tmp_path / "compare_fragments.tsv"
    compare._write_fragments(out, "uce04", list(_UCE04), recs, groups)
    header = out.read_text().splitlines()[0].split("\t")
    assert "group_interpretation" in header
    assert "group_redundancy" in header
    assert "group_median_ani" in header
    assert "co-linear" in out.read_text()


def test_species_panel_collapses_singletons(tmp_path, capsys):
    """The console panel enumerates multi-candidate groups but collapses the
    many singleton (distinct) groups into one count — no line per candidate."""
    cands = [f"s_{i:03d}" for i in range(1, 16)]       # 15 candidates
    # cluster 1 holds three of them (a redundant group); the rest are singletons
    sp = {}
    for i, c in enumerate(cands):
        sp[c] = 1 if i < 3 else (i + 1)
    sim = {frozenset({a, b}): 99.0
           for i, a in enumerate(cands[:3]) for b in cands[i + 1:3]}
    n_species = len({*sp.values()})
    compare._print_panel("s", tmp_path, cands, n_species, n_redundant=2,
                         sp_clusters=sp, species_t=95.0, sim=sim)
    out = capsys.readouterr().out
    assert "singleton group(s)" in out            # singletons summarised
    assert "group 1:" in out                       # the multi-member group shown
    # the 12 singleton clusters are NOT enumerated one per line
    assert "group 5:" not in out
