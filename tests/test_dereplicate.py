"""Tests for Module 06 ANI-based dereplication logic (phageflow.modules.quality).

These cover the pure clustering decisions without any aligner binary:
  - `_ani_af_clusters`: MIUViG vOTU thresholds (95% ANI / 85% AF) on skani scores.
  - `_cluster_paf_rows`: combined-coverage clustering from minimap2 PAF rows,
    the fix for circular genomes split across alignment blocks.

Regression: a circular Inovirus assembled by two assemblers with a different
start/strand (uisek02_001 SPAdes vs uisek02_002 MEGAHIT, both 6538 bp, ANI
100%) was reported as two candidates because each alignment block was
individually below the coverage cutoff. Summing across blocks fixes it.
"""
from __future__ import annotations

from pathlib import Path

import phageflow.modules.quality as quality
from phageflow.modules.quality import (
    _ani_af_clusters,
    _cluster_paf_rows,
    _merge_clusterings,
    _write_combined_reference,
)


def _groups_as_sets(groups):
    return sorted((sorted(g) for g in groups), key=lambda g: (len(g), g))


# ── _ani_af_clusters (skani ANI + aligned fraction) ─────────────────────────────

def test_ani_af_same_genome_clusters():
    # uisek02: ANI 100%, AF 100% → one vOTU of two candidates.
    scored = {frozenset({"uisek02_001", "uisek02_002"}): (100.0, 100.0)}
    groups = _ani_af_clusters(["uisek02_001", "uisek02_002"], scored)
    assert _groups_as_sets(groups) == [["uisek02_001", "uisek02_002"]]


def test_ani_af_distinct_phages_stay_separate():
    # Clearly different phages (low ANI) → two singletons.
    scored = {frozenset({"a", "b"}): (11.8, 20.0)}
    groups = _ani_af_clusters(["a", "b"], scored)
    assert _groups_as_sets(groups) == [["a"], ["b"]]


def test_ani_af_high_ani_but_low_fraction_not_clustered():
    # High local identity but little of either genome aligns (AF below 85%):
    # NOT the same genome — the discriminator MIUViG adds over ANI alone.
    scored = {frozenset({"a", "b"}): (99.0, 40.0)}
    groups = _ani_af_clusters(["a", "b"], scored)
    assert _groups_as_sets(groups) == [["a"], ["b"]]


def test_ani_af_fraction_just_below_threshold_not_clustered():
    scored = {frozenset({"a", "b"}): (99.9, 84.9)}
    assert _groups_as_sets(_ani_af_clusters(["a", "b"], scored)) == [["a"], ["b"]]


def test_ani_af_three_candidates_mixed():
    # A ≡ B (same genome), C distinct from both.
    scored = {
        frozenset({"A", "B"}): (99.5, 97.0),
        frozenset({"A", "C"}): (30.0, 10.0),
        frozenset({"B", "C"}): (28.0, 9.0),
    }
    groups = _ani_af_clusters(["A", "B", "C"], scored)
    assert _groups_as_sets(groups) == [["C"], ["A", "B"]]


# ── _cluster_paf_rows (combined coverage across alignment blocks) ───────────────

def _rot_rows():
    """uisek02-like: one 6538 bp circular genome, two assemblers, split into two
    100%-identity blocks (4855 + 1810 bp) that each alone cover <80%."""
    return [
        # qname, qlen, qstart, qend, tname, tlen, tstart, tend, matches, block
        ("uisek02_001", 6538, 1683, 6538, "uisek02_002", 6538, 1683, 6538, 4855, 4855),
        ("uisek02_001", 6538, 0, 1810, "uisek02_002", 6538, 0, 1810, 1810, 1810),
    ]


def test_paf_circular_rotation_clusters():
    # Neither block clears 80% coverage alone (4855/6538=74%, 1810/6538=28%),
    # but summed they do → one genome. This is the regression under test.
    groups = _cluster_paf_rows(["uisek02_001", "uisek02_002"], _rot_rows())
    assert _groups_as_sets(groups) == [["uisek02_001", "uisek02_002"]]


def test_paf_single_block_per_rule_would_miss_but_combined_catches():
    # Sanity: with only the smaller block present it must NOT cluster (28% cov).
    rows = [_rot_rows()[1]]
    groups = _cluster_paf_rows(["uisek02_001", "uisek02_002"], rows)
    assert _groups_as_sets(groups) == [["uisek02_001"], ["uisek02_002"]]


def test_paf_distinct_small_overlap_not_clustered():
    # Two different phages sharing a short 900 bp region → not the same genome.
    rows = [("g1", 6538, 0, 900, "g3", 6000, 0, 900, 900, 900)]
    groups = _cluster_paf_rows(["g1", "g3"], rows)
    assert _groups_as_sets(groups) == [["g1"], ["g3"]]


def test_paf_full_coverage_clusters():
    rows = [("a", 1000, 0, 1000, "b", 1000, 0, 1000, 1000, 1000)]
    assert _groups_as_sets(_cluster_paf_rows(["a", "b"], rows)) == [["a", "b"]]


def test_paf_low_identity_not_clustered():
    # Full coverage but 90% identity (< 95%) → different species.
    rows = [("a", 1000, 0, 1000, "b", 1000, 0, 1000, 900, 1000)]
    assert _groups_as_sets(_cluster_paf_rows(["a", "b"], rows)) == [["a"], ["b"]]


def test_paf_ignores_self_and_unknown_names():
    rows = [
        ("a", 1000, 0, 1000, "a", 1000, 0, 1000, 1000, 1000),   # self-hit
        ("a", 1000, 0, 1000, "zzz", 1000, 0, 1000, 1000, 1000),  # unknown name
    ]
    assert _groups_as_sets(_cluster_paf_rows(["a", "b"], rows)) == [["a"], ["b"]]


# ── _cluster_skani wiring (skani preferred path) ───────────────────────────────

def test_cluster_skani_falls_back_without_pyskani(monkeypatch):
    # Returns None (→ caller uses the alignment fallback) when Pyskani is absent.
    monkeypatch.setattr(quality, "pyskani_available", lambda: False)
    assert quality._cluster_skani(["a", "b"], {"a": "ACGT", "b": "ACGT"}) is None


def test_cluster_skani_clusters_from_scores(monkeypatch):
    monkeypatch.setattr(quality, "pyskani_available", lambda: True)
    monkeypatch.setattr(
        quality, "compute_ani_af",
        lambda seqs: {frozenset({"a", "b"}): (100.0, 100.0)},
    )
    groups = quality._cluster_skani(["a", "b"], {"a": "AC", "b": "AC"})
    assert _groups_as_sets(groups) == [["a", "b"]]


def test_cluster_skani_none_when_no_scores(monkeypatch):
    monkeypatch.setattr(quality, "pyskani_available", lambda: True)
    monkeypatch.setattr(quality, "compute_ani_af", lambda seqs: None)
    assert quality._cluster_skani(["a", "b"], {"a": "AC", "b": "AC"}) is None


# ── _merge_clusterings (skani + small-genome minimap2 reinforcement) ────────────
#
# Regression (uisek04): with Pyskani present, Module 06 ran skani over all
# candidates and skani left the identical 6.5 kb Inovirus pair uisek04_002 /
# uisek04_003 split (skani under-samples markers at that genome size). A minimap2
# pass over the small-genome subset catches it; merging the two clusterings
# collapses the pair while leaving the large-genome groups untouched.

def test_merge_clusterings_joins_pair_skani_left_split():
    singles = ["big_a", "inovirus_1", "inovirus_2"]
    skani = [["big_a"], ["inovirus_1"], ["inovirus_2"]]   # skani split the pair
    minimap2 = [["inovirus_1", "inovirus_2"]]             # alignment caught it
    merged = _merge_clusterings(singles, skani, minimap2)
    assert _groups_as_sets(merged) == [["big_a"], ["inovirus_1", "inovirus_2"]]


def test_merge_clusterings_is_monotonic_keeps_skani_groups():
    # A group skani already made must survive the merge (never split).
    singles = ["a", "b", "c"]
    skani = [["a", "b"], ["c"]]
    minimap2 = [["c"]]            # small subset adds nothing new
    merged = _merge_clusterings(singles, skani, minimap2)
    assert _groups_as_sets(merged) == [["c"], ["a", "b"]]


def test_merge_clusterings_transitive_union():
    singles = ["a", "b", "c"]
    merged = _merge_clusterings(singles, [["a", "b"]], [["b", "c"]])
    assert _groups_as_sets(merged) == [["a", "b", "c"]]


def test_merge_clusterings_ignores_unknown_ids():
    singles = ["a", "b"]
    merged = _merge_clusterings(singles, [["a", "b", "ghost"]])
    assert _groups_as_sets(merged) == [["a", "b"]]


# ── _write_combined_reference (unique names for coverage read-recruitment) ──────

def _seq_names(fasta: Path) -> list[str]:
    return [ln[1:].strip() for ln in fasta.read_text().splitlines()
            if ln.startswith(">")]


def test_combined_reference_single_contig_keeps_bare_id(tmp_path):
    """Single-contig candidates keep the bare candidate id (common case)."""
    fa = tmp_path / "gutvir02_001.fasta"
    fa.write_text(">contigA\nACGTACGT\n")
    out = tmp_path / "combined.fasta"
    mapping = _write_combined_reference([fa], out)
    assert _seq_names(out) == ["gutvir02_001"]
    assert mapping == {"gutvir02_001": "gutvir02_001"}


def test_combined_reference_multicontig_names_are_unique(tmp_path):
    """A multi-contig (bin-rescue) candidate must NOT emit duplicate names —
    duplicate @SQ entries abort the samtools pipeline (gutvir02_091 bug)."""
    fa = tmp_path / "gutvir02_091.fasta"
    fa.write_text(">c1\nACGT\n>c2\nTTTT\n>c3\nGGGG\n")
    out = tmp_path / "combined.fasta"
    mapping = _write_combined_reference([fa], out)
    names = _seq_names(out)
    assert len(names) == len(set(names)) == 3          # all unique
    assert names == ["gutvir02_091__c1", "gutvir02_091__c2", "gutvir02_091__c3"]
    # every suffixed contig maps back to the one candidate id
    assert set(mapping.values()) == {"gutvir02_091"}


def test_combined_reference_mixed_candidates_unique_across_set(tmp_path):
    fa1 = tmp_path / "gutvir02_001.fasta"
    fa1.write_text(">x\nACGT\n")
    fa2 = tmp_path / "gutvir02_091.fasta"
    fa2.write_text(">a\nAAAA\n>b\nCCCC\n")
    out = tmp_path / "combined.fasta"
    mapping = _write_combined_reference([fa1, fa2], out)
    names = _seq_names(out)
    assert len(names) == len(set(names))               # no collisions overall
    assert mapping["gutvir02_001"] == "gutvir02_001"
    assert mapping["gutvir02_091__c1"] == "gutvir02_091"
    assert mapping["gutvir02_091__c2"] == "gutvir02_091"
