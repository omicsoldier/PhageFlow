"""Tests for genome resolution synthesis (phageflow.rescue.resolve)."""
from __future__ import annotations

from phageflow.rescue.reconcile import ReconcileGroup
from phageflow.rescue.resolve import resolve_genomes, summarise, write_resolution_tsv
from phageflow.rescue.score import RescueScore


def _score(contig, length, conf, cls, strong=0, rationale="none"):
    return RescueScore(contig, length, conf, cls, strong, rationale)


def test_single_circular_contig_is_one_complete_genome():
    scores = [_score("c1", 40000, 0.95, "complete", 1, "DTR")]
    mols = resolve_genomes(scores, [], circular_contigs={"c1"})
    assert len(mols) == 1
    assert mols[0].resolution == "circular"
    assert mols[0].n_contigs == 1
    s = summarise(mols)
    assert s.n_circular == 1
    assert "1 complete genome" in s.headline


def test_complete_without_graph_loop_is_complete_not_circular():
    scores = [_score("c1", 40000, 0.92, "complete", 1, "ITR")]
    mols = resolve_genomes(scores, [], circular_contigs=set())
    assert mols[0].resolution == "complete"


def test_linked_fragments_become_one_multi_fragment_molecule():
    scores = [_score("c2", 6000, 0.3, "fragment"),
              _score("c3", 5000, 0.3, "fragment")]
    grp = ReconcileGroup(("c2", "c3"), 2, "pair", 11000, 1, 5, "c2|c3", 0.5)
    mols = resolve_genomes(scores, [grp])
    assert len(mols) == 1
    assert mols[0].resolution == "multi-fragment"
    assert mols[0].n_contigs == 2
    assert mols[0].structure == "pair"


def test_fragment_in_group_not_double_counted_as_singleton():
    # c2/c3 are linked; c4 is a lone fragment. Expect 2 molecules, 3 contigs.
    scores = [_score("c2", 6000, 0.3, "fragment"),
              _score("c3", 5000, 0.3, "fragment"),
              _score("c4", 4000, 0.3, "fragment")]
    grp = ReconcileGroup(("c2", "c3"), 2, "pair", 11000, 1, 5, "c2|c3", 0.5)
    mols = resolve_genomes(scores, [grp])
    assert len(mols) == 2
    s = summarise(mols)
    assert s.n_input_contigs == 3
    assert s.n_multi_fragment == 1
    assert s.n_fragment == 1


def test_overlapping_groups_first_wins():
    scores = [_score("c1", 100, 0.3, "fragment"),
              _score("c2", 100, 0.3, "fragment"),
              _score("c3", 100, 0.3, "fragment")]
    # two groups sharing c2; the first claims c1,c2 so the second is dropped
    g1 = ReconcileGroup(("c1", "c2"), 2, "pair", 200, 1, 9, "c1|c2", 0.9)
    g2 = ReconcileGroup(("c2", "c3"), 2, "pair", 200, 1, 3, "c2|c3", 0.3)
    mols = resolve_genomes(scores, [g1, g2])
    multi = [m for m in mols if m.resolution == "multi-fragment"]
    assert len(multi) == 1
    assert multi[0].members == ("c1", "c2")
    # c3 survives as a lone fragment
    assert any(m.members == ("c3",) for m in mols)


def test_one_genome_as_several_fragments_headline():
    # the key framing: several contigs, one molecule — not "3 genomes"
    scores = [_score(f"c{i}", 5000, 0.3, "fragment") for i in range(1, 4)]
    grp = ReconcileGroup(("c1", "c2", "c3"), 3, "linear", 15000, 2, 4, "c1|c2|c3", 0.44)
    mols = resolve_genomes(scores, [grp])
    s = summarise(mols)
    assert s.n_molecules == 1
    assert s.n_multi_fragment == 1
    assert "multi-fragment" in s.headline


def test_ordering_circular_first_then_fragments():
    scores = [_score("frag", 3000, 0.3, "fragment"),
              _score("circ", 40000, 0.95, "complete", 1, "DTR")]
    mols = resolve_genomes(scores, [], circular_contigs={"circ"})
    assert mols[0].resolution == "circular"
    assert mols[-1].resolution == "fragment"


def test_write_resolution_tsv(tmp_path):
    scores = [_score("c1", 40000, 0.95, "complete", 1, "DTR")]
    mols = resolve_genomes(scores, [], circular_contigs={"c1"})
    out = write_resolution_tsv(mols, tmp_path / "res.tsv")
    text = out.read_text()
    assert text.splitlines()[0].startswith("molecule_id\tresolution")
    assert "circular" in text
    assert "c1" in text


def test_empty_input():
    mols = resolve_genomes([], [])
    assert mols == []
    s = summarise(mols)
    assert s.n_molecules == 0
    assert "none" in s.headline
