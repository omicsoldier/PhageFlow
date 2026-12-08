"""Unit tests for fragment reconciliation (phageflow.rescue.reconcile).

Requires networkx (declared dependency). The graph shapes are tiny and known.
"""

from __future__ import annotations

import pytest

from phageflow.rescue.packaging import FragmentLink
from phageflow.rescue.reconcile import reconcile_fragments, write_reconciliation_tsv

pytest.importorskip("networkx")


def test_pair_group():
    groups = reconcile_fragments([FragmentLink("a", "b", 5)])
    assert len(groups) == 1
    g = groups[0]
    assert g.structure == "pair"
    assert g.n_contigs == 2
    assert g.order == "a|b"
    assert g.min_support == 5
    assert g.confidence == 0.5          # 5 / (5 + 5)


def test_linear_chain_ordered():
    links = [FragmentLink("a", "b", 10), FragmentLink("b", "c", 8)]
    lengths = {"a": 1000, "b": 2000, "c": 1500}
    (g,) = reconcile_fragments(links, lengths=lengths)
    assert g.structure == "linear"
    assert g.order == "a|b|c"           # traversed from an endpoint
    assert g.total_length == 4500
    assert g.min_support == 8           # weakest link in the chain
    assert g.n_edges == 2


def test_circular_group():
    links = [FragmentLink("a", "b", 5), FragmentLink("b", "c", 5),
             FragmentLink("a", "c", 5)]
    (g,) = reconcile_fragments(links)
    assert g.structure == "circular"
    assert g.n_contigs == 3
    assert set(g.order.split("|")) == {"a", "b", "c"}


def test_branching_group_has_no_order():
    links = [FragmentLink("hub", "a", 5), FragmentLink("hub", "b", 5),
             FragmentLink("hub", "c", 5)]
    (g,) = reconcile_fragments(links)
    assert g.structure == "branching"
    assert g.order == ""
    # Branching confidence is discounted: 0.6 * 5/(5+5) = 0.3.
    assert g.confidence == 0.3


def test_min_support_filter_drops_weak_links():
    assert reconcile_fragments([FragmentLink("a", "b", 1)], min_support=2) == []


def test_multiple_groups_sorted_by_confidence():
    links = [
        FragmentLink("a", "b", 20),   # strong pair
        FragmentLink("c", "d", 3),    # weak pair
    ]
    groups = reconcile_fragments(links)
    assert len(groups) == 2
    assert groups[0].contigs == ("a", "b")       # higher confidence first
    assert groups[0].confidence > groups[1].confidence


def test_write_reconciliation_tsv(tmp_path):
    groups = reconcile_fragments([FragmentLink("a", "b", 5)],
                                 lengths={"a": 100, "b": 200})
    out = write_reconciliation_tsv(groups, tmp_path / "recon.tsv")
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == [
        "group", "n_contigs", "structure", "total_length",
        "n_edges", "min_support", "order", "confidence",
    ]
    assert lines[1].startswith("group_1\t2\tpair\t300\t")
