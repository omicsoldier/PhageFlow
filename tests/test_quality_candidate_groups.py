"""Grouping of annotation-ready candidates by recovery class in the Module 06
completion panel (quality-ordered, flat-list-capped)."""
from __future__ import annotations

from phageflow.modules.quality import (
    _cap_list,
    _format_candidate_groups,
    _read_candidate_tiers,
    _PANEL_LIST_CAP,
    _TIER_COMPLETE,
    _TIER_HQ,
    _TIER_MQ,
    _TIER_BIN,
)


def test_cap_list_short_shows_all():
    ids = ["s_001", "s_002", "s_003"]
    out = _cap_list(ids)
    assert out == "s_001, s_002, s_003"
    assert "more" not in out


def test_cap_list_long_caps_with_tail():
    ids = [f"s_{i:03d}" for i in range(1, 21)]          # 20 ids
    out = _cap_list(ids)
    assert "s_001" in out and f"s_{_PANEL_LIST_CAP:03d}" in out
    assert f"s_{_PANEL_LIST_CAP + 1:03d}" not in out    # 7th id not listed
    assert f"+{20 - _PANEL_LIST_CAP} more" in out


def test_format_groups_ordered_best_class_first():
    cand_ids = ["s_001", "s_002", "s_003", "s_004"]
    tiers = {
        "s_001": _TIER_COMPLETE,
        "s_002": _TIER_HQ,
        "s_003": _TIER_MQ,
        "s_004": _TIER_BIN,
    }
    out = _format_candidate_groups(cand_ids, tiers)
    text = "\n".join(out)
    # one line per non-empty class, complete first and bin-rescue last
    assert len(out) == 4
    assert "Complete" in out[0]
    assert "High-quality" in out[1]
    assert "Medium-quality" in out[2]
    assert "Bin-rescue" in out[3]
    assert text.index("Complete") < text.index("Bin-rescue")


def test_format_groups_counts_and_skips_empty_classes():
    cand_ids = ["s_001", "s_002", "s_003"]
    tiers = {"s_001": _TIER_COMPLETE, "s_002": _TIER_COMPLETE, "s_003": _TIER_MQ}
    out = _format_candidate_groups(cand_ids, tiers)
    assert len(out) == 2                        # no HQ / large-ND / bin lines
    assert "(2)" in out[0] and "Complete" in out[0]
    assert "(1)" in out[1] and "Medium-quality" in out[1]


def test_format_groups_unexpected_tier_falls_into_unclassified():
    out = _format_candidate_groups(["s_001"], {"s_001": "weird-tier"})
    assert len(out) == 1
    assert "Unclassified" in out[0] and "s_001" in out[0]


def test_read_candidate_tiers_dedups_multicontig_bin(tmp_path):
    rm = tmp_path / "rename_map.tsv"
    rm.write_text(
        "seq_name\tcandidate_id\ttier\n"
        "ctgA\ts_001\tcomplete\n"
        "ctgB\ts_002\tbin-rescue\n"
        "ctgC\ts_002\tbin-rescue\n"     # same bin candidate, second contig
    )
    tiers = _read_candidate_tiers(rm)
    assert tiers == {"s_001": "complete", "s_002": "bin-rescue"}


def test_read_candidate_tiers_missing_file_is_empty(tmp_path):
    assert _read_candidate_tiers(tmp_path / "absent.tsv") == {}
