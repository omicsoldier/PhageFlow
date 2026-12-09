"""Unit tests for the native genome-rescue signal subsystem (phageflow.rescue).

All signals are pure-Python and deterministic, so these tests use small
synthetic sequences and graphs with known structure — no external tools,
no databases, no network.
"""

from __future__ import annotations

import random

from phageflow.rescue.gfa import (
    GfaSegment,
    circular_segments,
    match_contig_to_segment,
    parse_gfa,
    parse_paths,
    path_circular,
    resolve_gfa,
)
from phageflow.rescue.signals import compute_rescue_signals, write_signals_tsv
from phageflow.rescue.skew import gc_skew
from phageflow.rescue.termini import revcomp, terminal_repeat


def _rand_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


# ── Terminal repeats (termini.py) ──────────────────────────────────────────────

def test_terminal_repeat_detects_dtr():
    r = _rand_seq(40, 1)
    m = _rand_seq(120, 2)
    seq = r + m + r                      # direct terminal repeat of 40 bp
    res = terminal_repeat(seq)
    assert res.kind == "DTR"
    assert res.length == 40


def test_terminal_repeat_detects_itr():
    p = _rand_seq(40, 3)
    m = _rand_seq(120, 4)
    seq = p + m + revcomp(p)             # inverted terminal repeat of 40 bp
    res = terminal_repeat(seq)
    assert res.kind == "ITR"
    assert res.length >= 40


def test_terminal_repeat_dtr_precedence_over_itr():
    # A DTR and ITR of equal length → DTR reported (true circular genomes present
    # as DTRs). A palindromic unit is both its own forward and inverted repeat.
    pal = "ACGTACGTACGTACGTACGT"            # revcomp-symmetric 20-mer
    seq = pal + _rand_seq(80, 5) + pal
    res = terminal_repeat(seq)
    assert res.kind == "DTR"


def test_terminal_repeat_none_for_random_sequence():
    assert terminal_repeat(_rand_seq(300, 6)).kind is None


def test_terminal_repeat_ignores_short_repeats():
    r = _rand_seq(10, 7)                  # 10 bp < default min_len 20
    seq = r + _rand_seq(100, 8) + r
    assert terminal_repeat(seq).kind is None


def test_revcomp_roundtrip():
    s = _rand_seq(50, 9)
    assert revcomp(revcomp(s)) == s


# ── GC skew (skew.py) ───────────────────────────────────────────────────────────

def test_gc_skew_two_domain_is_coherent():
    seq = "G" * 5000 + "C" * 5000          # one clean + → − transition
    sk = gc_skew(seq)
    assert sk.sign_changes == 1
    assert sk.amplitude > 0.0
    assert sk.gc_content == 1.0


def test_gc_skew_alternating_is_incoherent():
    seq = ("G" * 50 + "C" * 50) * 50       # 100 windows flip sign every window
    sk = gc_skew(seq)
    assert sk.sign_changes > 2


def test_gc_skew_short_sequence_is_neutral():
    sk = gc_skew("ACGT" * 5)               # 20 bp < n_windows
    assert sk.sign_changes == 0
    assert sk.amplitude == 0.0


def test_gc_skew_no_gc_is_neutral():
    sk = gc_skew("AT" * 5000)
    assert sk.sign_changes == 0
    assert sk.gc_content == 0.0


# ── GFA topology (gfa.py) ───────────────────────────────────────────────────────

def test_parse_gfa(tmp_path):
    gfa = tmp_path / "g.gfa"
    gfa.write_text(
        "H\tVN:Z:1.0\n"
        "S\t1\tACGTACGT\tLN:i:200\tdp:f:30.0\n"
        "S\t2\t*\tLN:i:50\tKC:i:500\n"
        "L\t1\t+\t2\t+\t0M\n"
    )
    segs, links = parse_gfa(gfa)
    assert segs["1"] == GfaSegment("1", 200, 30.0)
    assert segs["2"].length == 50
    assert segs["2"].depth == 10.0           # KC 500 / length 50
    assert links == [("1", "+", "2", "+")]


def test_parse_gfa_missing_file(tmp_path):
    segs, links = parse_gfa(tmp_path / "nope.gfa")
    assert segs == {} and links == []


def test_circular_segments_self_loop():
    segs = {"1": GfaSegment("1", 200, 30.0), "2": GfaSegment("2", 50, 10.0),
            "3": GfaSegment("3", 60, 10.0)}
    links = [("1", "+", "1", "+"),           # self-loop on 1 → circular
             ("2", "+", "3", "+")]           # linear 2→3 with dead ends
    assert circular_segments(segs, links) == {"1"}


def test_circular_segments_simple_cycle():
    segs = {"A": GfaSegment("A", 100, 5.0), "B": GfaSegment("B", 100, 5.0)}
    links = [("A", "+", "B", "+"), ("B", "+", "A", "+")]   # closed 2-cycle
    assert circular_segments(segs, links) == {"A", "B"}


def test_circular_segments_branch_not_circular():
    segs = {"A": GfaSegment("A", 100, 5.0), "B": GfaSegment("B", 100, 5.0),
            "C": GfaSegment("C", 100, 5.0)}
    # A's right end links to both B and C → a branch, not a simple cycle.
    links = [("A", "+", "B", "+"), ("A", "+", "C", "+")]
    assert circular_segments(segs, links) == set()


def test_match_contig_to_segment_by_length_and_depth():
    segs = {"1": GfaSegment("1", 40, 30.0), "2": GfaSegment("2", 40, 10.0)}
    # Two length-40 segments; depth breaks the tie.
    assert match_contig_to_segment("SPAdes|NODE_5_length_40_cov_30.0", segs) == "1"


def test_match_contig_to_segment_unique_length():
    segs = {"1": GfaSegment("1", 200, 30.0), "2": GfaSegment("2", 50, 10.0)}
    assert match_contig_to_segment("NODE_1_length_200_cov_12.3", segs) == "1"


def test_match_contig_to_segment_no_match():
    segs = {"1": GfaSegment("1", 999, 30.0)}
    assert match_contig_to_segment("NODE_1_length_200_cov_12.3", segs) is None
    assert match_contig_to_segment("header_without_length_field", segs) is None


# ── Integration (signals.py) ─────────────────────────────────────────────────────

def _write_coverm_tsv(path, rows):
    """Write a minimal CoverM-style TSV (mean / trimmed / covered / variance)."""
    header = "Contig\tx Mean\tx Trimmed Mean\tx Covered Bases\tx Variance\n"
    with open(path, "w") as fh:
        fh.write(header)
        for contig, mean, var, covered in rows:
            fh.write(f"{contig}\t{mean}\t{mean}\t{covered}\t{var}\n")


def test_compute_rescue_signals_end_to_end(tmp_path):
    r = _rand_seq(40, 11)
    m = _rand_seq(160, 12)
    dtr_seq = r + m + r                       # 240 bp, DTR
    plain_seq = _rand_seq(300, 13)            # no terminal repeat

    dtr_id = "c_dtr_length_240_cov_30.0"
    plain_id = "c_plain_length_300_cov_8.0"

    contigs = tmp_path / "contigs.fasta"
    contigs.write_text(f">{dtr_id}\n{dtr_seq}\n>{plain_id}\n{plain_seq}\n")

    # Graph: a self-loop on a length-240 segment → matches the DTR contig.
    gfa = tmp_path / "assembly_graph.gfa"
    gfa.write_text(
        "H\tVN:Z:1.0\n"
        "S\ts1\t*\tLN:i:240\tdp:f:30.0\n"
        "L\ts1\t+\ts1\t+\t0M\n"
    )

    cov = tmp_path / "cov.tsv"
    _write_coverm_tsv(cov, [
        (dtr_id, 100.0, 4.0, 240),            # cv = 2/100 = 0.02 → uniform
        (plain_id, 50.0, 10000.0, 300),       # cv = 100/50 = 2.0 → not uniform
    ])

    rows = compute_rescue_signals(contigs, gfa_path=gfa, coverage_tsv=cov)
    by_id = {r.contig: r for r in rows}

    dtr = by_id[dtr_id]
    assert dtr.terminal_repeat_kind == "DTR"
    assert dtr.terminal_repeat_len == 40
    assert dtr.graph_circular is True
    assert dtr.coverage_cv == 0.02
    assert "terminal_repeat:DTR" in dtr.signals
    assert "graph_circular" in dtr.signals
    assert "coverage_uniform" in dtr.signals
    assert dtr.n_signals >= 3

    plain = by_id[plain_id]
    assert plain.terminal_repeat_kind is None
    assert plain.graph_circular is None       # no matching graph segment
    assert plain.coverage_cv == 2.0
    assert "coverage_uniform" not in plain.signals


def test_compute_rescue_signals_without_graph_or_coverage(tmp_path):
    contigs = tmp_path / "contigs.fasta"
    contigs.write_text(f">solo_length_300_cov_5.0\n{_rand_seq(300, 14)}\n")
    rows = compute_rescue_signals(contigs)     # no gfa, no coverage
    assert len(rows) == 1
    assert rows[0].graph_circular is None
    assert rows[0].coverage_cv is None


def test_compute_rescue_signals_min_len_filter(tmp_path):
    contigs = tmp_path / "contigs.fasta"
    contigs.write_text(
        f">short_length_100\n{_rand_seq(100, 15)}\n"
        f">long_length_500\n{_rand_seq(500, 16)}\n"
    )
    rows = compute_rescue_signals(contigs, min_len=200)
    assert [r.contig for r in rows] == ["long_length_500"]


def test_write_signals_tsv(tmp_path):
    contigs = tmp_path / "contigs.fasta"
    contigs.write_text(f">x_length_300_cov_5.0\n{_rand_seq(300, 17)}\n")
    rows = compute_rescue_signals(contigs)
    out = write_signals_tsv(rows, tmp_path / "out.tsv")
    lines = out.read_text().splitlines()
    assert lines[0].split("\t")[0] == "contig"
    assert "graph_circular" in lines[0]
    # NA for the absent graph signal, one data row.
    assert len(lines) == 2
    assert "\tNA\t" in lines[1] or lines[1].endswith("NA") or "NA" in lines[1]


# ── GFA path-based circularity (real SPAdes topology) ─────────────────────────

# The assembly graph SPAdes actually emits for a circular genome with a
# collapsed terminal repeat (observed on victus for dtr_large): the contig is a
# multi-segment path (5957→5689→705→5689) with a short spur (705); it closes
# because 5689+ links back to 5957+. No single segment equals the contig length.
_DTR_GFA = (
    "S\t705\t*\tLN:i:109\n"
    "S\t5689\t*\tLN:i:501\n"
    "S\t5957\t*\tLN:i:39609\n"
    "L\t705\t-\t5689\t+\t55M\n"
    "L\t5957\t+\t5689\t+\t55M\n"
    "L\t5689\t+\t705\t-\t55M\n"
    "L\t5689\t+\t5957\t+\t55M\n"
    "P\tNODE_1_length_40555_cov_16.030815\t5957+,5689+,705-,5689+\t*\n"
)
_CONTIG = "NODE_1_length_40555_cov_16.030815"


def test_parse_paths_tokenises_oriented_segments(tmp_path):
    gfa = tmp_path / "g.gfa"
    gfa.write_text(_DTR_GFA)
    paths = parse_paths(gfa)
    assert paths[_CONTIG] == [("5957", "+"), ("5689", "+"), ("705", "-"), ("5689", "+")]
    assert parse_paths(tmp_path / "nope.gfa") == {}


def test_path_circular_closes_multisegment_contig_with_spur(tmp_path):
    gfa = tmp_path / "g.gfa"
    gfa.write_text(_DTR_GFA)
    _, links = parse_gfa(gfa)
    paths = parse_paths(gfa)
    assert path_circular(paths, links) == {_CONTIG}


def test_path_circular_open_path_not_circular(tmp_path):
    # Drop the closing link (5689+ -> 5957+): the walk no longer returns home.
    gfa = tmp_path / "g.gfa"
    gfa.write_text(_DTR_GFA.replace("L\t5689\t+\t5957\t+\t55M\n", ""))
    _, links = parse_gfa(gfa)
    paths = parse_paths(gfa)
    assert path_circular(paths, links) == set()


def test_resolve_gfa_prefers_with_scaffolds(tmp_path):
    (tmp_path / "assembly_graph_after_simplification.gfa").write_text("S\t1\tAC\n")
    assert resolve_gfa(tmp_path).name == "assembly_graph_after_simplification.gfa"
    (tmp_path / "assembly_graph_with_scaffolds.gfa").write_text("S\t1\tAC\n")
    assert resolve_gfa(tmp_path).name == "assembly_graph_with_scaffolds.gfa"
    assert resolve_gfa(tmp_path / "missing") is None


def test_compute_rescue_signals_graph_circular_from_path(tmp_path):
    gfa = tmp_path / "assembly_graph_with_scaffolds.gfa"
    gfa.write_text(_DTR_GFA)
    contigs = tmp_path / "contigs.fasta"
    contigs.write_text(f">{_CONTIG}\n" + "ACGT" * 40 + "\n")
    rows = compute_rescue_signals(contigs, gfa_path=gfa)
    assert len(rows) == 1
    assert rows[0].graph_circular is True            # resurrected signal fires
    assert "graph_circular" in rows[0].signals
