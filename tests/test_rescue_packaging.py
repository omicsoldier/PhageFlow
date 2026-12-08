"""Unit tests for read-level rescue signals (phageflow.rescue.packaging).

Every function operates on an iterable of SAM lines, so these tests feed
synthetic SAM directly — no samtools, no BAM, no alignment at test time.
"""

from __future__ import annotations

from phageflow.rescue.packaging import (
    fragment_links,
    iter_sam,
    terminus_stats,
)
from phageflow.rescue.signals import compute_rescue_signals, write_signals_tsv


def _sam(qname, flag, rname, pos, cigar="100M", rnext="=", pnext=0, tlen=0):
    return "\t".join([
        qname, str(flag), rname, str(pos), "60", cigar,
        rnext, str(pnext), str(tlen), "A" * 10, "I" * 10,
    ])


# ── SAM parsing (iter_sam) ──────────────────────────────────────────────────────

def test_iter_sam_skips_headers_and_nonprimary():
    lines = [
        "@HD\tVN:1.6",
        "@SQ\tSN:c1\tLN:1000",
        _sam("r1", 0, "c1", 10),            # primary forward → kept
        _sam("r2", 4, "*", 0),              # unmapped → skipped
        _sam("r3", 256, "c1", 20),          # secondary → skipped
        _sam("r4", 2048, "c1", 30),         # supplementary → skipped
        _sam("r5", 16, "c1", 40),           # primary reverse → kept
    ]
    recs = list(iter_sam(lines))
    assert [r.qname for r in recs] == ["r1", "r5"]


def test_sam_record_five_prime_forward_and_reverse():
    (fwd,) = list(iter_sam([_sam("f", 0, "c1", 100, "100M")]))
    assert fwd.five_prime == 100                # leftmost
    (rev,) = list(iter_sam([_sam("r", 16, "c1", 100, "100M")]))
    assert rev.five_prime == 199                # pos + ref_span - 1

    # CIGAR with a deletion consumes an extra reference base; soft-clips do not.
    (d,) = list(iter_sam([_sam("d", 16, "c1", 100, "50M1D49M")]))
    assert d.five_prime == 199                  # 100 + (50+1+49) - 1
    (s,) = list(iter_sam([_sam("s", 16, "c1", 100, "10S90M")]))
    assert s.five_prime == 189                  # 100 + 90 - 1 (soft-clip ignored)


# ── Terminus / packaging statistic ──────────────────────────────────────────────

def test_terminus_detects_packaging_peak():
    lengths = {"c1": 1000}
    lines = [_sam(f"peak{i}", 0, "c1", 1) for i in range(50)]      # 50 starts at pos 1
    lines += [_sam(f"bg{i}", 0, "c1", 100 + i * 10) for i in range(10)]  # scattered
    stats = terminus_stats(iter_sam(lines), lengths)
    t = stats["c1"]
    assert t.position == 1
    assert t.strand == "+"
    assert t.peak == 50
    assert t.tau > 20
    assert t.has_terminus is True


def test_terminus_flat_distribution_has_no_peak():
    lengths = {"c1": 1000}
    # One read starting at each of 100 distinct positions → no enrichment.
    lines = [_sam(f"r{i}", 0, "c1", 1 + i * 10) for i in range(100)]
    t = terminus_stats(iter_sam(lines), lengths)["c1"]
    assert t.peak == 1
    assert t.has_terminus is False


def test_terminus_reverse_strand_peak():
    lengths = {"c1": 1000}
    # Reverse reads whose 5' end (pos+99) piles up at 1000.
    lines = [_sam(f"r{i}", 16, "c1", 901, "100M") for i in range(40)]
    t = terminus_stats(iter_sam(lines), lengths)["c1"]
    assert t.strand == "-"
    assert t.position == 1000
    assert t.has_terminus is True


# ── Paired-end fragment linkage ──────────────────────────────────────────────────

def test_fragment_links_counts_cross_contig_pairs():
    lines = []
    # Two pairs bridging c1 <-> c2 (each pair reported by both mates).
    for i in range(2):
        lines.append(_sam(f"p{i}", 0, "c1", 10, rnext="c2"))
        lines.append(_sam(f"p{i}", 16, "c2", 20, rnext="c1"))
    # Same-contig and mate-less reads must not create links.
    lines.append(_sam("same", 0, "c1", 30, rnext="="))
    lines.append(_sam("none", 0, "c1", 40, rnext="*"))

    links = fragment_links(iter_sam(lines), min_links=1)
    assert len(links) == 1
    link = links[0]
    assert (link.contig_a, link.contig_b) == ("c1", "c2")
    assert link.n_links == 2                      # 4 observations / 2


def test_fragment_links_min_links_filter():
    lines = [_sam("p0", 0, "c1", 10, rnext="c2"),
             _sam("p0", 16, "c2", 20, rnext="c1")]   # 1 pair only
    assert fragment_links(iter_sam(lines), min_links=2) == []


# ── Integration with the signals table ───────────────────────────────────────────

def test_terminus_feeds_signals_table(tmp_path):
    import random
    seq = "".join(random.Random(1).choice("ACGT") for _ in range(2000))
    contigs = tmp_path / "c.fasta"
    contigs.write_text(f">c1_length_2000_cov_5.0\n{seq}\n")

    lengths = {"c1_length_2000_cov_5.0": 2000}
    lines = [_sam(f"r{i}", 0, "c1_length_2000_cov_5.0", 1) for i in range(60)]
    term = terminus_stats(iter_sam(lines), lengths)

    rows = compute_rescue_signals(contigs, terminus_by_contig=term)
    r = rows[0]
    assert r.has_terminus is True
    assert r.terminus_tau is not None
    assert "terminus_peak" in r.signals

    out = write_signals_tsv(rows, tmp_path / "out.tsv")
    header = out.read_text().splitlines()[0].split("\t")
    assert "terminus_tau" in header and "has_terminus" in header
