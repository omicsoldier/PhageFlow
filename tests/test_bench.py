"""Unit tests for the rescue benchmark harness (phageflow.bench).

The whole loop runs with no external tool: synthetic genomes, a fragmenter, a
SAM-start simulator, and pure-Python calibration metrics.
"""

from __future__ import annotations

import math

from phageflow.bench import (
    TruthGenome,
    apply_isotonic,
    auroc,
    brier_score,
    calibration_report,
    confusion_at,
    fragment_genome,
    pair_confidence_with_truth,
    pav_isotonic,
    reliability_bins,
    simulate_sam,
    synthesize_genome,
    truth_labels,
    write_fragments_fasta,
)
from phageflow.rescue.packaging import iter_sam, packaging_classes, terminus_stats
from phageflow.rescue.score import score_all
from phageflow.rescue.signals import compute_rescue_signals
from phageflow.rescue.termini import terminal_repeat


# ── Synthetic truth genomes ──────────────────────────────────────────────────

def test_synthesize_dtr_genome_has_detectable_terminal_repeat():
    spec = TruthGenome("g1", length=4000, topology="circular",
                       packaging="DTR", dtr_len=250)
    seq = synthesize_genome(spec, seed=1)
    assert len(seq) == 4000 + 250            # prefix duplicated at the end
    tr = terminal_repeat(seq)
    assert tr.kind == "DTR"
    assert tr.length >= 250

    # A genome without a DTR spec has no direct terminal repeat.
    plain = synthesize_genome(TruthGenome("g2", length=4000), seed=1)
    assert len(plain) == 4000
    assert terminal_repeat(plain).kind != "DTR"


def test_synthesize_is_deterministic():
    spec = TruthGenome("g", length=2000)
    assert synthesize_genome(spec, seed=7) == synthesize_genome(spec, seed=7)


# ── Fragmenter ───────────────────────────────────────────────────────────────

def test_fragment_single_is_complete():
    frags = fragment_genome("ACGT" * 500, "s1", n_fragments=1)
    assert len(frags) == 1
    assert frags[0].is_complete and frags[0].completeness_truth == 1.0


def test_fragment_many_are_partial_and_cover_the_genome():
    seq = "ACGT" * 1000  # 4000 bp
    frags = fragment_genome(seq, "s1", n_fragments=4, seed=3)
    assert len(frags) == 4
    assert all(not fr.is_complete for fr in frags)
    assert sum(len(fr.seq) for fr in frags) == len(seq)
    assert math.isclose(sum(fr.completeness_truth for fr in frags), 1.0, abs_tol=1e-3)


def test_write_fragments_fasta_roundtrips(tmp_path):
    frags = fragment_genome("ACGTACGT" * 100, "s1", n_fragments=3, seed=1)
    fa = write_fragments_fasta(frags, tmp_path / "frags.fasta")
    text = fa.read_text()
    assert text.count(">") == 3
    assert "source=s1" in text
    lengths = compute_rescue_signals.__module__  # import-sanity, module resolvable
    assert lengths


def test_truth_labels_maps_ids():
    frags = fragment_genome("ACGT" * 100, "s1", n_fragments=1)
    frags += fragment_genome("TTTT" * 100, "s2", n_fragments=2, seed=2)
    labels = truth_labels(frags)
    assert labels["s1_frag1"] == 1
    assert all(v == 0 for k, v in labels.items() if k.startswith("s2_"))


# ── Calibration metrics ──────────────────────────────────────────────────────

def test_brier_score():
    assert brier_score([1.0, 0.0], [1, 0]) == 0.0
    assert math.isclose(brier_score([0.5, 0.5], [1, 0]), 0.25)


def test_auroc_perfect_reversed_and_tied():
    assert auroc([0.9, 0.8, 0.2, 0.1], [1, 1, 0, 0]) == 1.0
    assert auroc([0.9, 0.8, 0.2, 0.1], [0, 0, 1, 1]) == 0.0
    assert auroc([0.5, 0.5], [1, 0]) == 0.5            # tie → 0.5
    assert math.isnan(auroc([0.4, 0.6], [1, 1]))       # one class → undefined


def test_reliability_bins_count_and_fractions():
    probs = [0.05, 0.15, 0.95, 0.99]
    labels = [0, 0, 1, 1]
    bins = reliability_bins(probs, labels, n_bins=10)
    assert len(bins) == 10
    assert bins[0].n == 1 and bins[0].frac_pos == 0.0       # [0.0,0.1) → 0.05
    assert bins[1].n == 1 and bins[1].frac_pos == 0.0       # [0.1,0.2) → 0.15
    assert bins[-1].n == 2 and bins[-1].frac_pos == 1.0     # [0.9,1.0] → 0.95,0.99
    assert sum(b.n for b in bins) == 4


def test_pav_isotonic_is_monotone_and_applies():
    probs = [0.1, 0.4, 0.35, 0.8]
    labels = [0, 0, 1, 1]
    mapping = pav_isotonic(probs, labels)
    values = [v for _x, v in mapping]
    assert values == sorted(values)                    # non-decreasing
    assert apply_isotonic(mapping, 0.05) <= apply_isotonic(mapping, 0.9)
    assert apply_isotonic([], 0.42) == 0.42            # empty → identity


def test_confusion_at_threshold():
    c = confusion_at([0.9, 0.6, 0.2, 0.1], [1, 0, 1, 0], threshold=0.5)
    assert (c.tp, c.fp, c.tn, c.fn) == (1, 1, 1, 1)
    assert math.isclose(c.precision, 0.5) and math.isclose(c.recall, 0.5)


# ── Read-start simulator feeds the read-level signals ────────────────────────

def test_simulate_cos_is_classified_cos():
    lines = simulate_sam("c1", length=5000, packaging="cos", coverage=30, seed=1)
    call = packaging_classes(iter_sam(lines), {"c1": 5000})["c1"]
    assert call.read_class == "cos"


def test_simulate_pac_is_classified_pac_with_terminus():
    lines = simulate_sam("c1", length=5000, packaging="pac", coverage=30, seed=1)
    recs = list(iter_sam(lines))
    assert packaging_classes(recs, {"c1": 5000})["c1"].read_class == "pac"
    assert terminus_stats(recs, {"c1": 5000})["c1"].has_terminus is True


def test_simulate_none_is_undetermined():
    lines = simulate_sam("c1", length=5000, packaging="none", coverage=30, seed=1)
    call = packaging_classes(iter_sam(lines), {"c1": 5000})["c1"]
    assert call.read_class == "undetermined"


# ── End-to-end: score a complete genome above its fragments ──────────────────

def test_benchmark_end_to_end_complete_scores_above_fragments(tmp_path):
    complete_seq = synthesize_genome(
        TruthGenome("complete", length=5000, packaging="DTR", dtr_len=300), seed=1)
    partial_seq = synthesize_genome(TruthGenome("partial", length=5000), seed=2)

    frags = fragment_genome(complete_seq, "complete", n_fragments=1)
    frags += fragment_genome(partial_seq, "partial", n_fragments=4, seed=5)
    fa = write_fragments_fasta(frags, tmp_path / "all.fasta")
    truth = truth_labels(frags)

    rows = compute_rescue_signals(fa)
    scores = score_all(rows)
    by_id = {s.contig: s for s in scores}

    assert by_id["complete_frag1"].completeness_class in ("complete", "high-quality")
    complete_conf = by_id["complete_frag1"].confidence
    for cid, s in by_id.items():
        if cid != "complete_frag1":
            assert complete_conf > s.confidence

    probs, labels = pair_confidence_with_truth(scores, truth)
    assert len(probs) == len(frags) and sum(labels) == 1
    report = calibration_report(probs, labels)
    assert report["n"] == len(frags) and report["n_positive"] == 1
    assert 0.0 <= report["brier"] <= 1.0


# ── Victus-side wrappers: command builders (pure, no tools) ──────────────────

from phageflow.bench.assemble import build_spades_cmd          # noqa: E402
from phageflow.bench.harness import (                          # noqa: E402
    label_contigs_by_length,
    run_benchmark,
)
from phageflow.bench.simreads import (                         # noqa: E402
    build_art_cmd,
    build_iss_cmd,
    reads_for_coverage,
)


def test_build_spades_cmd():
    cmd = build_spades_cmd("r1.fq", "r2.fq", "/out", threads=4, memory_gb=16)
    assert cmd[0] == "spades.py"
    assert "--pe1-1" in cmd and "--pe1-2" in cmd and "-o" in cmd
    assert "--only-assembler" in cmd      # skip BayesHammer (fails on sim reads)
    assert "-k" not in cmd                 # k auto-selected by default
    assert "--metaviral" not in cmd
    meta = build_spades_cmd("r1", "r2", "/o", threads=1, memory_gb=8,
                            metaviral=True, kmers="21,33,55")
    assert meta[1] == "--metaviral"
    assert "-k" in meta and "21,33,55" in meta


def test_reads_for_coverage_and_sim_cmds():
    assert reads_for_coverage(30, 6000, 150) == 1200      # 30*6000/150
    iss = build_iss_cmd("g.fa", "/out/pref", n_reads=1000, seed=3)
    assert iss[0] == "iss" and "--n_reads" in iss and "--seed" in iss
    art = build_art_cmd("g.fa", "/out/pref", fold_coverage=30.0)
    assert art[0] == "art_illumina" and "-f" in art and "-p" in art


def test_label_contigs_by_length():
    items = label_contigs_by_length({"n1": 5000, "n2": 1000}, "g", "30", 5000)
    by = {it.contig: it for it in items}
    assert by["n1"].is_complete and by["n1"].completeness_truth == 1.0
    assert not by["n2"].is_complete and by["n2"].completeness_truth == 0.2


def test_effective_mode_follows_tool_availability(monkeypatch):
    import phageflow.bench.harness as h
    monkeypatch.setattr(h, "simulator_available", lambda: "iss")
    monkeypatch.setattr(h, "spades_available", lambda: True)
    assert h.effective_mode("auto") == "assembly"
    monkeypatch.setattr(h, "spades_available", lambda: False)
    assert h.effective_mode("auto") == "fragment"
    assert h.effective_mode("fragment") == "fragment"       # explicit wins


def test_run_benchmark_fragment_mode_writes_report(tmp_path):
    from types import SimpleNamespace
    cfg = SimpleNamespace(results=lambda step: tmp_path / step, threads=2, memory_gb=8)
    specs = [
        TruthGenome("dtr", 3000, "circular", "DTR", dtr_len=200),
        TruthGenome("plain", 3000, "linear", "none"),
    ]
    out = tmp_path / "bench"
    report = run_benchmark(cfg, specs, mode="fragment", out_dir=out, seed=1)

    assert report["mode"] == "fragment" and report["simulator"] == "none"
    # Each genome yields one complete contig + a fragmented set.
    assert report["n_positive"] == 2
    assert report["n"] >= 2
    assert 0.0 <= report["brier"] <= 1.0

    for name in ("benchmark_scores.tsv", "benchmark_calibration.tsv",
                 "benchmark_reliability.tsv", "benchmark_isotonic.tsv"):
        assert (out / name).exists(), name
    scores = (out / "benchmark_scores.tsv").read_text()
    assert "truth_complete" in scores.splitlines()[0]
