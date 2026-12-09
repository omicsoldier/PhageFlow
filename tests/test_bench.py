"""Unit tests for the rescue benchmark harness (phageflow.bench).

The whole loop runs with no external tool: synthetic genomes, a fragmenter, a
SAM-start simulator, and pure-Python calibration metrics.
"""

from __future__ import annotations

import math

import pytest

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


# ── Faithful read-level signals: circular template + read mapping ─────────────

from phageflow.bench.truth import simulation_template               # noqa: E402
from phageflow.bench.mapreads import (                               # noqa: E402
    _aggregate_depth,
    build_depth_cmd,
    build_index_cmd,
    build_map_sort_cmd,
    coverage_tsv_from_bam,
)
from phageflow.modules.coverage import _parse_coverage               # noqa: E402


def test_simulation_template_wraps_circular_only():
    circ = TruthGenome("c", 4000, "circular", "none")
    seq = synthesize_genome(circ, seed=1)
    tmpl = simulation_template(circ, seq)
    # Origin-spanning overlap appended (min(1000, len//2)); contig truth is still seq.
    assert len(tmpl) == len(seq) + 1000
    assert tmpl.startswith(seq)
    assert tmpl[len(seq):] == seq[:1000]            # wrapped prefix

    lin = TruthGenome("l", 4000, "linear", "none")
    lseq = synthesize_genome(lin, seed=1)
    assert simulation_template(lin, lseq) == lseq    # linear unchanged


def test_simulation_template_short_circular_caps_overlap():
    tiny = TruthGenome("t", 300, "circular", "none")
    seq = synthesize_genome(tiny, seed=0)
    tmpl = simulation_template(tiny, seq)
    assert len(tmpl) == len(seq) + len(seq) // 2     # overlap capped at len//2


def test_mapreads_command_builders_shape_and_pipe():
    idx = build_index_cmd("/w/contigs.fasta")
    assert idx.startswith("bwa-mem2 index ")

    cmd = build_map_sort_cmd("/w/contigs.fasta", "/w/r1.fq", "/w/r2.fq",
                             "/w/out.bam", threads=8)
    assert "bwa-mem2 mem -t 8" in cmd
    assert "| samtools sort -@ 8 -o" in cmd          # piped into sort
    assert cmd.rstrip().endswith("-")                # read SAM from stdin

    dep = build_depth_cmd("/w/out.bam", "/w/d.tsv")
    assert dep.startswith("samtools depth -a ")
    assert " > " in dep                              # redirect to file


def test_mapper_available_gated_on_tools(monkeypatch):
    import phageflow.bench.mapreads as m
    monkeypatch.setattr(m, "check_tool", lambda n: True)
    assert m.mapper_available() == "bwa-mem2"
    monkeypatch.setattr(m, "check_tool", lambda n: n != "samtools")
    assert m.mapper_available() is None
    monkeypatch.setattr(m, "check_tool", lambda n: n != "bwa-mem2")
    assert m.mapper_available() is None


def test_aggregate_depth_mean_variance_breadth(tmp_path):
    # Contig A: flat depth 10 over 4 bp → var 0, covered 4.
    # Contig B: 0,0,20,20 → mean 10, var 100, covered 2.
    d = tmp_path / "d.tsv"
    d.write_text("A\t1\t10\nA\t2\t10\nA\t3\t10\nA\t4\t10\n"
                 "B\t1\t0\nB\t2\t0\nB\t3\t20\nB\t4\t20\n")
    acc = _aggregate_depth(d)
    assert acc["A"]["n"] == 4 and acc["A"]["sum"] == 40 and acc["A"]["covered"] == 4
    assert acc["B"]["covered"] == 2 and acc["B"]["sum"] == 40


def test_coverage_tsv_from_bam_is_coverm_parseable(tmp_path, monkeypatch):
    import phageflow.bench.mapreads as m

    # Stand in for `samtools depth -a BAM > TSV`: write a known per-base table.
    def fake_depth(cmd, log_file=None, check=True, cwd=None):
        out = cmd.split(" > ", 1)[1].strip().strip("'")
        with open(out, "w") as fh:
            fh.write("A\t1\t30\nA\t2\t30\nA\t3\t30\nA\t4\t30\n"   # even → CV 0
                     "B\t1\t0\nB\t2\t0\nB\t3\t0\nB\t4\t40\n")      # spiky → CV > 1
        from types import SimpleNamespace
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(m, "run_pipeline", fake_depth)
    lengths = {"A": 4, "B": 4}
    tsv = coverage_tsv_from_bam(tmp_path / "x.bam", lengths,
                                tmp_path / "cov.tsv", threads=1)
    assert tsv is not None and tsv.exists()
    header = tsv.read_text().splitlines()[0].split("\t")
    assert header == ["Contig", "Mean", "Trimmed Mean", "Covered Bases", "Variance"]

    # The CoverM parser reads it and derives the CV the coverage signal uses.
    metrics = {row["contig"]: row for row in _parse_coverage(tsv, lengths=lengths)}
    assert metrics["A"]["cv"] == 0.0                 # uniform depth
    assert metrics["B"]["cv"] > 1.0                  # highly uneven
    assert metrics["A"]["breadth"] == 1.0


def test_fragment_mode_reports_mapper_none(tmp_path):
    from types import SimpleNamespace
    cfg = SimpleNamespace(results=lambda step: tmp_path / step, threads=2, memory_gb=8)
    specs = [TruthGenome("g", 3000, "circular", "DTR", dtr_len=200)]
    report = run_benchmark(cfg, specs, mode="fragment",
                           out_dir=tmp_path / "b", seed=1)
    assert report["mapper"] == "none"                # no mapping without assembly


# ── Low-coverage k-fallback + interpretable score report ──────────────────────

import importlib                                                    # noqa: E402
from pathlib import Path as _Path                                   # noqa: E402

# The package re-exports the ``assemble`` *function*, which shadows the
# submodule attribute; import the module object explicitly for monkeypatching.
_asm = importlib.import_module("phageflow.bench.assemble")


def test_k_attempts_ladder():
    assert _asm._k_attempts(None) == [None, "21,33", "21"]
    assert _asm._k_attempts("55") == ["55"]            # explicit k: no fallback


def test_assemble_retries_with_smaller_k_on_failure(tmp_path, monkeypatch):
    calls = []

    def fake_run(cmd, log_file=None, check=False, **kw):
        calls.append(list(cmd))
        from types import SimpleNamespace
        if "-k" not in cmd:                            # auto-k attempt → exit 64
            return SimpleNamespace(returncode=64)      # (check=False: no raise)
        out = _Path(cmd[cmd.index("-o") + 1])          # reduced-k attempt → ok
        (out / "contigs.fasta").write_text(">c\nACGTACGT\n")
        (out / "assembly_graph.gfa").write_text("H\tVN:Z:1.0\n")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(_asm, "run_silent", fake_run)
    res = _asm.assemble(tmp_path / "r1.fq", tmp_path / "r2.fq",
                        tmp_path / "asm", threads=1, memory_gb=4)
    assert res is not None
    contigs, gfa = res
    assert contigs.exists() and gfa is not None
    assert len(calls) == 2                             # auto failed, "21,33" ok
    assert "-k" in calls[1] and "21,33" in calls[1]


def test_assemble_gives_up_after_all_k_fail(tmp_path, monkeypatch):
    from types import SimpleNamespace
    # every attempt exits non-zero (check=False → returned, not raised)
    monkeypatch.setattr(_asm, "run_silent",
                        lambda *a, **k: SimpleNamespace(returncode=64))
    assert _asm.assemble(tmp_path / "r1.fq", tmp_path / "r2.fq",
                         tmp_path / "asm") is None


def test_assemble_tolerates_run_silent_raising(tmp_path, monkeypatch):
    # a raised exception (e.g. the binary missing) is treated as a failed attempt
    monkeypatch.setattr(_asm, "run_silent",
                        lambda *a, **k: (_ for _ in ()).throw(RuntimeError("x")))
    assert _asm.assemble(tmp_path / "r1.fq", tmp_path / "r2.fq",
                         tmp_path / "asm") is None


def test_scores_tsv_has_signal_columns(tmp_path):
    from types import SimpleNamespace
    cfg = SimpleNamespace(results=lambda step: tmp_path / step, threads=2, memory_gb=8)
    specs = [TruthGenome("g", 3000, "circular", "DTR", dtr_len=200)]
    run_benchmark(cfg, specs, mode="fragment", out_dir=tmp_path / "b", seed=1)
    header = (tmp_path / "b" / "benchmark_scores.tsv").read_text().splitlines()[0]
    cols = header.split("\t")
    for c in ("terminal_repeat", "graph_circular", "has_terminus",
              "coverage_cv", "n_signals", "signals"):
        assert c in cols, c


# ── Expanded panel + seed replicates ──────────────────────────────────────────

from phageflow.bench import default_panel                           # noqa: E402


def test_default_panel_spans_the_signal_axes():
    panel = default_panel()
    assert len(panel) >= 10
    topos = {g.topology for g in panel}
    packs = {g.packaging for g in panel}
    assert topos == {"circular", "linear"}
    assert {"DTR", "cos", "pac", "none"} <= packs
    # Circular genomes with NO terminal repeat: graph-circularity must stand alone.
    assert any(g.topology == "circular" and g.packaging == "none" for g in panel)
    lengths = sorted(g.length for g in panel)
    assert lengths[0] <= 6000 and lengths[-1] >= 50000   # a real size range
    assert len({g.id for g in panel}) == len(panel)      # unique ids


def test_run_benchmark_replicates_pool_and_tag_seed(tmp_path):
    from types import SimpleNamespace
    cfg = SimpleNamespace(results=lambda step: tmp_path / step, threads=2, memory_gb=8)
    specs = [
        TruthGenome("dtr", 3000, "circular", "DTR", dtr_len=200),
        TruthGenome("plain", 3000, "linear", "none"),
    ]
    one = run_benchmark(cfg, specs, mode="fragment", out_dir=tmp_path / "b1",
                        seed=0, replicates=1)
    three = run_benchmark(cfg, specs, mode="fragment", out_dir=tmp_path / "b3",
                          seed=0, replicates=3)
    assert one["n_seeds"] == 1 and three["n_seeds"] == 3
    assert three["n"] == 3 * one["n"]                    # pooled over seeds
    assert three["n_positive"] == 3 * one["n_positive"]

    lines = (tmp_path / "b3" / "benchmark_scores.tsv").read_text().splitlines()
    assert lines[0].split("\t")[0] == "seed"             # seed is the first column
    seeds = {ln.split("\t")[0] for ln in lines[1:]}
    assert seeds == {"0", "1", "2"}                      # every replicate recorded


# ── Clean per-level calibration curve ─────────────────────────────────────────

from phageflow.bench.metrics import calibration_curve                # noqa: E402


def test_calibration_curve_groups_and_monotonises():
    # 10 frags at raw 0.30 (1 complete), 4 at 0.51 (2 complete), 3 at 0.9 (all).
    probs = [0.30] * 10 + [0.51] * 4 + [0.90] * 3
    labels = [1] + [0] * 9 + [1, 1, 0, 0] + [1, 1, 1]
    curve = calibration_curve(probs, labels)
    by_raw = {x: (n, npos, cal) for x, n, npos, cal in curve}
    assert by_raw[0.30] == (10, 1, pytest.approx(0.1))      # 1/10
    assert by_raw[0.51] == (4, 2, pytest.approx(0.5))       # 2/4
    assert by_raw[0.90] == (3, 3, pytest.approx(1.0))       # 3/3
    cals = [cal for _, _, _, cal in curve]
    assert cals == sorted(cals)                             # monotone


def test_calibration_curve_pools_violators():
    # A higher raw level with a LOWER observed rate must be pooled up (monotone).
    probs = [0.3, 0.3, 0.6, 0.6]
    labels = [1, 1, 0, 0]                                   # 0.3->1.0, 0.6->0.0
    curve = calibration_curve(probs, labels)
    cals = {x: cal for x, _, _, cal in curve}
    assert cals[0.3] == cals[0.6]                           # pooled to one value
    assert cals[0.3] == pytest.approx(0.5)                  # (2+0)/(2+2)


# ── Benchmark figures ─────────────────────────────────────────────────────────

from phageflow.bench.figures import _roc, render_figures            # noqa: E402


def test_roc_auc_perfect_and_separation():
    # Perfectly separable: all positives score above all negatives → AUROC 1.
    scores = [0.9, 0.8, 0.2, 0.1]
    truth = [1, 1, 0, 0]
    fpr, tpr, auc = _roc(scores, truth)
    assert auc == pytest.approx(1.0)
    assert fpr[0] == 0.0 and tpr[-1] == 1.0


def test_render_figures_writes_pngs(tmp_path):
    # Minimal report dir: a scores TSV + a calibration curve TSV.
    rep = tmp_path / "rescue"
    rep.mkdir()
    rows = [
        "seed\tcontig\tsource\tcoverage\tlength\tcompleteness_truth\ttruth_complete"
        "\tconfidence\tcalibrated_confidence\tcompleteness_class\tterminal_repeat"
        "\tgraph_circular\thas_terminus\tcoverage_cv\tn_signals\tsignals",
    ]
    # A spread of completes (high) and incompletes (low) across seeds.
    data = [(1, 0.9779, 1.0), (1, 0.895, 1.0), (1, 0.51, 0.4138),
            (0, 0.30, 0.0244), (0, 0.30, 0.0244), (0, 0.51, 0.4138)]
    for i, (t, raw, cal) in enumerate(data * 3):
        rows.append(f"{i%3}\tN{i}\tg\t30\t5000\t{t}.0\t{t}\t{raw}\t{cal}"
                    f"\tcomplete\tDTR\t1\t0\t0.1\t3\tx")
    (rep / "benchmark_scores.tsv").write_text("\n".join(rows) + "\n")
    (rep / "benchmark_calibration_curve.tsv").write_text(
        "raw_confidence\tn\tn_positive\tcalibrated\n"
        "0.3\t6\t0\t0.0244\n0.51\t6\t3\t0.4138\n0.895\t3\t3\t1.0\n")

    figs = render_figures(rep)
    names = {p.name for p in figs}
    assert "fig_reliability.png" in names
    assert "fig_roc.png" in names
    assert "fig_confidence_by_class.png" in names
    assert "fig_calibration_curve.png" in names
    for p in figs:
        assert p.exists() and p.stat().st_size > 0      # non-empty PNG
