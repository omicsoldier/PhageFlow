"""Tests for Pharokka invocation resilience in Module 07 (annotate)."""
from pathlib import Path
from types import SimpleNamespace

from phageflow.modules import annotate
from phageflow.utils.config import Config


def _done(returncode: int = 0) -> SimpleNamespace:
    """Minimal stand-in for subprocess.CompletedProcess."""
    return SimpleNamespace(returncode=returncode)


def _cfg(tmp_path: Path) -> Config:
    db = tmp_path / "pharokka_db"
    db.mkdir()
    cfg = Config(workdir=tmp_path)
    cfg.databases.pharokka = db
    return cfg


def test_pharokka_retries_without_dnaapler_on_failure(tmp_path, monkeypatch):
    """dnaapler fails to reorient genome fragments (no terminase anchor) and
    aborts Pharokka. The single-contig path must retry once WITHOUT --dnaapler
    rather than lose the whole annotation."""
    genome = tmp_path / "s_001.fasta"
    genome.write_text(">s_001\nACGTACGT\n")
    pharokka_dir = tmp_path / "pharokka"; pharokka_dir.mkdir()
    rpt = tmp_path / "rpt"; rpt.mkdir()

    calls = []

    def fake_run_silent(cmd, log_file=None, check=True, **_):
        calls.append(list(cmd))
        # dnaapler probe exits non-zero (no terminase); plain run succeeds.
        return _done(1 if "--dnaapler" in cmd else 0)

    monkeypatch.setattr(annotate, "run_silent", fake_run_silent)

    annotate._run_pharokka(_cfg(tmp_path), "s_001", genome, pharokka_dir,
                           pharokka_dir / "s_001.gbk", 1, rpt, force=False)

    assert len(calls) == 2, "must attempt with --dnaapler, then retry without it"
    assert "--dnaapler" in calls[0]
    assert "--dnaapler" not in calls[1]


def test_pharokka_single_success_no_retry(tmp_path, monkeypatch):
    """When --dnaapler succeeds, Pharokka runs exactly once."""
    genome = tmp_path / "s_001.fasta"
    genome.write_text(">s_001\nACGTACGT\n")
    pharokka_dir = tmp_path / "pharokka"; pharokka_dir.mkdir()
    rpt = tmp_path / "rpt"; rpt.mkdir()

    calls = []

    def fake_run_silent(cmd, log_file=None, check=True, **_):
        calls.append(list(cmd))
        return _done(0)

    monkeypatch.setattr(annotate, "run_silent", fake_run_silent)

    annotate._run_pharokka(_cfg(tmp_path), "s_001", genome, pharokka_dir,
                           pharokka_dir / "s_001.gbk", 1, rpt, force=False)

    assert len(calls) == 1
    assert "--dnaapler" in calls[0]


def test_pharokka_meta_mode_no_dnaapler(tmp_path, monkeypatch):
    """Multi-contig (meta) mode never adds --dnaapler and runs once."""
    genome = tmp_path / "s_001.fasta"
    genome.write_text(">c1\nACGT\n>c2\nTTTT\n")
    pharokka_dir = tmp_path / "pharokka"; pharokka_dir.mkdir()
    rpt = tmp_path / "rpt"; rpt.mkdir()

    calls = []

    def fake_run_silent(cmd, log_file=None, check=True, **_):
        calls.append(list(cmd))
        return _done(0)

    monkeypatch.setattr(annotate, "run_silent", fake_run_silent)

    annotate._run_pharokka(_cfg(tmp_path), "s_001", genome, pharokka_dir,
                           pharokka_dir / "s_001.gbk", 2, rpt, force=False)

    assert len(calls) == 1
    assert "--dnaapler" not in calls[0]
    assert "-m" in calls[0] and "--meta_hmm" in calls[0]


def test_pharokka_threads_override(tmp_path, monkeypatch):
    """The parallel driver passes a per-job thread share; _run_pharokka must use
    it for --threads instead of the full cfg.threads budget."""
    genome = tmp_path / "s_001.fasta"
    genome.write_text(">s_001\nACGTACGT\n")
    pharokka_dir = tmp_path / "pharokka"; pharokka_dir.mkdir()
    rpt = tmp_path / "rpt"; rpt.mkdir()

    calls = []
    monkeypatch.setattr(annotate, "run_silent",
                        lambda cmd, **_: calls.append(list(cmd)) or _done(0))

    cfg = _cfg(tmp_path)
    cfg.threads = 20
    annotate._run_pharokka(cfg, "s_001", genome, pharokka_dir,
                           pharokka_dir / "s_001.gbk", 1, rpt,
                           force=False, threads=5)

    cmd = calls[0]
    assert cmd[cmd.index("--threads") + 1] == "5"   # per-job share, not 20


def test_single_contig_plot_falls_back_to_linear_on_failure(tmp_path, monkeypatch):
    """pharokka_plotter.py crashes on genomes it cannot draw a circular map for
    (e.g. np.quantile over an empty gene-length list). The single-contig path
    must fall back to the linear renderer so the candidate still gets a plot."""
    genome = tmp_path / "s_001.fasta"; genome.write_text(">s_001\nACGT\n")
    gbk = tmp_path / "s_001.gbk"; gbk.write_text("LOCUS x\n")
    pdir = tmp_path / "pharokka"; pdir.mkdir()
    plots = tmp_path / "plots"; plots.mkdir()
    rpt = tmp_path / "rpt"; rpt.mkdir()

    # circular plotter "fails" (produces no PNG) → returns False
    monkeypatch.setattr(annotate, "_run_pharokka_plot_single",
                        lambda *a, **kw: False)
    called = {"linear": 0}

    def _fake_linear(candidate_id, gbk_, plots_dir, log_dir, n_ctg):
        called["linear"] += 1

    monkeypatch.setattr(annotate, "_run_pygenomeviz_multi", _fake_linear)
    annotate._run_plots("s_001", genome, gbk, pdir, plots, rpt, n_ctg=1, force=False)
    assert called["linear"] == 1          # fallback fired for a single contig


def test_single_contig_plot_no_fallback_on_success(tmp_path, monkeypatch):
    genome = tmp_path / "s_001.fasta"; genome.write_text(">s_001\nACGT\n")
    gbk = tmp_path / "s_001.gbk"; gbk.write_text("LOCUS x\n")
    pdir = tmp_path / "pharokka"; pdir.mkdir()
    plots = tmp_path / "plots"; plots.mkdir()
    rpt = tmp_path / "rpt"; rpt.mkdir()

    monkeypatch.setattr(annotate, "_run_pharokka_plot_single",
                        lambda *a, **kw: True)
    called = {"linear": 0}
    monkeypatch.setattr(annotate, "_run_pygenomeviz_multi",
                        lambda *a, **kw: called.__setitem__("linear", 1))
    annotate._run_plots("s_001", genome, gbk, pdir, plots, rpt, n_ctg=1, force=False)
    assert called["linear"] == 0          # circular succeeded → no fallback


def test_summary_tsv_concurrent_writes_keep_all_rows(tmp_path):
    """The aggregate annotation_summary.tsv is read-modify-written per candidate;
    under the module lock, concurrent writers must not drop each other's rows."""
    import threading

    path = tmp_path / "annotation_summary.tsv"
    tier1 = {"total_cds": 10, "annotated": 7, "pct_annotated": "70%",
             "n_trna": 0, "n_tmrna": 0, "n_crispr": 0}
    n = 24

    def write(i: int) -> None:
        g = tmp_path / f"s_{i:03d}.fasta"
        g.write_text(">c\nACGTACGTACGT\n")
        with annotate._SUMMARY_TSV_LOCK:
            annotate._save_summary_tsv(f"s_{i:03d}", "s", g, tier1, path)

    threads = [threading.Thread(target=write, args=(i,)) for i in range(n)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    lines = path.read_text().splitlines()
    assert len(lines) == n + 1        # header + one row per candidate, none lost
    ids = {ln.split("\t")[0] for ln in lines[1:]}
    assert ids == {f"s_{i:03d}" for i in range(n)}
