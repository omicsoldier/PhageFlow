"""Runner orchestration tests with all modules stubbed out."""
import sys
import types
from pathlib import Path

import pytest

from phageflow.modules import runner
from phageflow.utils import status
from phageflow.utils.config import Config


@pytest.fixture
def cfg(tmp_path: Path) -> Config:
    c = Config(workdir=tmp_path)
    c.set_output_dir(tmp_path / "results")
    c.set_reports_dir(tmp_path / "reports")
    return c


def _stub(monkeypatch, name: str, fn) -> None:
    mod = types.ModuleType(f"phageflow.modules.{name}")
    mod.run = fn
    # Module 14 is invoked for both run() and its batch summary; stub both so the
    # runner's `from ... import print_batch_summary, run` resolves.
    if name == "therapeutic":
        mod.print_batch_summary = lambda *a, **kw: None
    monkeypatch.setitem(sys.modules, f"phageflow.modules.{name}", mod)


def _install_stubs(monkeypatch, tmp_path: Path, fail_on: str | None = None):
    calls: list[tuple[str, str]] = []

    def make(module, ret):
        def fn(cfg, sample_id, **kw):
            calls.append((module, sample_id))
            if module == fail_on:
                raise RuntimeError(f"{module} boom")
            return ret(sample_id, kw)
        return fn

    def touch(p: Path) -> Path:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("x")
        return p

    def ann_ready(sid, kw):
        d = tmp_path / "ann" / sid
        touch(d / "Phage_candidate_001.fasta")
        return d, tmp_path / "drafts"

    _stub(monkeypatch, "qc", make("qc", lambda s, kw: (touch(tmp_path / f"{s}_qc1"), touch(tmp_path / f"{s}_qc2"))))
    _stub(monkeypatch, "host_removal", make(
        "host-removal", lambda s, kw: (touch(tmp_path / f"{s}_h1"), touch(tmp_path / f"{s}_h2"), tmp_path / "none")))
    _stub(monkeypatch, "assembly", make("assembly", lambda s, kw: touch(tmp_path / f"{s}_contigs.fasta")))
    _stub(monkeypatch, "coverage", make("coverage", lambda s, kw: None))
    _stub(monkeypatch, "rescue_signals", make("rescue", lambda s, kw: tmp_path / f"{s}_rescue.tsv"))
    _stub(monkeypatch, "viral_id", make("viral-id", lambda s, kw: (touch(tmp_path / f"{s}_virus.fna"), None)))
    _stub(monkeypatch, "quality", make("quality", ann_ready))
    _stub(monkeypatch, "annotate", make("annotate", lambda s, kw: None))
    _stub(monkeypatch, "resistance", make("resistance", lambda s, kw: None))
    _stub(monkeypatch, "lifestyle", make("lifestyle", lambda s, kw: None))
    _stub(monkeypatch, "taxonomy", make("taxonomy", lambda s, kw: None))
    _stub(monkeypatch, "counterdefense", make("counterdefense", lambda s, kw: None))
    _stub(monkeypatch, "rbp", make("rbp", lambda s, kw: None))
    _stub(monkeypatch, "therapeutic", make("therapeutic", lambda s, kw: None))
    _stub(monkeypatch, "compare", make("compare", lambda s, kw: None))
    _stub(monkeypatch, "host_prediction", make("host-prediction", lambda s, kw: None))
    return calls


def test_full_run_records_status(cfg, tmp_path, monkeypatch):
    calls = _install_stubs(monkeypatch, tmp_path)
    pairs = [(tmp_path / "A_R1.fastq.gz", tmp_path / "A_R2.fastq.gz")]
    res = runner.run(cfg, pairs)
    assert res == {"A": "ok"}
    assert [m for m, _ in calls] == runner._MODULE_ORDER
    rows = {r["module"]: r["status"] for r in status.get_all(cfg.reports_dir)}
    assert rows == {m: "completed" for m in runner._MODULE_ORDER}


def test_failure_isolated_per_sample(cfg, tmp_path, monkeypatch):
    _install_stubs(monkeypatch, tmp_path, fail_on="assembly")
    pairs = [
        (tmp_path / "A_R1.fastq.gz", tmp_path / "A_R2.fastq.gz"),
        (tmp_path / "B_R1.fastq.gz", tmp_path / "B_R2.fastq.gz"),
    ]
    res = runner.run(cfg, pairs)
    assert set(res) == {"A", "B"}
    assert all(v.startswith("failed") for v in res.values())
    rows = [(r["sample_id"], r["module"], r["status"]) for r in status.get_all(cfg.reports_dir)]
    assert ("A", "assembly", "failed") in rows and ("B", "assembly", "failed") in rows


def test_system_exit_does_not_abort_other_samples(cfg, tmp_path, monkeypatch):
    _install_stubs(monkeypatch, tmp_path)

    def exits(cfg, sample_id, **kw):
        if sample_id == "A":
            sys.exit(1)  # e.g. require_tools() with a missing binary
        return tmp_path / "x1", tmp_path / "x2"

    _stub(monkeypatch, "qc", exits)
    pairs = [
        (tmp_path / "A_R1.fastq.gz", tmp_path / "A_R2.fastq.gz"),
        (tmp_path / "B_R1.fastq.gz", tmp_path / "B_R2.fastq.gz"),
    ]
    res = runner.run(cfg, pairs)
    assert res["A"].startswith("failed")
    assert "B" in res


def test_coverage_failure_is_non_fatal(cfg, tmp_path, monkeypatch):
    _install_stubs(monkeypatch, tmp_path, fail_on="coverage")
    res = runner.run(cfg, [(tmp_path / "A_R1.fastq.gz", tmp_path / "A_R2.fastq.gz")])
    assert res == {"A": "ok"}
    rows = {r["module"]: r["status"] for r in status.get_all(cfg.reports_dir)}
    assert rows["coverage"] == "failed"
    assert rows["resistance"] == "completed"


def test_duplicate_sample_ids_rejected(cfg, tmp_path):
    pairs = [
        (tmp_path / "a" / "S_R1.fastq.gz", tmp_path / "a" / "S_R2.fastq.gz"),
        (tmp_path / "b" / "S_R1.fastq.gz", tmp_path / "b" / "S_R2.fastq.gz"),
    ]
    with pytest.raises(ValueError, match="same sample ID"):
        runner.run(cfg, pairs)


def test_resume_missing_input_fails_clearly(cfg, tmp_path, monkeypatch):
    _install_stubs(monkeypatch, tmp_path)
    res = runner.run(cfg, [(tmp_path / "A_R1.fastq.gz", tmp_path / "A_R2.fastq.gz")],
                     from_module="viral-id")
    assert res["A"].startswith("failed") and "Resume input" in res["A"]


def test_fmt_dur_formats_human_durations():
    assert runner._fmt_dur(0) == "0s"
    assert runner._fmt_dur(45) == "45s"
    assert runner._fmt_dur(59.9) == "59s"
    assert runner._fmt_dur(60) == "1m"
    assert runner._fmt_dur(12 * 60) == "12m"
    assert runner._fmt_dur(3600) == "1h00m"
    assert runner._fmt_dur(3600 + 23 * 60) == "1h23m"


class _CfgStub:
    """Minimal cfg for _resolve_annotate_jobs (threads + annotate.jobs)."""
    def __init__(self, threads, jobs):
        self.threads = threads
        self.annotate = types.SimpleNamespace(jobs=jobs)


def test_resolve_annotate_jobs_auto_scales_and_caps():
    # auto: one job per ~6 threads, capped at 3; per_job splits the budget.
    assert runner._resolve_annotate_jobs(_CfgStub(21, "auto"), 9) == (3, 7)
    assert runner._resolve_annotate_jobs(_CfgStub(12, "auto"), 9) == (2, 6)
    assert runner._resolve_annotate_jobs(_CfgStub(4,  "auto"), 9) == (1, 4)
    # cap at 3 even with a large budget
    jobs, _ = runner._resolve_annotate_jobs(_CfgStub(64, "auto"), 9)
    assert jobs == 3


def test_resolve_annotate_jobs_respects_candidate_count():
    # never spin up more workers than candidates
    assert runner._resolve_annotate_jobs(_CfgStub(21, "auto"), 1) == (1, 21)
    assert runner._resolve_annotate_jobs(_CfgStub(21, "auto"), 2)[0] == 2


def test_resolve_annotate_jobs_explicit_and_serial():
    assert runner._resolve_annotate_jobs(_CfgStub(20, "2"), 9) == (2, 10)
    assert runner._resolve_annotate_jobs(_CfgStub(20, "1"), 9) == (1, 20)
    # a garbage value falls back to serial rather than raising
    assert runner._resolve_annotate_jobs(_CfgStub(20, "weird"), 9) == (1, 20)


def _stub_three_candidates(monkeypatch, tmp_path):
    def three(cfg, sample_id, **kw):
        d = tmp_path / "ann3" / sample_id
        d.mkdir(parents=True, exist_ok=True)
        for i in (1, 2, 3):
            (d / f"{sample_id}_{i:03d}.fasta").write_text("x")
        return d, tmp_path / "drafts"
    _stub(monkeypatch, "quality", three)


def test_annotation_parallel_path_runs_all_candidates(cfg, tmp_path, monkeypatch):
    _install_stubs(monkeypatch, tmp_path)
    _stub_three_candidates(monkeypatch, tmp_path)

    annotated: list[str] = []
    _stub(monkeypatch, "annotate",
          lambda c, sample_id, **kw: annotated.append(Path(kw["genome"]).stem))

    cfg.annotate.jobs = "3"   # force the concurrent path
    res = runner.run(cfg, [(tmp_path / "A_R1.fastq.gz", tmp_path / "A_R2.fastq.gz")])
    assert res == {"A": "ok"}
    # every candidate annotated exactly once, regardless of completion order
    assert sorted(annotated) == ["A_001", "A_002", "A_003"]


def test_run_rejects_invalid_mode(cfg):
    with pytest.raises(ValueError):
        runner.run(cfg, [], mode="bogus")


def test_metagenome_mode_sets_genomad_composition(cfg, tmp_path, monkeypatch):
    _install_stubs(monkeypatch, tmp_path)
    assert cfg.genomad.composition == "auto"
    runner.run(cfg, [(tmp_path / "A_R1.fastq.gz", tmp_path / "A_R2.fastq.gz")],
               mode="metagenome")
    assert cfg.genomad.composition == "metagenome"


def test_isolate_mode_keeps_genomad_auto(cfg, tmp_path, monkeypatch):
    _install_stubs(monkeypatch, tmp_path)
    runner.run(cfg, [(tmp_path / "A_R1.fastq.gz", tmp_path / "A_R2.fastq.gz")],
               mode="isolate")
    assert cfg.genomad.composition == "auto"


def test_parse_tiers():
    assert runner.parse_tiers(None) is None
    assert runner.parse_tiers("") is None
    assert runner.parse_tiers("all") is None
    assert runner.parse_tiers("complete") == {"complete"}
    assert runner.parse_tiers("complete,hq") == {"complete", "high-quality"}
    assert runner.parse_tiers("mq, large , bin") == {
        "medium-quality", "large-nd", "bin-rescue"}
    with pytest.raises(ValueError):
        runner.parse_tiers("bogus")


def test_run_tier_filter_restricts_downstream(cfg, tmp_path, monkeypatch):
    _install_stubs(monkeypatch, tmp_path)
    _stub_three_candidates(monkeypatch, tmp_path)
    rm = cfg.reports("06_quality") / "A" / "rename_map.tsv"
    rm.parent.mkdir(parents=True, exist_ok=True)
    rm.write_text("candidate_id\ttier\n"
                  "A_001\tcomplete\nA_002\thigh-quality\nA_003\tmedium-quality\n")

    annotated: list[str] = []
    _stub(monkeypatch, "annotate",
          lambda c, sample_id, **kw: annotated.append(Path(kw["genome"]).stem))

    runner.run(cfg, [(tmp_path / "A_R1.fastq.gz", tmp_path / "A_R2.fastq.gz")],
               tiers={"complete", "high-quality"})
    # only complete + HQ candidates annotated; the medium-quality one is skipped
    assert sorted(annotated) == ["A_001", "A_002"]


def test_annotation_parallel_isolates_one_failure(cfg, tmp_path, monkeypatch):
    _install_stubs(monkeypatch, tmp_path)
    _stub_three_candidates(monkeypatch, tmp_path)

    def ann(c, sample_id, **kw):
        if Path(kw["genome"]).stem.endswith("002"):
            raise RuntimeError("boom 002")
    _stub(monkeypatch, "annotate", ann)

    cfg.annotate.jobs = "3"
    res = runner.run(cfg, [(tmp_path / "A_R1.fastq.gz", tmp_path / "A_R2.fastq.gz")])
    # one candidate failed, but the sample still completes and the rest annotate
    assert res == {"A": "ok"}
    notes = [r.get("notes") or "" for r in status.get_all(cfg.reports_dir)
             if r["module"] == "annotate"]
    assert any("A_002" in n for n in notes)
    assert runner._fmt_dur(-5) == "0s"        # never negative
