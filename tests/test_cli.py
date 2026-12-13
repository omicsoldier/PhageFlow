"""Tests for CLI helpers: sample-ID inference, read-pair discovery, commands."""
from pathlib import Path

import pytest
from click.testing import CliRunner

from phageflow import __version__
from phageflow.cli import (
    _find_read_pairs,
    _load,
    _infer_sample_id,
    _infer_sample_id_from_fasta,
    _r2_name_for,
    _sample_id_from_genome_path,
    cli,
)


@pytest.mark.parametrize("r1, expected", [
    ("sampleA_R1_001.fastq.gz", "sampleA"),
    ("sampleA_R1.fastq.gz", "sampleA"),
    ("sampleA_1.fastq.gz", "sampleA"),
    ("sampleA_1.fq.gz", "sampleA"),
    ("SRR22410879_R1.fastq.gz", "SRR22410879"),
    ("weird.fastq", "weird"),
])
def test_infer_sample_id(r1, expected):
    assert _infer_sample_id(r1) == expected


@pytest.mark.parametrize("fasta, expected", [
    ("SRR22410879_contigs.fasta", "SRR22410879"),
    ("SRR22410879_contigs.fasta_virus.fna", "SRR22410879"),
    ("SRR22410879_virus.fna", "SRR22410879"),
    ("sample_contigs.fa", "sample"),
])
def test_infer_sample_id_from_fasta(fasta, expected):
    assert _infer_sample_id_from_fasta(fasta) == expected


@pytest.mark.parametrize("r1, r2", [
    # The "R1" inside an SRA accession must not be rewritten.
    ("SRR1234_R1.fastq.gz", "SRR1234_R2.fastq.gz"),
    ("ERR1001_R1.fq.gz", "ERR1001_R2.fq.gz"),
    ("S1_L001_R1_001.fastq.gz", "S1_L001_R2_001.fastq.gz"),
    ("sample_1.fastq.gz", "sample_2.fastq.gz"),
    ("lib10_R1.fastq", "lib10_R2.fastq"),
    ("lane_1_R1.fastq", "lane_1_R2.fastq"),
    ("x.read1.fastq", "x.read2.fastq"),
])
def test_r2_name_for(r1, r2):
    assert _r2_name_for(r1) == r2


@pytest.mark.parametrize("name", [
    "sample_R2.fastq.gz", "sample_2.fastq.gz", "lane_1_R2.fastq",
    "sample.fastq.gz", "notes.txt",
])
def test_r2_name_for_non_r1(name):
    assert _r2_name_for(name) is None


def test_find_read_pairs(tmp_path: Path):
    for name in ("SRR1234_R1.fastq.gz", "SRR1234_R2.fastq.gz",
                 "B_1.fq.gz", "B_2.fq.gz", "orphan_R1.fastq.gz", "README.md"):
        (tmp_path / name).write_text("x")
    pairs = _find_read_pairs(tmp_path)
    names = sorted((a.name, b.name) for a, b in pairs)
    assert names == [
        ("B_1.fq.gz", "B_2.fq.gz"),
        ("SRR1234_R1.fastq.gz", "SRR1234_R2.fastq.gz"),
    ]


def test_sample_id_from_genome_path(tmp_path: Path):
    g = tmp_path / "SRR1" / "annotation_ready" / "phages" / "Phage_candidate_001.fasta"
    assert _sample_id_from_genome_path(str(g)) == "SRR1"
    assert _sample_id_from_genome_path(str(tmp_path / "x.fasta")) == "x"


def test_version_and_help():
    runner = CliRunner()
    res = runner.invoke(cli, ["--version"])
    assert res.exit_code == 0 and __version__ in res.output
    res = runner.invoke(cli, ["--help"])
    assert res.exit_code == 0
    # Commands whose modules do not exist must not be exposed.
    assert "safety" not in res.output.split("Commands:")[-1]


def test_run_from_module_choices_match_runner():
    from phageflow.modules.runner import _MODULE_ORDER
    run_cmd = cli.commands["run"]
    opt = next(p for p in run_cmd.params if p.name == "from_module")
    assert list(opt.type.choices) == _MODULE_ORDER


def test_output_dir_required_without_project(tmp_path: Path):
    r1 = tmp_path / "s_R1.fastq"; r1.write_text("@a\nA\n+\nI\n")
    r2 = tmp_path / "s_R2.fastq"; r2.write_text("@a\nA\n+\nI\n")
    res = CliRunner().invoke(cli, ["qc", "--r1", str(r1), "--r2", str(r2)])
    assert res.exit_code == 1


def test_init_and_status(tmp_path: Path):
    runner = CliRunner()
    proj = tmp_path / "proj"
    res = runner.invoke(cli, ["init", str(proj)])
    assert res.exit_code == 0
    assert (proj / "config" / "config.yaml").exists()
    for sub in ("raw", "work", "reports"):
        assert (proj / sub).is_dir()
    res = runner.invoke(cli, ["status", "--project", str(proj)])
    assert res.exit_code == 0


def test_load_output_dir_no_double_nest(tmp_path: Path):
    """--output-dir resolves to <base>/{work,reports,final}, never work/work."""
    base = tmp_path / "ds" / "uisek04"
    for given in (base, base / "work", base / "results"):
        cfg = _load(config="___missing___.yaml", workdir=str(tmp_path),
                    output_dir=str(given))
        assert cfg.results_dir == base / "work"
        assert cfg.reports_dir == base / "reports"
        assert cfg.final_dir == base / "final"


@pytest.mark.parametrize("command", [
    "lifestyle", "taxonomy", "counterdefense", "rbp", "therapeutic",
])
def test_per_candidate_commands_share_genome_contract(command):
    """The five characterization commands are built from candidate_genome_options:
    each must expose --genome/--sample-id and require --genome."""
    runner = CliRunner()
    h = runner.invoke(cli, [command, "--help"])
    assert h.exit_code == 0
    assert "--genome" in h.output and "--sample-id" in h.output
    # --genome is required: invoking without it is a usage error (exit 2)
    missing = runner.invoke(cli, [command, "-o", "/tmp/phageflow_x"])
    assert missing.exit_code == 2
    assert "--genome" in missing.output


def test_resistance_requires_exactly_one_target(tmp_path: Path):
    """resistance accepts --genome (like the other per-candidate modules) or the
    legacy --candidate-id, but exactly one: neither and both are errors."""
    runner = CliRunner()
    g = tmp_path / "SAMPLE_candidate_001.fasta"
    g.write_text(">c\nACGT\n")

    # help advertises both options
    h = runner.invoke(cli, ["resistance", "--help"])
    assert h.exit_code == 0
    assert "--genome" in h.output and "--candidate-id" in h.output

    # neither target -> error
    neither = runner.invoke(cli, ["resistance", "-o", str(tmp_path / "o")])
    assert neither.exit_code == 1 and "exactly one" in neither.output

    # both targets -> error
    both = runner.invoke(cli, ["resistance", "-o", str(tmp_path / "o"),
                               "--genome", str(g), "--candidate-id", "c1"])
    assert both.exit_code == 1 and "exactly one" in both.output


# ── download-databases resilience ──────────────────────────────────────────────

def test_download_databases_partial_failure_still_writes_config(tmp_path, monkeypatch):
    """One failing database must not abort the run or discard the paths of the
    databases that succeeded: the config is still written and the failure is
    reported in the summary (exit 0)."""
    import subprocess as _sp
    from phageflow import cli as climod

    monkeypatch.setattr(climod.Path, "home", staticmethod(lambda: tmp_path))

    def _fake_run(cmd, *a, **kw):
        # checkv fails; pharokka "succeeds" (no-op).
        if cmd and cmd[0] == "checkv":
            raise _sp.CalledProcessError(1, cmd)
        return _sp.CompletedProcess(cmd, 0)

    monkeypatch.setattr(climod.subprocess, "run", _fake_run)

    out = tmp_path / "dbs"
    res = CliRunner().invoke(
        cli, ["download-databases", "--checkv", "--pharokka", "-o", str(out)])
    assert res.exit_code == 0, res.output

    cfg = tmp_path / ".config" / "phageflow" / "config.yaml"
    assert cfg.exists(), "config must be written even when a database failed"
    import yaml
    data = yaml.safe_load(cfg.read_text())
    # pharokka succeeded and is recorded; checkv failed and is not.
    assert data.get("databases", {}).get("pharokka")
    assert "checkv" not in data.get("databases", {})
    assert "Failed" in res.output and "checkv" in res.output


def test_latest_kraken2_viral_url_falls_back_when_s3_unreachable(monkeypatch):
    """A dead/unreadable S3 listing must not hard-fail: fall back to the pinned
    viral build so the download still resolves a URL."""
    import urllib.request
    from phageflow import cli as climod

    def _boom(*a, **kw):
        raise OSError("network down")

    monkeypatch.setattr(urllib.request, "urlopen", _boom)
    url, name = climod._latest_kraken2_viral_url()
    assert name == climod._KRAKEN2_VIRAL_FALLBACK
    assert url.endswith(climod._KRAKEN2_VIRAL_FALLBACK)
    assert url.startswith(climod._KRAKEN2_S3_BASE)


def test_download_databases_kraken2_viral_writes_config(tmp_path, monkeypatch):
    """--kraken2-viral extracts the index, validates hash.k2d and records the
    path under databases.kraken2_viral."""
    import tarfile
    import urllib.request
    from phageflow import cli as climod

    monkeypatch.setattr(climod.Path, "home", staticmethod(lambda: tmp_path))
    monkeypatch.setattr(
        climod, "_latest_kraken2_viral_url",
        lambda: ("https://example.invalid/k2_viral_20261022.tar.gz",
                 "k2_viral_20261022.tar.gz"))

    def _fake_urlretrieve(url, dest, reporthook=None):
        # Build a minimal but valid Kraken2 index tarball (hash.k2d present).
        dest = Path(dest)
        payload = dest.parent / "hash.k2d"
        payload.write_bytes(b"\x00" * 16)
        with tarfile.open(dest, "w") as tar:
            tar.add(payload, arcname="hash.k2d")
        payload.unlink()

    monkeypatch.setattr(urllib.request, "urlretrieve", _fake_urlretrieve)

    out = tmp_path / "dbs"
    res = CliRunner().invoke(
        cli, ["download-databases", "--kraken2-viral", "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert (out / "k2_viral_db" / "hash.k2d").exists()

    import yaml
    data = yaml.safe_load(
        (tmp_path / ".config" / "phageflow" / "config.yaml").read_text())
    assert data["databases"]["kraken2_viral"].endswith("k2_viral_db")


def test_download_databases_none_selected_is_noop(tmp_path):
    res = CliRunner().invoke(cli, ["download-databases", "-o", str(tmp_path / "d")])
    assert res.exit_code == 0
    assert "No databases selected" in res.output


def test_download_databases_dbapis_rejects_html(tmp_path, monkeypatch):
    """A dbAPIS download that returns an HTML page (the old URL's failure mode)
    must be reported as a failure, not written to the config as a usable DB."""
    import urllib.request
    from phageflow import cli as climod

    monkeypatch.setattr(climod.Path, "home", staticmethod(lambda: tmp_path))

    def _fake_urlretrieve(url, dest, *a, **kw):
        # Simulate the moved endpoint serving an HTML error page.
        with open(dest, "wb") as f:
            f.write(b"<!DOCTYPE html>\n<html><body>not found</body></html>")
        return dest, None

    monkeypatch.setattr(urllib.request, "urlretrieve", _fake_urlretrieve)

    out = tmp_path / "dbs"
    res = CliRunner().invoke(cli, ["download-databases", "--dbapis", "-o", str(out)])
    assert res.exit_code == 0, res.output
    assert "Failed" in res.output and "dbapis" in res.output

    cfg = tmp_path / ".config" / "phageflow" / "config.yaml"
    if cfg.exists():
        import yaml
        data = yaml.safe_load(cfg.read_text()) or {}
        assert "counterdefense" not in data, "a broken dbAPIS DB must not be configured"


# ── doctor ─────────────────────────────────────────────────────────────────

def _patch_doctor_env(monkeypatch, tmp_path, check_fn):
    """Isolate `doctor`: no user config (→ bundled) and a stubbed tool check."""
    from phageflow import cli as climod
    from phageflow.utils import tools as toolsmod
    monkeypatch.setattr(climod.Path, "home", staticmethod(lambda: tmp_path))
    monkeypatch.setattr(toolsmod, "check_tool", check_fn)
    monkeypatch.setattr(toolsmod, "get_tool_version", lambda *a, **k: "1.0")


def test_doctor_all_tools_present(monkeypatch, tmp_path):
    # Exit status is gated on tools only; missing DBs warn but never fail.
    _patch_doctor_env(monkeypatch, tmp_path, lambda name: True)
    res = CliRunner().invoke(cli, ["doctor"])
    assert res.exit_code == 0, res.output
    assert "Missing REQUIRED tools" not in res.output


def test_doctor_missing_required_tool_exits_nonzero(monkeypatch, tmp_path):
    # fastp is required by Module 01; everything else present.
    _patch_doctor_env(monkeypatch, tmp_path, lambda name: name != "fastp")
    res = CliRunner().invoke(cli, ["doctor"])
    assert res.exit_code == 1
    assert "fastp" in res.output
    assert "Missing REQUIRED tools" in res.output


def test_doctor_missing_optional_tool_is_ok(monkeypatch, tmp_path):
    # fastqc is optional; its absence must not fail the check.
    _patch_doctor_env(monkeypatch, tmp_path, lambda name: name != "fastqc")
    res = CliRunner().invoke(cli, ["doctor"])
    assert res.exit_code == 0, res.output
