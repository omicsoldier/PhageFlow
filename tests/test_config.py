"""Tests for configuration loading and database path precedence."""
from importlib.resources import files
from pathlib import Path

import pytest

from phageflow import __version__
from phageflow.utils.config import Config, load_config

BUNDLED = Path(str(files("phageflow.config").joinpath("default_config.yaml")))


@pytest.fixture(autouse=True)
def _no_env_db(monkeypatch):
    monkeypatch.delenv("PHAGEFLOW_DB", raising=False)


def test_dataclass_defaults():
    cfg = Config()
    assert cfg.version == __version__
    assert cfg.qc.average_qual == 20
    assert cfg.qc.length_required == 50
    assert cfg.genomad.composition == "auto"
    assert cfg.genomad.rescue_min_length_bp == 3000
    assert cfg.checkv.large_nd_rescue_bp == 20000
    assert "141" not in cfg.assembly.kmers
    assert cfg.threads >= 1


def test_bundled_config_matches_dataclass(tmp_path):
    """The shipped YAML and the dataclass defaults must not drift apart."""
    cfg = load_config(BUNDLED, workdir=tmp_path, is_bundled=True)
    ref = Config()
    for section in ("qc", "assembly", "host_removal", "genomad",
                    "checkv", "annotate", "lifestyle", "taxonomy",
                    "counterdefense", "rbp", "therapeutic", "compare",
                    "host_prediction"):
        assert getattr(cfg, section) == getattr(ref, section), section


def test_viral_survey_defaults_on_and_db_unset():
    cfg = Config()
    assert cfg.host_removal.viral_survey is True
    assert cfg.databases.kraken2_viral is None


def test_kraken2_confidence_defaults():
    cfg = Config()
    assert cfg.host_removal.kraken2_confidence == 0.1
    assert cfg.host_removal.kraken2_min_hit_groups == 2


def test_kraken2_confidence_override(tmp_path):
    cfg_file = tmp_path / "config.yaml"
    cfg_file.write_text(
        "host_removal:\n"
        "  kraken2_confidence: 0.0\n"
        "  kraken2_min_hit_groups: 3\n"
    )
    cfg = load_config(cfg_file, workdir=tmp_path)
    assert cfg.host_removal.kraken2_confidence == 0.0
    assert cfg.host_removal.kraken2_min_hit_groups == 3


def test_kraken2_viral_and_survey_toggle_parse(tmp_path):
    kv = tmp_path / "k2_viral_db"
    kv.mkdir()
    cfg_file = tmp_path / "config.yaml"
    cfg_file.write_text(
        "databases:\n"
        f"  kraken2_viral: {kv}\n"
        "host_removal:\n"
        "  viral_survey: false\n"
    )
    cfg = load_config(cfg_file, workdir=tmp_path)
    assert Path(cfg.databases.kraken2_viral) == kv
    assert cfg.host_removal.viral_survey is False


def test_kraken2_viral_from_env_db(tmp_path, monkeypatch):
    root = tmp_path / "phageflow_databases"
    (root / "k2_viral_db").mkdir(parents=True)
    monkeypatch.setenv("PHAGEFLOW_DB", str(root))
    cfg = load_config(BUNDLED, workdir=tmp_path, is_bundled=True)
    assert Path(cfg.databases.kraken2_viral) == root / "k2_viral_db"


def test_empty_config_file(tmp_path):
    p = tmp_path / "config" / "config.yaml"
    p.parent.mkdir()
    p.write_text("")
    cfg = load_config(p)
    assert cfg.workdir == tmp_path
    assert cfg.databases.genomad == tmp_path / "databases" / "genomad_db"


def test_null_sections_are_tolerated(tmp_path):
    p = tmp_path / "c.yaml"
    p.write_text("qc:\nhost_removal:\n  always_include_accessions:\ndatabases:\n")
    cfg = load_config(p, workdir=tmp_path)
    assert cfg.host_removal.always_include_accessions == []


def test_relative_and_absolute_db_paths(tmp_path):
    p = tmp_path / "c.yaml"
    p.write_text(f"databases:\n  kraken2: k2\n  pharokka: {tmp_path / 'abs_pharokka'}\n")
    cfg = load_config(p, workdir=tmp_path)
    assert cfg.databases.kraken2 == tmp_path / "k2"
    assert cfg.databases.pharokka == tmp_path / "abs_pharokka"


def _make_env_db(root: Path) -> Path:
    (root / "checkv_db" / "checkv-db-v1.6").mkdir(parents=True)
    for d in ("genomad_db", "pharokka_db", "k2_db", "taxmyphage_db",
              "PhaStyle"):
        (root / d).mkdir(parents=True)
    (root / "dbapis").mkdir(parents=True)
    (root / "dbapis" / "dbAPIS.hmm").write_text("")
    return root


def test_env_db_overrides_bundled_defaults(tmp_path, monkeypatch):
    db = _make_env_db(tmp_path / "dbs")
    monkeypatch.setenv("PHAGEFLOW_DB", str(db))
    cfg = load_config(BUNDLED, workdir=tmp_path, is_bundled=True)
    assert cfg.databases.genomad == db / "genomad_db"
    assert cfg.databases.kraken2 == db / "k2_db"
    # newest versioned CheckV directory is picked up
    assert cfg.databases.checkv == db / "checkv_db" / "checkv-db-v1.6"


def test_env_db_resolves_optional_module_databases(tmp_path, monkeypatch):
    db = _make_env_db(tmp_path / "dbs")
    monkeypatch.setenv("PHAGEFLOW_DB", str(db))
    cfg = load_config(BUNDLED, workdir=tmp_path, is_bundled=True)
    assert cfg.taxonomy.db == db / "taxmyphage_db"
    assert cfg.counterdefense.db == db / "dbapis" / "dbAPIS.hmm"
    assert cfg.lifestyle.phastyle_path == db / "PhaStyle"


def test_explicit_section_db_beats_env_db(tmp_path, monkeypatch):
    db = _make_env_db(tmp_path / "dbs")
    monkeypatch.setenv("PHAGEFLOW_DB", str(db))
    p = tmp_path / "c.yaml"
    p.write_text("taxonomy:\n  db: /custom/taxmyphage\n")
    cfg = load_config(p, workdir=tmp_path)
    assert cfg.taxonomy.db == Path("/custom/taxmyphage")
    # a section the file omits still falls back to PHAGEFLOW_DB
    assert cfg.counterdefense.db == db / "dbapis" / "dbAPIS.hmm"


def test_explicit_config_beats_env_db(tmp_path, monkeypatch):
    db = _make_env_db(tmp_path / "dbs")
    monkeypatch.setenv("PHAGEFLOW_DB", str(db))
    p = tmp_path / "c.yaml"
    p.write_text("databases:\n  genomad: /custom/genomad\n")
    cfg = load_config(p, workdir=tmp_path)
    assert cfg.databases.genomad == Path("/custom/genomad")
    # keys missing from the file fall back to PHAGEFLOW_DB
    assert cfg.databases.pharokka == db / "pharokka_db"


def test_section_overrides(tmp_path):
    p = tmp_path / "c.yaml"
    p.write_text(
        "threads: 3\n"
        "genomad:\n  min_virus_hallmarks: 2\n  min_score: 0.8\n"
        "annotate:\n  genetic_code: 15\n"
    )
    cfg = load_config(p, workdir=tmp_path)
    assert cfg.threads == 3
    assert cfg.genomad.min_hallmarks == 2
    assert cfg.genomad.min_score == 0.8
    assert cfg.annotate.genetic_code == 15


def test_results_paths(tmp_path):
    cfg = Config(workdir=tmp_path)
    cfg.set_output_dir(tmp_path / "out" / "results")
    assert cfg.results("01_qc") == tmp_path / "out" / "results" / "01_qc"
    assert cfg.reports_dir == tmp_path / "reports"


def test_default_output_tree_is_work(tmp_path):
    """The heavy-output tree defaults to ``work/`` (v0.3.0 layout)."""
    cfg = Config(workdir=tmp_path)
    assert cfg.results_dir == tmp_path / "work"
    assert cfg.work_dir == tmp_path / "work"
    assert cfg.reports_dir == tmp_path / "reports"
    # final/ is a top-level sibling of work/ and reports/
    assert cfg.final_dir == tmp_path / "final"
    assert cfg.results("03_assembly", "s1") == tmp_path / "work" / "s1" / "03_assembly"


def test_log_file_consolidated(tmp_path):
    """All module logs land under reports/logs/<sample>/ and the dir is made."""
    cfg = Config(workdir=tmp_path)
    lf = cfg.log_file("s1", "qc")
    assert lf == tmp_path / "reports" / "logs" / "s1" / "qc.log"
    assert lf.parent.is_dir()
    cand = cfg.log_file("s1", "cand_001_rbp")
    assert cand == tmp_path / "reports" / "logs" / "s1" / "cand_001_rbp.log"


def test_dirs_work_key_and_legacy_results_key(tmp_path):
    """load_config honours the new ``work:`` key and the legacy ``results:``."""
    from phageflow.utils.config import load_config

    new = tmp_path / "new.yaml"
    new.write_text("project: p\ndirs:\n  work: myout\n")
    assert load_config(new, workdir=tmp_path).results_dir == tmp_path / "myout"

    legacy = tmp_path / "legacy.yaml"
    legacy.write_text("project: p\ndirs:\n  results: myout\n")
    assert load_config(legacy, workdir=tmp_path).results_dir == tmp_path / "myout"


def test_retired_keys_in_user_config_are_ignored(tmp_path):
    """A config written before the dead-option cleanup must still load.

    ``envs:``, ``assembly.iterative_refinement`` and ``checkv.min_gene_density``
    were carried in the bundled config but no module ever read them. They are
    gone now; a user's existing ~/.config/phageflow/config.yaml may still carry
    them, so the loader has to ignore them instead of raising.
    """
    p = tmp_path / "old.yaml"
    p.write_text(
        "project: Old\n"
        "envs:\n  main: phageflow\n"
        "assembly:\n  iterative_refinement: true\n  min_length: 300\n"
        "checkv:\n  min_gene_density: 0.7\n  min_completeness: 60\n"
    )
    cfg = load_config(p, workdir=tmp_path)
    assert cfg.project == "Old"
    assert cfg.assembly.min_length == 300        # real keys still applied
    assert cfg.checkv.min_completeness == 60.0
    assert not hasattr(cfg, "envs")              # retired, not resurrected
