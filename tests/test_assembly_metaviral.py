"""Tests for the optional metaviralSPAdes assembler (Module 03).

metaviralSPAdes (`spades.py --metaviral`, Antipov et al. 2020) is an opt-in
third assembler whose contigs join the SPAdes+MEGAHIT pool before cd-hit-est
dedup. It uses the same SPAdes binary, so it adds no dependency.

These tests cover the dependency-free wiring:
  - config parser reads `assembly.metaviral`
  - `_combine_and_dereplicate` adds metaviral contigs to the pool and reports
    `n_metaviral`, without touching the result when no metaviral FASTA is given
  - the TSV header carries the new columns
"""

from pathlib import Path

import phageflow.modules.assembly as asm
from phageflow.utils.config import load_config


def _write_fa(path: Path, seqs: dict[str, str]) -> None:
    with open(path, "w") as f:
        for name, seq in seqs.items():
            f.write(f">{name}\n{seq}\n")


def _fake_cdhit(monkeypatch):
    """Replace cd-hit-est with a no-op that copies the combined pool verbatim.

    The real `_combine_and_dereplicate` renames `<prefix>_cdhit` → contigs_out,
    so the stub just copies the `-i` input to the `-o` prefix. No dedup is
    performed, which is fine: these tests assert on pool membership and counts,
    not on NR reduction.
    """
    import shutil

    def _run_silent(cmd, log_file=None, **kw):
        args = list(cmd)
        in_fa = Path(args[args.index("-i") + 1])
        out_prefix = Path(args[args.index("-o") + 1])
        shutil.copyfile(in_fa, out_prefix)

    monkeypatch.setattr(asm, "run_silent", _run_silent)


def test_config_parses_metaviral_flag(tmp_path):
    cfg_file = tmp_path / "c.yaml"
    cfg_file.write_text("project: T\nassembly:\n  metaviral: true\n")
    cfg = load_config(cfg_file)
    assert cfg.assembly.metaviral is True


def test_config_metaviral_defaults_false(tmp_path):
    cfg_file = tmp_path / "c.yaml"
    cfg_file.write_text("project: T\n")
    cfg = load_config(cfg_file)
    assert cfg.assembly.metaviral is False


def test_metaviral_contigs_join_pool(tmp_path, monkeypatch):
    _fake_cdhit(monkeypatch)
    spades_dir = tmp_path / "spades"; spades_dir.mkdir()
    _write_fa(spades_dir / "contigs.fasta", {"s1": "A" * 500})
    megahit_fa = tmp_path / "megahit.fa"
    _write_fa(megahit_fa, {"m1": "C" * 500})
    metaviral_fa = tmp_path / "metaviral.fasta"
    _write_fa(metaviral_fa, {"v1": "G" * 500, "v2": "T" * 500})

    out = tmp_path / "contigs.fasta"
    warnings: list[str] = []
    stats = asm._combine_and_dereplicate(
        spades_dir, megahit_fa, out, 200, 1, tmp_path / "log", warnings,
        metaviral_fa=metaviral_fa,
    )

    assert stats["n_spades"] == "1"
    assert stats["n_megahit"] == "1"
    assert stats["n_metaviral"] == "2"
    assert stats["n_combined"] == "4"
    # metaviral contigs are tagged in the pooled output
    text = out.read_text()
    assert ">metaviralSPAdes|v1" in text
    assert ">metaviralSPAdes|v2" in text


def test_no_metaviral_fa_keeps_count_zero(tmp_path, monkeypatch):
    _fake_cdhit(monkeypatch)
    spades_dir = tmp_path / "spades"; spades_dir.mkdir()
    _write_fa(spades_dir / "contigs.fasta", {"s1": "A" * 500})
    megahit_fa = tmp_path / "megahit.fa"
    _write_fa(megahit_fa, {"m1": "C" * 500})

    out = tmp_path / "contigs.fasta"
    stats = asm._combine_and_dereplicate(
        spades_dir, megahit_fa, out, 200, 1, tmp_path / "log", [],
    )
    assert stats["n_metaviral"] == "0"
    assert "metaviralSPAdes" not in out.read_text()


def test_tsv_headers_include_metaviral_columns():
    assert "metaviral_ok" in asm._TSV_HEADERS
    assert "n_metaviral" in asm._TSV_HEADERS
