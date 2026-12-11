"""Tests for the optional ANI channel (phageflow.modules.ani).

Pyskani is optional and not installed in CI, so these cover the parts that do
not need it: FASTA reading, matrix writing, and graceful degradation.
"""
from __future__ import annotations

from phageflow.modules import ani
from phageflow.modules.ani import (
    _read_contigs,
    compute_ani,
    compute_ani_af,
    pyskani_available,
    write_ani_matrix,
)


def _fasta(tmp_path, name, *seqs):
    p = tmp_path / name
    p.write_text("".join(f">{name}_{i}\n{s}\n" for i, s in enumerate(seqs)))
    return p


def test_read_contigs_multiple_records(tmp_path):
    g = _fasta(tmp_path, "g1.fasta", "ACGTACGT", "TTTTGGGG")
    contigs = _read_contigs(g)
    assert contigs == [b"ACGTACGT", b"TTTTGGGG"]


def test_read_contigs_missing_file_returns_empty(tmp_path):
    assert _read_contigs(tmp_path / "nope.fasta") == []


def test_compute_ani_none_when_fewer_than_two(tmp_path):
    g = _fasta(tmp_path, "g1.fasta", "ACGT")
    assert compute_ani([g]) is None


def test_compute_ani_none_without_pyskani(tmp_path, monkeypatch):
    monkeypatch.setattr(ani, "pyskani_available", lambda: False)
    g1 = _fasta(tmp_path, "g1.fasta", "ACGTACGT")
    g2 = _fasta(tmp_path, "g2.fasta", "ACGTACGT")
    assert compute_ani([g1, g2]) is None


def test_write_ani_matrix_symmetric_with_diagonal(tmp_path):
    ani_map = {frozenset({"A", "B"}): 97.5}
    out = write_ani_matrix(ani_map, ["A", "B", "C"], tmp_path / "ani.tsv")
    lines = out.read_text().splitlines()
    assert lines[0] == "candidate\tA\tB\tC"
    rowA = lines[1].split("\t")
    assert rowA[0] == "A"
    assert rowA[1] == "100.00"      # diagonal
    assert rowA[2] == "97.50"       # A–B
    assert rowA[3] == ""            # A–C had no hit → blank
    # symmetry: B–A equals A–B
    rowB = lines[2].split("\t")
    assert rowB[1] == "97.50"


def test_pyskani_available_is_bool():
    assert isinstance(pyskani_available(), bool)


def test_compute_ani_af_none_when_fewer_than_two():
    assert compute_ani_af({"a": "ACGTACGT"}) is None


def test_compute_ani_af_none_without_pyskani(monkeypatch):
    monkeypatch.setattr(ani, "pyskani_available", lambda: False)
    assert compute_ani_af({"a": "ACGTACGT", "b": "ACGTACGT"}) is None


def test_hit_fraction_reads_known_attr_spellings():
    class _Hit:
        query_fraction = 0.9
        reference_fraction = 0.8

    assert ani._hit_fraction(_Hit()) == 0.9


def test_hit_fraction_none_when_absent():
    class _Hit:
        identity = 0.99

    assert ani._hit_fraction(_Hit()) is None
