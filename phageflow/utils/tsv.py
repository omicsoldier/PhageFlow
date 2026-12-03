"""Small shared TSV writers used by the per-candidate characterisation modules.

Several modules (resistance, lifestyle, taxonomy, counterdefense, rbp,
therapeutic, compare) each write a single-row per-candidate summary and maintain
a run-level aggregate keyed by ``(sample_id, candidate_id)`` — identical logic
that previously lived copy-pasted in every module. It is centralised here so the
behaviour is defined once.
"""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Sequence

_DEFAULT_KEYS = ("sample_id", "candidate_id")


def write_row_tsv(path: Path, headers: Sequence[str], row: dict) -> None:
    """Write a single-row TSV with *headers* (extra row keys are ignored)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(headers), delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerow(row)


def upsert_aggregate(
    path:       Path,
    headers:    Sequence[str],
    row:        dict,
    key_fields: Sequence[str] = _DEFAULT_KEYS,
) -> None:
    """Append or replace *row* in the run-level aggregate TSV at *path*.

    The row identified by *key_fields* (default ``sample_id`` + ``candidate_id``)
    is upserted; all existing rows are preserved and rewritten. Missing key
    fields read as empty strings, matching the previous per-module behaviour.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows: dict = {}
    if path.exists():
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                rows[tuple(r.get(k, "") for k in key_fields)] = r
    rows[tuple(str(row.get(k, "")) for k in key_fields)] = row
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(headers), delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows.values():
            w.writerow(r)
