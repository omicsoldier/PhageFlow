"""Provenance capture for PhageFlow runs.

Records the versions of PhageFlow, Python, and every external tool invoked by
the pipeline, plus the reference-database paths and their versions where a tool
exposes one. Written to ``reports/provenance.tsv`` at the start of a ``run`` so
that every result set is traceable to the exact software and databases that
produced it — a prerequisite for reproducible viral genomics
(Roux et al. 2019, Nat Biotechnol 37:505 — MIUViG reporting standards).
"""
from __future__ import annotations

import csv
import importlib.metadata
import platform
import sys
from datetime import datetime
from pathlib import Path

from phageflow.utils.tools import get_tool_version

# External tools used across the pipeline, with the flag each one accepts for
# reporting its version. Several tools do not use ``--version`` (the default),
# so the correct flag is given explicitly; get_tool_version() falls back
# gracefully to "unknown"/"not found" when a tool is absent or silent.
_TOOLS: list[tuple[str, tuple[str, ...]]] = [
    ("fastp",       ("--version",)),
    ("fastqc",      ("--version",)),
    ("multiqc",     ("--version",)),
    ("bwa-mem2",    ("version",)),
    ("samtools",    ("--version",)),
    ("kraken2",     ("--version",)),
    ("seqtk",       ()),                 # prints version to stderr on bare call
    ("datasets",    ("--version",)),
    ("spades.py",   ("--version",)),
    ("megahit",     ("--version",)),
    ("cd-hit-est",  ()),                 # version is in its usage banner
    ("coverm",      ("--version",)),
    ("genomad",     ("--version",)),
    ("checkv",      ("--version",)),
    ("blastn",      ("-version",)),
    ("makeblastdb", ("-version",)),
    ("minimap2",    ("--version",)),
    ("mash",        ("--version",)),
    ("pharokka.py", ("--version",)),
    ("phold",       ("--version",)),
    ("taxmyphage",  ("--version",)),
    ("hmmsearch",   ("-h",)),           # HMMER — dbAPIS counter-defense search
]

# Python packages whose versions decide whether the deep-learning steps run at
# all (Phold, PhaStyle): the HuggingFace/PyTorch stack is the most common source
# of breakage between environments, so it is recorded explicitly.
_PY_PACKAGES = ("torch", "transformers", "datasets", "huggingface_hub",
                "tokenizers", "numpy", "prokbert", "phold")

_HEADERS = ["category", "name", "value"]


def _pkg_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "not installed"


def _db_version(path: Path) -> str:
    """Best-effort reference-database version string for a DB directory."""
    path = Path(path)
    if not path.exists():
        return "not found"
    # geNomad and some others ship a plain version.txt
    for vf in (path / "version.txt", path / "genomad_db" / "version.txt"):
        if vf.exists():
            try:
                return vf.read_text().strip().splitlines()[0]
            except Exception:
                break
    # CheckV encodes the version in the directory name (checkv-db-v1.5)
    if "checkv-db-" in path.name:
        return path.name
    return "present"


def collect(cfg) -> list[dict]:
    """Gather provenance rows for *cfg* (does not write anything)."""
    rows: list[dict] = []

    def add(category: str, name: str, value) -> None:
        rows.append({"category": category, "name": name, "value": str(value)})

    add("run", "timestamp", datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    add("run", "phageflow_version", getattr(cfg, "version", "unknown"))
    add("run", "python", sys.version.split()[0])
    add("run", "platform", platform.platform())
    add("run", "threads", getattr(cfg, "threads", ""))

    for tool, flags in _TOOLS:
        add("tool", tool, get_tool_version(tool, *flags))

    for pkg in _PY_PACKAGES:
        add("python_package", pkg, _pkg_version(pkg))

    dbs = getattr(cfg, "databases", None)
    if dbs is not None:
        for key in ("checkv", "genomad", "pharokka", "phold", "kraken2"):
            p = getattr(dbs, key, None)
            if p:
                add("database", key, f"{p} ({_db_version(Path(p))})")

    # Databases configured on the newer per-candidate modules live outside the
    # central ``databases`` block, so capture them here too.
    lc = getattr(cfg, "lifestyle", None)
    if lc is not None and getattr(lc, "phastyle_path", None):
        add("database", "phastyle", str(lc.phastyle_path))
        add("database", "phastyle_model", getattr(lc, "phastyle_model", ""))

    tc = getattr(cfg, "taxonomy", None)
    tax_db = getattr(tc, "db", None) if tc is not None else None
    if tax_db:
        add("database", "taxmyphage", f"{tax_db} ({_db_version(Path(tax_db))})")

    cd = getattr(cfg, "counterdefense", None)
    cd_db = getattr(cd, "db", None) if cd is not None else None
    if cd_db:
        add("database", "dbapis", f"{cd_db} ({_db_version(Path(cd_db))})")

    return rows


def write(cfg, reports_dir: Path) -> Path:
    """Write ``provenance.tsv`` under *reports_dir* and return its path."""
    reports_dir = Path(reports_dir)
    reports_dir.mkdir(parents=True, exist_ok=True)
    out = reports_dir / "provenance.tsv"
    rows = collect(cfg)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=_HEADERS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return out
