"""PhageFlow Module 09 — ICTV taxonomic classification (taxmyPHAGE).

Goal: assign each annotation-ready candidate to a **genus** and **species**
following ICTV rules. geNomad (Module 04) gives a lenient, lineage-level call
only down to (around) family; taxmyPHAGE complements it with genus/species
assignment against the ICTV reference set — the resolution expected for genome
deposition and publication.

Tool: taxmyPHAGE (Millard et al. 2025, PHAGE 6:xxx)
  MASH screen against ICTV-classified dsDNA phage genomes to find the closest
  relatives, then BLASTn intergenomic similarity following the ICTV
  genus (70%) and species (95%) demarcation thresholds. The 95% species
  boundary is the same one PhageFlow already uses for dereplication in
  Module 05 (Turner et al. 2021, Arch Virol 166:2633), so the two stages are
  consistent.

Scope
-----
taxmyPHAGE targets **dsDNA** phages. ssDNA families (Microviridae, Inoviridae)
and genomes with no close ICTV relative are simply reported as unclassified at
the ranks taxmyPHAGE cannot resolve — never an error.

Optional: disabled via ``taxonomy.taxmyphage: false`` and auto-skipped when the
``taxmyphage`` executable is absent or its database is not configured, so a
stock install is unaffected.
"""
from __future__ import annotations

import csv
from pathlib import Path

from rich.panel import Panel

from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_ok, log_warn, console,
)
from phageflow.utils.tools import check_tool, run_silent, mkdirs

STEP = "09_taxonomy"

# taxmyPHAGE Summary_taxonomy.tsv columns (Query sequence header, Realm …
# Family, Subfamily, Genus, Species, Full classification, Message). Matched
# case-insensitively with spaces/underscores normalised, so minor version
# differences in header spelling still resolve.
_RANKS = ("realm", "kingdom", "phylum", "class", "order",
          "family", "subfamily", "genus", "species")


def run(
    cfg:       Config,
    sample_id: str,
    genome:    Path,
    force:     bool = False,
) -> Path:
    """Assign ICTV taxonomy to a single candidate genome with taxmyPHAGE.

    Returns the per-candidate ``taxonomy_summary.tsv`` path.
    """
    genome       = Path(genome)
    candidate_id = genome.stem

    out_dir = cfg.results(STEP) / sample_id / candidate_id
    rpt_dir = cfg.reports(STEP) / sample_id / candidate_id
    mkdirs(out_dir, rpt_dir)

    summary_tsv = rpt_dir / f"{candidate_id}_taxonomy_summary.tsv"
    log_f       = rpt_dir / f"{candidate_id}_taxonomy.log"

    log_step(f"Module 09 — taxonomy  [{candidate_id}]")

    if not genome.exists():
        log_warn(f"  Genome not found: {genome}")
        return summary_tsv
    if summary_tsv.exists() and not force:
        log_info("  Already classified — skipping  (--force to re-run)")
        return summary_tsv

    tc = getattr(cfg, "taxonomy", None)
    if not getattr(tc, "taxmyphage", True):
        log_info("  taxmyPHAGE disabled in config — skipping")
        return summary_tsv

    active_warnings: list[str] = []
    result = _run_taxmyphage(genome, candidate_id, out_dir, cfg, log_f, force,
                             active_warnings)

    row = {
        "sample_id":    sample_id,
        "candidate_id": candidate_id,
        "status":       result["status"],
        **{r: result["ranks"].get(r, "") for r in _RANKS},
        "full_classification": result.get("full", ""),
        "message":      result.get("message", ""),
    }

    _write_summary(summary_tsv, row)
    _update_aggregate(cfg.reports(STEP) / "taxonomy_aggregate.tsv", row)
    _print_panel(candidate_id, rpt_dir, row, active_warnings)

    log_step(f"Module 09 completed ✓  [{candidate_id}]")
    return summary_tsv


# ── taxmyPHAGE runner ──────────────────────────────────────────────────────────

def _run_taxmyphage(genome, candidate_id, out_dir, cfg, log_f, force,
                    active_warnings) -> dict:
    empty = {"status": "skipped", "ranks": {}, "full": "", "message": ""}

    if not check_tool("taxmyphage"):
        log_warn("  [taxmyPHAGE] not in PATH — skipping "
                 "(conda install -c bioconda taxmyphage; taxmyphage install)")
        active_warnings.append("taxmyphage not installed — taxonomy skipped")
        return {**empty, "status": "missing_tool"}

    db = getattr(getattr(cfg, "taxonomy", None), "db", None)
    cmd = ["taxmyphage", "run",
           "-i", str(genome),
           "-o", str(out_dir),
           "-t", str(cfg.threads),
           "-p", candidate_id]
    if db:
        if not Path(db).exists():
            log_warn("  [taxmyPHAGE] configured database not found — skipping")
            active_warnings.append("taxmyphage database not found — taxonomy skipped")
            return {**empty, "status": "missing_db"}
        cmd += ["-db", str(db)]

    try:
        run_silent(cmd, log_file=log_f, check=True)
    except Exception as e:
        # No close ICTV relative / non-dsDNA input can make taxmyPHAGE exit
        # non-zero; that is "unclassified", not a pipeline failure.
        log_warn(f"  [taxmyPHAGE] non-zero exit (treated as unclassified): {e}")
        active_warnings.append("taxmyphage returned no classification")
        return {**empty, "status": "unclassified"}

    parsed = _parse_summary(out_dir, candidate_id)
    if parsed["status"] == "ok":
        g = parsed["ranks"].get("genus", "") or "—"
        s = parsed["ranks"].get("species", "") or "—"
        log_ok(f"  [taxmyPHAGE] genus={g}  species={s}")
    else:
        log_info("  [taxmyPHAGE] no Summary_taxonomy.tsv parsed — unclassified")
    return parsed


def _parse_summary(out_dir: Path, candidate_id: str) -> dict:
    """Parse taxmyPHAGE ``Summary_taxonomy.tsv`` (first data row)."""
    out_dir = Path(out_dir)
    # The summary is written at the top of the output dir; the prefix may or may
    # not be prepended depending on version, so search for it.
    candidates = sorted(out_dir.rglob("*Summary_taxonomy.tsv")) \
        or sorted(out_dir.rglob("*summary*taxonom*.tsv"))
    if not candidates:
        return {"status": "no_output", "ranks": {}, "full": "", "message": ""}

    path = candidates[0]
    try:
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
    except Exception:
        return {"status": "parse_error", "ranks": {}, "full": "", "message": ""}
    if not rows:
        return {"status": "empty", "ranks": {}, "full": "", "message": ""}

    row = rows[0]
    # Normalise headers: lower-case, spaces/underscores collapsed.
    norm = {k.lower().replace("_", " ").strip(): k for k in row}

    def _get(*names) -> str:
        for n in names:
            key = norm.get(n)
            if key is not None:
                return (row.get(key) or "").strip()
        return ""

    ranks = {r: _get(r) for r in _RANKS}
    full = _get("full classification", "classification", "taxonomy")
    message = _get("message", "note")
    return {"status": "ok", "ranks": ranks, "full": full, "message": message}


# ── Output ─────────────────────────────────────────────────────────────────────

_HEADERS = (
    ["sample_id", "candidate_id", "status"]
    + list(_RANKS)
    + ["full_classification", "message"]
)


def _write_summary(path: Path, row: dict) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=_HEADERS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerow(row)


def _update_aggregate(path: Path, row: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    rows: dict = {}
    if path.exists():
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                rows[(r.get("sample_id", ""), r.get("candidate_id", ""))] = r
    rows[(row["sample_id"], row["candidate_id"])] = row
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=_HEADERS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows.values():
            w.writerow(r)


def _print_panel(candidate_id, rpt_dir, row, active_warnings) -> None:
    genus   = row.get("genus") or "—"
    species = row.get("species") or "—"
    family  = row.get("family") or "—"
    lines = [
        "[bold]ICTV taxonomy (taxmyPHAGE)[/bold]",
        f"  [cyan]Family  :[/cyan] {family}",
        f"  [cyan]Genus   :[/cyan] [bold]{genus}[/bold]",
        f"  [cyan]Species :[/cyan] [bold]{species}[/bold]",
    ]
    if row.get("full_classification"):
        lines.append(f"  [dim]{row['full_classification']}[/dim]")
    if row.get("message"):
        lines.append(f"  [dim]{row['message']}[/dim]")
    lines += [
        "",
        "[bold]Output[/bold]",
        f"  Summary : {rpt_dir / (candidate_id + '_taxonomy_summary.tsv')}",
    ]
    if active_warnings:
        lines += ["", "[bold yellow]Warnings[/bold yellow]"]
        lines += [f"  [yellow]⚠ {w}[/yellow]" for w in active_warnings]

    console.print(Panel(
        "\n".join(lines),
        title=f"[bold cyan]Taxonomy — {candidate_id}[/bold cyan]",
        border_style="cyan", padding=(0, 2), width=120,
    ))
