"""PhageFlow Module 10 — ICTV taxonomic classification (taxmyPHAGE).

Goal: assign each annotation-ready candidate to a **genus** and **species**
following ICTV rules. geNomad (Module 05) gives a lenient, lineage-level call
only down to (around) family; taxmyPHAGE complements it with genus/species
assignment against the ICTV reference set — the resolution expected for genome
deposition and publication.

Tool: taxmyPHAGE (Millard et al. 2025, PHAGE 6:5, doi:10.1089/phage.2024.0050)
  MASH screen against ICTV-classified dsDNA phage genomes to find the closest
  relatives, then BLASTn intergenomic similarity following the ICTV
  genus (70%) and species (95%) demarcation thresholds. The 95% species
  boundary is the same one PhageFlow already uses for dereplication in
  Module 06 (Turner et al. 2021, Arch Virol 166:2633), so the two stages are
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
    log_step, log_info, log_ok, log_warn, console, is_compact, log_completion,
)
from phageflow.utils.tools import check_tool, run_silent, mkdirs
from phageflow.utils.tsv import summary_is_final, upsert_aggregate, write_row_tsv

STEP = "10_taxonomy"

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
    log_f       = cfg.log_file(sample_id, f"{candidate_id}_taxonomy")

    if not is_compact():
        log_step(f"Module 10 — taxonomy  [{candidate_id}]")

    if not genome.exists():
        log_warn(f"  Genome not found: {genome}")
        return summary_tsv
    if not force and summary_is_final(summary_tsv):
        log_info("  Already classified — skipping  (--force to re-run)")
        return summary_tsv

    tc = getattr(cfg, "taxonomy", None)
    if not getattr(tc, "taxmyphage", True):
        log_info("  taxmyPHAGE disabled in config — skipping")
        return summary_tsv

    active_warnings: list[str] = []
    result = _run_taxmyphage(genome, candidate_id, out_dir, cfg, log_f, force,
                             active_warnings)

    # Recover a family-level call from geNomad (Module 05) when taxmyPHAGE could
    # not resolve one — common for ssDNA families (Inoviridae, Microviridae) and
    # genomes with no close ICTV relative.
    from phageflow.modules.quality import read_candidate_genomad_family
    genomad_family = read_candidate_genomad_family(cfg, sample_id).get(candidate_id, "")
    family_source = _fill_family_from_genomad(result["ranks"], genomad_family)
    if family_source == "genomad":
        log_info(f"  family '{result['ranks']['family']}' from geNomad "
                 "(taxmyPHAGE left it unresolved)")

    row = {
        "sample_id":    sample_id,
        "candidate_id": candidate_id,
        "status":       result["status"],
        **{r: result["ranks"].get(r, "") for r in _RANKS},
        "family_source": family_source,
        "full_classification": result.get("full", ""),
        "message":      result.get("message", ""),
    }

    write_row_tsv(summary_tsv, _HEADERS, row)
    upsert_aggregate(cfg.reports(STEP) / "taxonomy_aggregate.tsv", _HEADERS, row)

    compact_summary = (f"{row.get('genus') or '—'} / {row.get('species') or '—'}  "
                       f"({row['status']})")
    log_completion(candidate_id, compact_summary,
                   lambda: _print_panel(candidate_id, rpt_dir, row, active_warnings))

    if not is_compact():
        log_step(f"Module 10 completed ✓  [{candidate_id}]")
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
    # -f: taxmyPHAGE silently *skips* any genome whose Results_per_genome/<id>
    # folder already exists ("Ignoring <id>") and then writes an empty summary,
    # so without it a `--force` re-run produced no classification at all.
    # PhageFlow's own summary check above already decides whether to re-run.
    cmd = ["taxmyphage", "run",
           "-i", str(genome),
           "-o", str(out_dir),
           "-t", str(cfg.threads),
           "-p", candidate_id,
           "-f"]
    if db:
        if not Path(db).exists():
            log_warn("  [taxmyPHAGE] configured database not found — skipping")
            active_warnings.append("taxmyphage database not found — taxonomy skipped")
            return {**empty, "status": "missing_db"}
        cmd += ["-db", str(db)]

    # Never parse a summary left over from an earlier run.
    (out_dir / "Summary_taxonomy.tsv").unlink(missing_ok=True)
    try:
        run_silent(cmd, log_file=log_f, check=True)
    except Exception as e:  # noqa: BLE001 — reported, not fatal for the pipeline
        # taxmyPHAGE reports "no close ICTV relative" *inside* a normal summary
        # (Genus=New_genus, "No hits were found…"), so a non-zero exit is a real
        # failure (missing DB, crash) — never a biological "unclassified" call.
        code = getattr(e, "returncode", "?")
        log_warn(f"  [taxmyPHAGE] failed (exit {code}) — see {log_f}")
        active_warnings.append(f"taxmyphage failed — see {log_f}")
        return {**empty, "status": "error"}

    parsed = _parse_summary(out_dir, genome)
    if parsed["status"] in ("ok", "novel_species", "novel_genus"):
        g = parsed["ranks"].get("genus", "") or "—"
        s = parsed["ranks"].get("species", "") or "—"
        log_ok(f"  [taxmyPHAGE] genus={g}  species={s}  ({parsed['status']})")
    else:
        log_warn(f"  [taxmyPHAGE] no usable summary ({parsed['status']})")
        active_warnings.append(f"taxmyphage produced no usable summary ({parsed['status']})")
    return parsed


# Values taxmyPHAGE writes when a rank is not resolved. They must not be
# reported as taxa (e.g. the manifest would otherwise name a candidate
# "New_genus sp. …"); novelty is carried by ``status`` instead.
_PLACEHOLDERS = {"", "nan", "unknown", "not defined yet", "new_genus", "new_species"}

def _is_new_name_species(species: str) -> bool:
    """True for taxmyPHAGE's "<Genus> new_name" / "new_name" species placeholder."""
    s = (species or "").strip().lower()
    return s == "new_name" or s.endswith(" new_name")


def clean_rank(value) -> str:
    """Return *value* stripped, or "" when it is a taxmyPHAGE placeholder.

    Also used by downstream readers (therapeutic, manifest) so summaries written
    before placeholders were normalised are interpreted consistently.
    """
    v = (value or "").strip()
    return "" if v.lower() in _PLACEHOLDERS else v


def _fill_family_from_genomad(ranks: dict, genomad_family: str) -> str:
    """Backfill the family rank from geNomad when taxmyPHAGE left it empty.

    taxmyPHAGE only resolves family for dsDNA genomes with a close ICTV relative;
    for a ``novel_genus`` call (ssDNA Inoviridae/Microviridae, or no hit) it
    reports no family at all. geNomad (Module 05) usually still provides a
    lineage-level family, which is more useful to the scorecard and manifest than
    a blank. Mutates *ranks* in place and returns the provenance of the family:
    ``"taxmyphage"`` (already resolved), ``"genomad"`` (backfilled), or ``""``
    (neither tool resolved one). The genus/species status is never changed — the
    family is informative only.
    """
    if ranks.get("family"):
        return "taxmyphage"
    fam = clean_rank(genomad_family)
    if fam:
        ranks["family"] = fam
        return "genomad"
    return ""


# Characters taxmyPHAGE replaces with "_" in genome ids (actions.py).
_ID_UNSAFE = " /|:()[]{}<>#%&+$="


def _sanitize_id(seq_id: str) -> str:
    for ch in _ID_UNSAFE:
        seq_id = seq_id.replace(ch, "_")
    return seq_id


def _longest_record_id(genome: Path) -> str:
    """Id of the longest record in *genome* (taxmyPHAGE classifies each record)."""
    best_id, best_len, cur_id, cur_len = "", -1, "", 0
    try:
        with open(genome) as f:
            for line in f:
                if line.startswith(">"):
                    if cur_id and cur_len > best_len:
                        best_id, best_len = cur_id, cur_len
                    parts = line[1:].split()
                    cur_id, cur_len = (parts[0] if parts else ""), 0
                else:
                    cur_len += len(line.strip())
        if cur_id and cur_len > best_len:
            best_id = cur_id
    except OSError:
        return ""
    return best_id


def _parse_summary(out_dir: Path, genome: Path | None = None) -> dict:
    """Parse taxmyPHAGE ``Summary_taxonomy.tsv`` into one per-candidate call.

    The file has one row per FASTA record (a fragmented candidate yields several);
    the row of the longest record is used. Header (v0.3.x, written by pandas with
    an unnamed index column)::

        <idx>  Genome  Realm … Subfamily  Genus  Species  Full_taxonomy  Message

    ``status`` is ``ok`` (genus resolved), ``novel_species`` (genus resolved, no
    species), ``novel_genus`` (no genus — includes "No hits were found"), or a
    failure state (``no_output`` / ``parse_error`` / ``empty``).
    """
    out_dir = Path(out_dir)
    top = out_dir / "Summary_taxonomy.tsv"
    candidates = [top] if top.exists() else sorted(out_dir.rglob("*Summary_taxonomy.tsv"))
    if not candidates:
        return {"status": "no_output", "ranks": {}, "full": "", "message": ""}

    try:
        with open(candidates[0], newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
    except (OSError, csv.Error):
        return {"status": "parse_error", "ranks": {}, "full": "", "message": ""}
    if not rows:
        return {"status": "empty", "ranks": {}, "full": "", "message": ""}

    row = rows[0]
    if genome is not None and len(rows) > 1:
        want = _longest_record_id(Path(genome))
        for r in rows:
            gid = (r.get("Genome") or "").strip()
            if want and gid in (want, _sanitize_id(want)):
                row = r
                break

    # Normalise headers: lower-case, underscores → spaces.
    norm = {(k or "").lower().replace("_", " ").strip(): k for k in row}

    def _get(*names) -> str:
        for n in names:
            key = norm.get(n)
            if key is not None:
                return (row.get(key) or "").strip()
        return ""

    raw = {r: _get(r) for r in _RANKS}
    ranks = {r: clean_rank(v) for r, v in raw.items()}
    # taxmyPHAGE writes "<Genus> new_name" in the Species column when the query
    # falls inside a known genus but is a *new species* (classify.py
    # current_genus_new_species). That is a novelty placeholder, not an assigned
    # ICTV species, so it must not be reported as a species or counted as "ok".
    if _is_new_name_species(ranks["species"]):
        ranks["species"] = ""
    if not ranks["genus"]:
        status = "novel_genus"
    elif not ranks["species"]:
        status = "novel_species"
    else:
        status = "ok"
    full = _get("full taxonomy", "full classification", "classification")
    message = _get("message", "note")
    return {"status": status, "ranks": ranks, "full": full, "message": message}


# ── Output ─────────────────────────────────────────────────────────────────────

_HEADERS = (
    ["sample_id", "candidate_id", "status"]
    + list(_RANKS)
    + ["family_source", "full_classification", "message"]
)


def _print_panel(candidate_id, rpt_dir, row, active_warnings) -> None:
    genus   = row.get("genus") or "—"
    species = row.get("species") or "—"
    family  = row.get("family") or "—"
    status_txt = {
        "ok": "classified",
        "novel_species": "new species (genus known)",
        "novel_genus": "new genus / no close ICTV relative",
    }.get(row.get("status", ""), row.get("status", ""))
    lines = [
        "[bold]ICTV taxonomy (taxmyPHAGE)[/bold]",
        f"  [cyan]Family  :[/cyan] {family}",
        f"  [cyan]Genus   :[/cyan] [bold]{genus}[/bold]",
        f"  [cyan]Species :[/cyan] [bold]{species}[/bold]",
        f"  [cyan]Status  :[/cyan] {status_txt}",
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
