"""PhageFlow Module 08 — Resistance, virulence and defense element screening.

Goal: parse Pharokka (sequence-based) outputs to identify AMR genes, virulence
factors, anti-CRISPR proteins, defense systems, and toxin-antitoxin systems in
annotation-ready phage genomes.

No additional tools are required — all data is parsed from existing annotation
outputs produced by Module 07 (annotate.py).

Data sources
------------
Pharokka (sequence-based, MMseqs2):
  _cds_final_merged_output.tsv  : per-CDS CARD and VFDB hits + PHROG category
    CARD columns : CARD_hit, CARD_alnScore, CARD_seqIdentity, CARD_eVal,
                   ARO_Accession, CARD_short_name, AMR_Gene_Family,
                   Drug_Class, Resistance_Mechanism
    VFDB columns : vfdb_hit, vfdb_alnScore, vfdb_seqIdentity, vfdb_eVal,
                   vfdb_short_name, vfdb_description, vfdb_species
    PHROG columns: phrog, annot, category  (functional classification)

Anti-CRISPR / defense / toxin-antitoxin (PHROG-based)
-----------------------------------------------------
These three signals come from Pharokka's PHROG functional annotation rather
than a dedicated structural search. Anti-CRISPR and anti-defense proteins fall
under the PHROG "moron, auxiliary metabolic gene and host takeover" category
(Terzian et al. 2021, Nucleic Acids Res 49:D92); candidate CDS are identified
by that category plus keyword matching on the product text. Sensitivity is
lower than a dedicated structural search (Foldseek/DefenseFinder/NetFlax), so
these hits are reported at LOW confidence and clearly labelled "PHROG keyword".
The dedicated tools (AcrFinder — Yi et al. 2020 NAR; DefenseFinder — Tesson
et al. 2022 Nat Commun; NetFlax — Ernits et al. 2023 PNAS) each require a
dedicated environment and are intentionally not used here.

AMR in phages
-------------
Phages can carry and mobilise AMR genes via generalised transduction
(Colomer-Lluch et al. 2011, Antimicrob Agents Chemother 55:4247;
 Enright et al. 2002, Proc Natl Acad Sci 99:7687).
AMR detection in phage genomes is a biosafety screening step — the presence
of an AMR gene is a red flag for therapeutic use.

Anti-CRISPR proteins
--------------------
Anti-CRISPR (Acr) proteins inhibit CRISPR-Cas immune systems in bacterial
hosts. They are relevant for phage therapy (phage resistance to host immunity)
and for understanding phage-host dynamics.
Bondy-Denomy et al. 2013 (Nature 493:429); Pawluk et al. 2016 (Cell 167:1829).

Defense / anti-defense systems
------------------------------
Anti-defense and host-takeover proteins are reported as context for phage-host
interaction interpretation, identified from the PHROG host-takeover category
and product keywords (anti-restriction, abortive infection, etc.).

Toxin-antitoxin
---------------
TA systems in phage genomes can contribute to addiction modules and host
manipulation. Identified here by PHROG product keywords (toxin / antitoxin /
addiction module) at LOW confidence.
"""

from __future__ import annotations
import csv
from pathlib import Path

from rich.panel import Panel
from rich.progress import (
    Progress, SpinnerColumn, TextColumn,
    BarColumn, MofNCompleteColumn, TimeElapsedColumn,
)

from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_detail, log_ok, log_warn, console,
    is_compact, log_completion,
)
from phageflow.utils.tools import mkdirs
from phageflow.utils.tsv import upsert_aggregate, write_row_tsv

STEP = "08_resistance"

# Confidence thresholds for reporting
_EVALUE_THRESH    = 1e-5   # sequence-based (Pharokka CARD/VFDB)

# ── PHROG-based anti-CRISPR / defense / toxin-antitoxin keyword sets ──────────
# These signals come from Pharokka's PHROG functional annotation (no dedicated
# structural search). The host-takeover PHROG category collects anti-CRISPR and
# anti-defense proteins (Terzian et al. 2021, Nucleic Acids Res 49:D92).
_HOST_TAKEOVER_CAT = ("host takeover", "moron")   # PHROG category substrings
_ACR_KEYWORDS = (
    "anti-crispr", "anti crispr", "anticrispr", "anti_crispr",
)
_DEFENSE_KEYWORDS = (
    "anti-restriction", "antirestriction", "anti-defense", "anti-defence",
    "abortive infection", "abi ", "restriction-modification",
    "dnd system", "brex", "retron", "thoeris",
)
_TA_KEYWORDS = (
    "antitoxin", "anti-toxin", "toxin-antitoxin", "addiction module",
    "toxin ", "toxin/", " toxin",
)


def run(
    cfg:          Config,
    sample_id:    str,
    candidate_id: str,
    force:        bool = False,
) -> Path:
    """Screen a single annotation-ready candidate for resistance and virulence.

    Parses Pharokka outputs from Module 07.
    No external tools required.

    Parameters
    ----------
    candidate_id : stem of the candidate FASTA (e.g. {sample}_candidate_001)

    Returns
    -------
    Path to resistance_summary.tsv
    """
    # Scoped by sample: candidate IDs are numbered per sample.
    out_dir = cfg.results(STEP) / sample_id / candidate_id
    rpt_dir = cfg.reports(STEP) / sample_id / candidate_id
    mkdirs(out_dir, rpt_dir)

    summary_tsv = rpt_dir / f"{candidate_id}_resistance_summary.tsv"

    if not is_compact():
        log_step(f"Module 08 — resistance screening  [{candidate_id}]")

    if summary_tsv.exists() and not force:
        log_info("  Already screened — skipping  (--force to re-run)")
        return summary_tsv

    # Locate annotation outputs
    ann_dir = cfg.results("07_annotation") / sample_id / candidate_id
    if not ann_dir.exists():
        legacy = cfg.results("07_annotation") / candidate_id   # legacy layout (before per-sample scoping)
        if (legacy / "pharokka").exists():
            ann_dir = legacy
    pharokka_dir = ann_dir / "pharokka"

    if not ann_dir.exists():
        log_warn(
            f"  Annotation directory not found: {ann_dir}. "
            "Run annotate module first."
        )
        return summary_tsv

    active_warnings: list[str] = []

    with Progress(
        SpinnerColumn(spinner_name="dots2"),
        TextColumn("[bold cyan]{task.description:<60}"),
        BarColumn(bar_width=20, complete_style="cyan", finished_style="green"),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
        console=console,
        transient=True,
    ) as progress:
        task = progress.add_task("Initializing...", total=5)

        # ── Step 1: AMR (CARD) ────────────────────────────────────────────────
        progress.update(task, description="[1/5] AMR screening (CARD — Pharokka seq)")
        amr_hits = _screen_amr(pharokka_dir, candidate_id)
        progress.advance(task)

        # ── Step 2: Virulence (VFDB) ──────────────────────────────────────────
        progress.update(task, description="[2/5] Virulence factors (VFDB — Pharokka seq)")
        vf_hits = _screen_virulence(pharokka_dir, candidate_id)
        progress.advance(task)

        # ── Step 3: Anti-CRISPR ───────────────────────────────────────────────
        progress.update(task, description="[3/5] Anti-CRISPR proteins (PHROG keyword)")
        acr_hits = _screen_acr(pharokka_dir, candidate_id)
        progress.advance(task)

        # ── Step 4: Defense systems ───────────────────────────────────────────
        progress.update(task, description="[4/5] Defense / anti-defense (PHROG keyword)")
        defense_hits = _screen_defense(pharokka_dir, candidate_id)
        progress.advance(task)

        # ── Step 5: Toxin-antitoxin ───────────────────────────────────────────
        progress.update(task, description="[5/5] Toxin-antitoxin systems (PHROG keyword)")
        ta_hits = _screen_netflax(pharokka_dir, candidate_id)
        progress.advance(task)

    # ── Log findings ──────────────────────────────────────────────────────────
    # In compact mode the per-category lines are suppressed (one summary line per
    # candidate instead); active_warnings must still be collected, so run the
    # findings pass either way and only gate its console output.
    _log_findings("AMR (CARD)",      amr_hits,     active_warnings, flag=True,  quiet=is_compact())
    _log_findings("Virulence (VFDB)", vf_hits,     active_warnings, flag=True,  quiet=is_compact())
    _log_findings("Anti-CRISPR",     acr_hits,     active_warnings, flag=False, quiet=is_compact())
    _log_findings("Defense systems", defense_hits, active_warnings, flag=False, quiet=is_compact())
    _log_findings("Toxin-antitoxin", ta_hits,      active_warnings, flag=False, quiet=is_compact())

    # ── Write outputs ─────────────────────────────────────────────────────────
    _write_detail_tsvs(
        out_dir, candidate_id,
        amr_hits, vf_hits, acr_hits, defense_hits, ta_hits,
    )
    _write_summary_tsv(
        summary_tsv, candidate_id, sample_id,
        amr_hits, vf_hits, acr_hits, defense_hits, ta_hits,
    )
    _update_aggregate_tsv(
        cfg.reports(STEP) / "resistance_aggregate.tsv",
        candidate_id, sample_id,
        amr_hits, vf_hits, acr_hits, defense_hits, ta_hits,
    )

    biosafety = "YES" if (amr_hits or vf_hits) else "NO"
    compact_summary = (f"biosafety={biosafety}  AMR={len(amr_hits)} "
                       f"VF={len(vf_hits)} ACR={len(acr_hits)} "
                       f"def={len(defense_hits)} TA={len(ta_hits)}")
    log_completion(
        candidate_id, compact_summary,
        lambda: _print_completion_panel(
            candidate_id, out_dir, rpt_dir,
            amr_hits, vf_hits, acr_hits, defense_hits, ta_hits,
            active_warnings),
        warn=bool(amr_hits or vf_hits),
    )

    if not is_compact():
        log_step(f"Module 08 completed ✓  [{candidate_id}]")
    return summary_tsv


# ── AMR screening ─────────────────────────────────────────────────────────────

def _screen_amr(pharokka_dir: Path, candidate_id: str) -> list[dict]:
    """Parse CARD hits from Pharokka (sequence-based MMseqs2).

    Returns a list with one entry per CDS carrying a CARD hit.
    """
    hits: dict[str, dict] = {}

    # Pharokka sequence-based CARD hits
    merged = pharokka_dir / f"{candidate_id}_cds_final_merged_output.tsv"
    if merged.exists():
        with open(merged, newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                card_hit = (row.get("CARD_hit") or "").strip()
                if not card_hit or card_hit.lower() in ("none", ""):
                    continue
                try:
                    evalue = float(row.get("CARD_eVal") or 1)
                except ValueError:
                    evalue = 1.0
                if evalue > _EVALUE_THRESH:
                    continue
                cds_id = (row.get("gene") or row.get("locus_tag") or "").strip()
                hits[cds_id] = {
                    "cds_id":     cds_id,
                    "hit":        card_hit,
                    "short_name": (row.get("CARD_short_name") or "").strip(),
                    "aro":        (row.get("ARO_Accession") or "").strip(),
                    "gene_family": (row.get("AMR_Gene_Family") or "").strip(),
                    "drug_class": (row.get("Drug_Class") or "").strip(),
                    "mechanism":  (row.get("Resistance_Mechanism") or "").strip(),
                    "evalue":     str(evalue),
                    "pident":     (row.get("CARD_seqIdentity") or "").strip(),
                    "source":     "pharokka_seq",
                    "confidence": "medium",
                    "database":   "CARD",
                }

    return list(hits.values())


# ── Virulence screening ───────────────────────────────────────────────────────

def _screen_virulence(pharokka_dir: Path, candidate_id: str) -> list[dict]:
    """Parse VFDB hits from Pharokka (sequence-based MMseqs2)."""
    hits: dict[str, dict] = {}

    # Pharokka sequence-based VFDB hits
    merged = pharokka_dir / f"{candidate_id}_cds_final_merged_output.tsv"
    if merged.exists():
        with open(merged, newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                vf_hit = (row.get("vfdb_hit") or "").strip()
                if not vf_hit or vf_hit.lower() in ("none", ""):
                    continue
                try:
                    evalue = float(row.get("vfdb_eVal") or 1)
                except ValueError:
                    evalue = 1.0
                if evalue > _EVALUE_THRESH:
                    continue
                cds_id = (row.get("gene") or row.get("locus_tag") or "").strip()
                hits[cds_id] = {
                    "cds_id":      cds_id,
                    "hit":         vf_hit,
                    "short_name":  (row.get("vfdb_short_name") or "").strip(),
                    "description": (row.get("vfdb_description") or "").strip(),
                    "species":     (row.get("vfdb_species") or "").strip(),
                    "evalue":      str(evalue),
                    "pident":      (row.get("vfdb_seqIdentity") or "").strip(),
                    "source":      "pharokka_seq",
                    "confidence":  "medium",
                    "database":    "VFDB",
                }

    return list(hits.values())


# ── PHROG-based helpers for ACR / defense / toxin-antitoxin ──────────────────

def _iter_pharokka_cds(pharokka_dir: Path, candidate_id: str):
    """Yield (locus, annot, annot_lower, category_lower, phrog) per CDS from the
    Pharokka merged output table. Empty generator if the table is absent."""
    merged = pharokka_dir / f"{candidate_id}_cds_final_merged_output.tsv"
    if not merged.exists():
        return
    with open(merged, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            locus = (row.get("gene") or row.get("locus_tag") or "").strip()
            annot = (row.get("annot") or row.get("product") or "").strip()
            cat   = (row.get("category") or "").strip()
            phrog = (row.get("phrog") or "").strip()
            yield locus, annot, annot.lower(), cat.lower(), phrog


def _screen_acr(pharokka_dir: Path, candidate_id: str) -> list[dict]:
    """Identify candidate anti-CRISPR CDS from Pharokka PHROG annotation.

    PHROG-keyword screen (LOW confidence): anti-CRISPR proteins fall under the
    host-takeover PHROG category and are flagged by product keywords. This is a
    sensitivity trade-off vs a dedicated structural search (AcrFinder — Yi et
    al. 2020, NAR), which needs a dedicated environment.
    """
    hits = []
    for locus, annot, annot_l, cat_l, phrog in _iter_pharokka_cds(pharokka_dir, candidate_id):
        if not locus:
            continue
        if any(k in annot_l for k in _ACR_KEYWORDS):
            hits.append({
                "cds_id":     locus,
                "acr_id":     "",
                "hit":        annot,
                "short_name": annot,
                "family":     "",
                "phrog":      phrog,
                "category":   cat_l,
                "confidence": "low",
                "source":     "pharokka_phrog",
                "database":   "PHROG keyword",
            })
    return hits


def _screen_defense(pharokka_dir: Path, candidate_id: str) -> list[dict]:
    """Identify candidate defense / anti-defense CDS from Pharokka PHROG annotation.

    PHROG-keyword screen (LOW confidence): CDS in the host-takeover PHROG
    category, or whose product matches anti-defense keywords. A dedicated
    structural search (DefenseFinder — Tesson et al. 2022, Nat Commun) needs a
    dedicated environment and is intentionally not used.
    """
    hits = []
    for locus, annot, annot_l, cat_l, phrog in _iter_pharokka_cds(pharokka_dir, candidate_id):
        if not locus:
            continue
        # Exclude pure anti-CRISPR (reported separately) and toxin-antitoxin.
        if any(k in annot_l for k in _ACR_KEYWORDS):
            continue
        kw_hit  = any(k in annot_l for k in _DEFENSE_KEYWORDS)
        cat_hit = any(c in cat_l for c in _HOST_TAKEOVER_CAT)
        if kw_hit or (cat_hit and annot_l not in ("", "hypothetical protein", "unknown function")):
            hits.append({
                "cds_id":     locus,
                "hit":        annot or "host-takeover (PHROG)",
                "short_name": annot,
                "phrog":      phrog,
                "category":   cat_l,
                "confidence": "low",
                "source":     "pharokka_phrog",
                "database":   "PHROG keyword",
            })
    return hits


def _screen_netflax(pharokka_dir: Path, candidate_id: str) -> list[dict]:
    """Identify candidate toxin-antitoxin CDS from Pharokka PHROG annotation.

    PHROG-keyword screen (LOW confidence): product matches toxin / antitoxin /
    addiction-module keywords. A dedicated structural search (NetFlax — Ernits
    et al. 2023, PNAS) needs a dedicated environment and is not used here.
    """
    hits = []
    for locus, annot, annot_l, cat_l, phrog in _iter_pharokka_cds(pharokka_dir, candidate_id):
        if not locus:
            continue
        if any(k in annot_l for k in _TA_KEYWORDS):
            hits.append({
                "cds_id":     locus,
                "hit":        annot,
                "short_name": annot,
                "phrog":      phrog,
                "category":   cat_l,
                "confidence": "low",
                "source":     "pharokka_phrog",
                "database":   "PHROG keyword",
            })
    return hits


# ── Logging ───────────────────────────────────────────────────────────────────

def _log_findings(
    label:           str,
    hits:            list[dict],
    active_warnings: list[str],
    flag:            bool,
    quiet:           bool = False,
) -> None:
    """Log a category's findings. *quiet* suppresses the console lines (compact
    mode) while still collecting ``active_warnings`` so the safety summary is
    never lost."""
    if not hits:
        if not quiet:
            log_ok(f"  [{label}] no hits detected")
        return
    n = len(hits)
    if flag:
        msg = f"{n} {label} hit(s) detected — review before therapeutic use"
        if not quiet:
            log_warn(f"  ⚠ {msg}")
        active_warnings.append(msg)
        # Per-hit lines are verbose-only; the summary above and the panel below
        # already enumerate them, so NORMAL output stays uncluttered.
        for h in hits:
            name = h.get("short_name") or h.get("hit") or h.get("acr_id") or "?"
            conf = h.get("confidence", "")
            log_detail(f"    {h.get('cds_id','')} → {name} [{conf}]")
    else:
        if not quiet:
            log_ok(f"  [{label}] {n} hit(s) detected")
        for h in hits:
            name = h.get("short_name") or h.get("hit") or h.get("acr_id") or "?"
            conf = h.get("confidence", "")
            log_detail(f"    {h.get('cds_id','')} → {name} [{conf}]")


# ── Output writers ────────────────────────────────────────────────────────────

def _write_detail_tsvs(
    out_dir:      Path,
    candidate_id: str,
    amr_hits:     list[dict],
    vf_hits:      list[dict],
    acr_hits:     list[dict],
    defense_hits: list[dict],
    ta_hits:      list[dict],
) -> None:
    """Write per-category detail TSVs."""
    _write_tsv(
        out_dir / f"{candidate_id}_amr.tsv",
        amr_hits,
        ["cds_id", "hit", "short_name", "aro", "gene_family",
         "drug_class", "mechanism", "evalue", "pident", "confidence", "source", "database"],
    )
    _write_tsv(
        out_dir / f"{candidate_id}_virulence.tsv",
        vf_hits,
        ["cds_id", "hit", "short_name", "description", "species",
         "evalue", "pident", "confidence", "source", "database"],
    )
    _write_tsv(
        out_dir / f"{candidate_id}_acr.tsv",
        acr_hits,
        ["cds_id", "hit", "phrog", "category", "confidence", "source", "database"],
    )
    _write_tsv(
        out_dir / f"{candidate_id}_defense.tsv",
        defense_hits,
        ["cds_id", "hit", "phrog", "category", "confidence", "source", "database"],
    )
    _write_tsv(
        out_dir / f"{candidate_id}_toxin_antitoxin.tsv",
        ta_hits,
        ["cds_id", "hit", "phrog", "category", "confidence", "source", "database"],
    )


def _write_tsv(path: Path, rows: list[dict], headers: list[str]) -> None:
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=headers, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


_SUMMARY_HEADERS = [
    "candidate_id", "sample_id",
    "n_amr", "n_amr_high_conf",
    "n_virulence", "n_virulence_high_conf",
    "n_acr", "n_defense", "n_toxin_antitoxin",
    "biosafety_flag",
]


def _summary_row(
    candidate_id: str,
    sample_id:    str,
    amr_hits:     list[dict],
    vf_hits:      list[dict],
    acr_hits:     list[dict],
    defense_hits: list[dict],
    ta_hits:      list[dict],
) -> dict:
    n_amr_high = sum(1 for h in amr_hits if h.get("confidence") == "high")
    n_vf_high  = sum(1 for h in vf_hits  if h.get("confidence") == "high")
    return {
        "candidate_id":          candidate_id,
        "sample_id":             sample_id,
        "n_amr":                 str(len(amr_hits)),
        "n_amr_high_conf":       str(n_amr_high),
        "n_virulence":           str(len(vf_hits)),
        "n_virulence_high_conf": str(n_vf_high),
        "n_acr":                 str(len(acr_hits)),
        "n_defense":             str(len(defense_hits)),
        "n_toxin_antitoxin":     str(len(ta_hits)),
        "biosafety_flag":        "YES" if (amr_hits or vf_hits) else "NO",
    }


def _write_summary_tsv(
    path:         Path,
    candidate_id: str,
    sample_id:    str,
    amr_hits:     list[dict],
    vf_hits:      list[dict],
    acr_hits:     list[dict],
    defense_hits: list[dict],
    ta_hits:      list[dict],
) -> None:
    row = _summary_row(candidate_id, sample_id, amr_hits, vf_hits,
                       acr_hits, defense_hits, ta_hits)
    write_row_tsv(path, _SUMMARY_HEADERS, row)


def _update_aggregate_tsv(
    path:         Path,
    candidate_id: str,
    sample_id:    str,
    amr_hits:     list[dict],
    vf_hits:      list[dict],
    acr_hits:     list[dict],
    defense_hits: list[dict],
    ta_hits:      list[dict],
) -> None:
    row = _summary_row(candidate_id, sample_id, amr_hits, vf_hits,
                       acr_hits, defense_hits, ta_hits)
    upsert_aggregate(path, _SUMMARY_HEADERS, row)


# ── Completion panel ──────────────────────────────────────────────────────────

def _print_completion_panel(
    candidate_id: str,
    out_dir:      Path,
    rpt_dir:      Path,
    amr_hits:     list[dict],
    vf_hits:      list[dict],
    acr_hits:     list[dict],
    defense_hits: list[dict],
    ta_hits:      list[dict],
    active_warnings: list[str],
) -> None:
    flag = "[bold red]⚠ YES[/bold red]" if (amr_hits or vf_hits) else "[bold green]✓ NO[/bold green]"

    def _hit_lines(hits: list[dict], name_key: str) -> list[str]:
        lines = []
        for h in hits[:5]:  # show max 5
            name = h.get(name_key) or h.get("hit") or h.get("acr_id") or "?"
            conf = h.get("confidence", "")
            lines.append(f"    [dim]{h.get('cds_id','')}[/dim] → {name} [{conf}]")
        if len(hits) > 5:
            lines.append(f"    [dim]... and {len(hits)-5} more[/dim]")
        return lines

    lines = [
        f"  [cyan]Biosafety flag    :[/cyan] {flag}",
        f"  [cyan]AMR genes (CARD)  :[/cyan] {len(amr_hits)}"
        + (f"  [dim](high={sum(1 for h in amr_hits if h.get('confidence')=='high')})[/dim]" if amr_hits else ""),
        *_hit_lines(amr_hits, "short_name"),
        f"  [cyan]Virulence (VFDB)  :[/cyan] {len(vf_hits)}"
        + (f"  [dim](high={sum(1 for h in vf_hits if h.get('confidence')=='high')})[/dim]" if vf_hits else ""),
        *_hit_lines(vf_hits, "short_name"),
        f"  [cyan]Anti-CRISPR (ACR) :[/cyan] {len(acr_hits)}",
        *_hit_lines(acr_hits, "acr_id"),
        f"  [cyan]Defense systems   :[/cyan] {len(defense_hits)}",
        f"  [cyan]Toxin-antitoxin   :[/cyan] {len(ta_hits)}",
        "",
        "[bold]Output files[/bold]",
        f"  AMR      : {out_dir}/{candidate_id}_amr.tsv",
        f"  Virulence: {out_dir}/{candidate_id}_virulence.tsv",
        f"  ACR      : {out_dir}/{candidate_id}_acr.tsv",
        f"  Summary  : {rpt_dir}/{candidate_id}_resistance_summary.tsv",
    ]
    if active_warnings:
        lines += ["", "[bold yellow]Warnings[/bold yellow]"]
        lines += [f"  [yellow]⚠ {w}[/yellow]" for w in active_warnings]

    console.print(Panel(
        "\n".join(lines),
        title=f"[bold cyan]Resistance screening — {candidate_id}[/bold cyan]",
        border_style="cyan", padding=(0, 2), width=120,
    ))
