"""Module 12 — therapeutic suitability scorecard.

Synthesises the signals PhageFlow already computes (lifestyle, resistance,
quality, taxonomy) into a single, auditable per-candidate verdict on whether a
recovered genome is a plausible phage-therapy candidate. It adds **no new
external tools or databases** — it only reads the run-level aggregate tables and
the candidate FASTA header, so it is fast and always available.

Rationale
---------
Genome-based screening of therapeutic candidates follows a well-established
set of exclusion criteria (e.g. Philipson et al. 2018; Hatfull et al. 2022;
recent selection reviews): a candidate should be **strictly lytic** (no
lysogeny), carry **no antimicrobial-resistance genes** and **no virulence
factors / toxins**, and ideally be a **complete, taxonomically placeable**
genome. Each of these is already measured by an upstream module; this module
makes the combined decision explicit and traceable rather than leaving it to
manual cross-referencing of four separate TSVs.

The verdict is one of:

  PASS    — strictly lytic, no AMR, no virulence, genome complete enough.
  REVIEW  — no hard safety failure, but one or more cautions (uncertain
            lifestyle, incomplete genome, unclassified taxonomy, toxin-antitoxin
            or defense/anti-defense systems worth inspecting).
  FAIL    — a hard exclusion criterion is violated (temperate/lysogenic, or
            AMR/virulence genes present).

This is decision support, not a clinical decision. Lysogeny and host range must
still be confirmed experimentally before any therapeutic use.
"""
from __future__ import annotations

import csv
from pathlib import Path

from rich.panel import Panel

from phageflow.utils.config import Config
from phageflow.utils.logger import console, log_info, log_step, log_warn
from phageflow.utils.tools import mkdirs

STEP = "12_therapeutic"

_VERDICT_PASS   = "PASS"
_VERDICT_REVIEW = "REVIEW"
_VERDICT_FAIL   = "FAIL"


# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:       Config,
    sample_id: str,
    genome:    Path,
    force:     bool = False,
) -> Path:
    """Score a single annotation-ready candidate for therapeutic suitability.

    Parameters
    ----------
    genome : nucleotide FASTA of one candidate (annotation_ready/phages/*.fasta)

    Returns
    -------
    Path to the per-candidate ``therapeutic_summary.tsv``.
    """
    genome       = Path(genome)
    candidate_id = genome.stem

    rpt_dir = cfg.reports(STEP) / sample_id / candidate_id
    mkdirs(rpt_dir)

    summary_tsv = rpt_dir / f"{candidate_id}_therapeutic_summary.tsv"

    log_step(f"Module 12 — therapeutic suitability  [{candidate_id}]")

    tc = getattr(cfg, "therapeutic", None)
    if tc is not None and not getattr(tc, "enabled", True):
        log_info("  therapeutic scorecard disabled in config — skipping")
        return summary_tsv

    if summary_tsv.exists() and not force:
        log_info("  Already scored — skipping  (--force to re-run)")
        return summary_tsv

    if not genome.exists():
        log_warn(f"  Genome not found: {genome}")
        return summary_tsv

    # ── Gather upstream signals ─────────────────────────────────────────────
    life = _lookup(cfg.reports("08_lifestyle") / "lifestyle_aggregate.tsv",
                   sample_id, candidate_id)
    res  = _lookup(cfg.reports("07_resistance") / "resistance_aggregate.tsv",
                   sample_id, candidate_id)
    tax  = _lookup(cfg.reports("09_taxonomy") / "taxonomy_aggregate.tsv",
                   sample_id, candidate_id)
    cdef = _lookup(cfg.reports("10_counterdefense") / "counterdefense_aggregate.tsv",
                   sample_id, candidate_id)
    rbp  = _lookup(cfg.reports("11_rbp") / "rbp_aggregate.tsv",
                   sample_id, candidate_id)
    qual = _parse_header(genome)

    row = _score(cfg, sample_id, candidate_id, life, res, tax, qual, cdef, rbp)

    _write_summary(summary_tsv, row)
    _update_aggregate(cfg.reports(STEP) / "therapeutic_aggregate.tsv", row)
    _print_panel(candidate_id, rpt_dir, row)
    return summary_tsv


# ── Scoring ─────────────────────────────────────────────────────────────────

def _score(cfg, sample_id, candidate_id, life, res, tax, qual, cdef=None, rbp=None) -> dict:
    cdef = cdef or {}
    rbp = rbp or {}
    tc = getattr(cfg, "therapeutic", None)
    min_comp        = float(getattr(tc, "min_completeness", 90.0))
    temperate_fails = bool(getattr(tc, "temperate_fails", True))
    amr_fails       = bool(getattr(tc, "amr_fails", True))
    virulence_fails = bool(getattr(tc, "virulence_fails", True))

    fails:    list[str] = []
    cautions: list[str] = []

    # ── Lifestyle (strictly lytic) ───────────────────────────────────────────
    final_call     = (life.get("final_call") or "").strip().lower()
    temperate_flag = (life.get("temperate_flag") or "").strip().upper()
    if not life:
        lifestyle_gate = "unknown"
        cautions.append("lifestyle not predicted")
    elif temperate_flag == "YES" or final_call == "temperate":
        lifestyle_gate = "fail"
        if temperate_fails:
            fails.append("temperate/lysogenic (integrase or temperate prediction)")
        else:
            cautions.append("temperate/lysogenic but not treated as disqualifying")
    elif final_call == "lytic":
        lifestyle_gate = "pass"
    else:
        lifestyle_gate = "review"
        cautions.append(f"uncertain lifestyle ({final_call or 'unknown'})")

    # ── Resistance (no AMR / virulence) ──────────────────────────────────────
    n_amr       = _int(res.get("n_amr"))
    n_vir       = _int(res.get("n_virulence"))
    n_ta        = _int(res.get("n_toxin_antitoxin"))
    n_acr       = _int(res.get("n_acr"))
    n_defense   = _int(res.get("n_defense"))
    if not res:
        amr_gate = vir_gate = "unknown"
        cautions.append("resistance not screened")
    else:
        if n_amr > 0:
            amr_gate = "fail"
            (fails if amr_fails else cautions).append(f"{n_amr} AMR gene(s)")
        else:
            amr_gate = "pass"
        if n_vir > 0:
            vir_gate = "fail"
            (fails if virulence_fails else cautions).append(f"{n_vir} virulence factor(s)")
        else:
            vir_gate = "pass"
        if n_ta > 0:
            cautions.append(f"{n_ta} toxin-antitoxin system(s) — inspect")

    # ── Quality (completeness) ───────────────────────────────────────────────
    completeness = qual.get("completeness")
    if completeness is None:
        comp_gate = "unknown"
        cautions.append("genome completeness unknown")
    elif completeness >= min_comp:
        comp_gate = "pass"
    else:
        comp_gate = "review"
        cautions.append(f"completeness {completeness:.0f}% < {min_comp:.0f}%")

    # ── Taxonomy (placeable) ─────────────────────────────────────────────────
    genus  = (tax.get("genus") or "").strip()
    status = (tax.get("status") or "").strip().lower()
    if not tax:
        tax_gate = "unknown"
    elif genus or status == "classified":
        tax_gate = "pass"
    else:
        tax_gate = "review"
        cautions.append("taxonomically unclassified (possible novel phage)")

    # ── Counter-defense arsenal (informative, not a gate) ────────────────────
    n_cdef   = _int(cdef.get("n_anti_defense"))
    cdef_sys = (cdef.get("systems_targeted") or "").strip()
    notes: list[str] = []
    if n_cdef > 0:
        notes.append(
            f"{n_cdef} anti-defense protein(s)"
            + (f" vs {cdef_sys}" if cdef_sys else "")
            + " — may broaden host range"
        )

    # ── RBP / depolymerase (informative; depolymerase is a positive trait) ───
    n_rbp    = _int(rbp.get("n_rbp"))
    n_depoly = _int(rbp.get("n_depolymerase"))
    if n_depoly > 0:
        notes.append(f"{n_depoly} depolymerase CDS — anti-capsule/biofilm activity")

    # ── Verdict ──────────────────────────────────────────────────────────────
    if fails:
        verdict = _VERDICT_FAIL
    elif cautions:
        verdict = _VERDICT_REVIEW
    else:
        verdict = _VERDICT_PASS

    reasons = "; ".join(fails + cautions + notes) if (fails or cautions or notes) \
        else "strictly lytic, no AMR/virulence, genome complete"

    return {
        "sample_id":        sample_id,
        "candidate_id":     candidate_id,
        "verdict":          verdict,
        "lifestyle":        final_call or "NA",
        "lifestyle_gate":   lifestyle_gate,
        "amr_gate":         amr_gate,
        "virulence_gate":   vir_gate,
        "completeness_gate": comp_gate,
        "taxonomy_gate":    tax_gate,
        "n_amr":            str(n_amr),
        "n_virulence":      str(n_vir),
        "n_toxin_antitoxin": str(n_ta),
        "n_acr":            str(n_acr),
        "n_defense":        str(n_defense),
        "n_counterdefense": str(n_cdef),
        "n_rbp":            str(n_rbp),
        "n_depolymerase":   str(n_depoly),
        "completeness":     "" if completeness is None else f"{completeness:.1f}",
        "genus":            genus,
        "reasons":          reasons,
    }


# ── Input parsing ─────────────────────────────────────────────────────────────

def _lookup(path: Path, sample_id: str, candidate_id: str) -> dict:
    """Return the (sample, candidate) row of an aggregate TSV, or {} if absent."""
    path = Path(path)
    if not path.exists():
        return {}
    try:
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("sample_id", "") == sample_id and \
                   r.get("candidate_id", "") == candidate_id:
                    return r
    except Exception:
        return {}
    return {}


def _parse_header(genome: Path) -> dict:
    """Extract completeness/topology/checkv from the candidate FASTA header.

    Single-contig candidates carry ``[completeness=N%]`` etc.; bin-rescue
    candidates keep original contig headers, so values are simply absent.
    """
    out: dict = {}
    try:
        with open(genome) as f:
            for line in f:
                if not line.startswith(">"):
                    continue
                header = line
                for key in ("completeness", "topology", "checkv", "length"):
                    tag = f"[{key}="
                    i = header.find(tag)
                    if i == -1:
                        continue
                    j = header.find("]", i)
                    if j == -1:
                        continue
                    val = header[i + len(tag):j].strip().rstrip("%")
                    if key in ("completeness", "length"):
                        try:
                            out[key] = float(val)
                        except ValueError:
                            pass
                    else:
                        out[key] = val
                break  # only the first (candidate) header carries the tags
    except Exception:
        return out
    return out


def _int(value) -> int:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return 0


# ── Output ─────────────────────────────────────────────────────────────────────

_HEADERS = [
    "sample_id", "candidate_id", "verdict",
    "lifestyle", "lifestyle_gate", "amr_gate", "virulence_gate",
    "completeness_gate", "taxonomy_gate",
    "n_amr", "n_virulence", "n_toxin_antitoxin", "n_acr", "n_defense",
    "n_counterdefense", "n_rbp", "n_depolymerase",
    "completeness", "genus", "reasons",
]


def _write_summary(path: Path, row: dict) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=_HEADERS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerow(row)


def _update_aggregate(path: Path, row: dict) -> None:
    """Append/replace this (sample, candidate) in the run-level aggregate TSV."""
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


def _print_panel(candidate_id: str, rpt_dir: Path, row: dict) -> None:
    color = {
        _VERDICT_PASS:   "bold green",
        _VERDICT_REVIEW: "bold yellow",
        _VERDICT_FAIL:   "bold red",
    }.get(row["verdict"], "bold white")

    def _mark(gate: str) -> str:
        return {
            "pass":    "[green]PASS[/green]",
            "fail":    "[red]FAIL[/red]",
            "review":  "[yellow]REVIEW[/yellow]",
            "unknown": "[dim]n/a[/dim]",
        }.get(gate, gate)

    lines = [
        "[bold]Therapeutic suitability[/bold]",
        f"  [cyan]Verdict      :[/cyan] [{color}]{row['verdict']}[/{color}]",
        "",
        "[bold]Gates[/bold]",
        f"  [cyan]Lytic        :[/cyan] {_mark(row['lifestyle_gate'])}  ({row['lifestyle']})",
        f"  [cyan]No AMR       :[/cyan] {_mark(row['amr_gate'])}  ({row['n_amr']} gene(s))",
        f"  [cyan]No virulence :[/cyan] {_mark(row['virulence_gate'])}  ({row['n_virulence']} factor(s))",
        f"  [cyan]Completeness :[/cyan] {_mark(row['completeness_gate'])}"
        + (f"  ({row['completeness']}%)" if row['completeness'] else ""),
        f"  [cyan]Taxonomy     :[/cyan] {_mark(row['taxonomy_gate'])}"
        + (f"  ({row['genus']})" if row['genus'] else ""),
        "",
        f"  [dim]{row['reasons']}[/dim]",
        "",
        "[dim]Decision support only — confirm lysogeny and host range "
        "experimentally before therapeutic use.[/dim]",
        "",
        "[bold]Output[/bold]",
        f"  Summary : {rpt_dir / (candidate_id + '_therapeutic_summary.tsv')}",
    ]
    console.print(Panel("\n".join(lines), border_style=color, expand=False))
