"""Module 14 — genome synthesis.

Consolidates the bioinformatic signals PhageFlow already computes (assembly
completeness/topology, lifestyle, functional/AMR gene content, taxonomy,
counter-defense and RBP/depolymerase content) into a single, auditable
per-candidate **synthesis** of what was recovered and how it is characterised.
It adds **no new external tools or databases** — it only reads the run-level
aggregate tables and the candidate FASTA header, so it is fast and always
available.

This is a *bioinformatic* summary, not a therapeutic or clinical judgement. Its
headline is a **genome-recovery class**:

  complete — completeness ≥ threshold *and* a closed topology (circular / DTR /
             ITR, or CheckV "Complete"): essentially a whole genome.
  draft    — completeness ≥ threshold but not closed (linear / unknown ends).
  partial  — completeness below the threshold: a genome fragment.
  unknown  — completeness could not be estimated.

Everything else — lifestyle (lytic/temperate/chronic), AMR / virulence /
toxin-antitoxin / defense gene counts, anti-defense arsenal, depolymerases and
taxonomy — is reported **descriptively** as genome features, not as pass/fail
criteria. Lifestyle and host range still require experimental confirmation for
any downstream use.
"""
from __future__ import annotations

import csv
from pathlib import Path

from rich.panel import Panel

from phageflow.modules.taxonomy import clean_rank
from phageflow.utils.config import Config
from phageflow.utils.logger import (
    console, log_info, log_step, log_warn, is_compact, log_completion,
)
from phageflow.utils.tools import fasta_header_tags, mkdirs
from phageflow.utils.tsv import RETRYABLE_STATUSES, upsert_aggregate, write_row_tsv

STEP = "14_therapeutic"

_CLASS_COMPLETE = "complete"
_CLASS_DRAFT    = "draft"
_CLASS_PARTIAL  = "partial"
_CLASS_UNKNOWN  = "unknown"

# Topologies that indicate an essentially closed / whole genome.
_CLOSED_TOPOLOGIES = {
    "circular", "dtr", "itr",
    "direct terminal repeat", "inverted terminal repeat",
}


# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:       Config,
    sample_id: str,
    genome:    Path,
    force:     bool = False,
) -> Path:
    """Synthesise one annotation-ready candidate into a genome-recovery class.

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

    if not is_compact():
        log_step(f"Module 14 — genome synthesis  [{candidate_id}]")

    tc = getattr(cfg, "therapeutic", None)
    if tc is not None and not getattr(tc, "enabled", True):
        log_info("  genome synthesis disabled in config — skipping")
        return summary_tsv

    # No "already scored" shortcut: the synthesis is a cheap aggregation of the
    # upstream tables, and caching it left a stale class whenever an upstream
    # module (lifestyle, resistance, taxonomy …) was re-run.
    del force

    if not genome.exists():
        log_warn(f"  Genome not found: {genome}")
        return summary_tsv

    # ── Gather upstream signals ─────────────────────────────────────────────
    life = _lookup(cfg.reports("09_lifestyle") / "lifestyle_aggregate.tsv",
                   sample_id, candidate_id)
    res  = _lookup(cfg.reports("08_resistance") / "resistance_aggregate.tsv",
                   sample_id, candidate_id)
    tax  = _lookup(cfg.reports("10_taxonomy") / "taxonomy_aggregate.tsv",
                   sample_id, candidate_id)
    cdef = _lookup(cfg.reports("11_counterdefense") / "counterdefense_aggregate.tsv",
                   sample_id, candidate_id)
    rbp  = _lookup(cfg.reports("12_rbp") / "rbp_aggregate.tsv",
                   sample_id, candidate_id)
    qual = _parse_header(genome)

    row = _score(cfg, sample_id, candidate_id, life, res, tax, qual, cdef, rbp)

    write_row_tsv(summary_tsv, _HEADERS, row)
    upsert_aggregate(cfg.reports(STEP) / "therapeutic_aggregate.tsv", _HEADERS, row)

    compact_summary = f"{row['genome_class']}  ({row['features']})" \
        if row.get("features") else str(row["genome_class"])
    log_completion(candidate_id, compact_summary,
                   lambda: _print_panel(candidate_id, rpt_dir, row),
                   warn=(row["genome_class"] in (_CLASS_PARTIAL, _CLASS_UNKNOWN)))
    return summary_tsv


# ── Synthesis ─────────────────────────────────────────────────────────────────

def _score(cfg, sample_id, candidate_id, life, res, tax, qual, cdef=None, rbp=None) -> dict:
    """Classify genome recovery and collect descriptive features (no pass/fail)."""
    cdef = cdef or {}
    rbp = rbp or {}
    tc = getattr(cfg, "therapeutic", None)
    min_comp = float(getattr(tc, "min_completeness", 90.0))

    # ── Descriptive features (bioinformatic; never gating) ───────────────────
    final_call = (life.get("final_call") or "").strip().lower() or "unknown"
    n_amr     = _int(res.get("n_amr"))
    n_vir     = _int(res.get("n_virulence"))
    n_ta      = _int(res.get("n_toxin_antitoxin"))
    n_acr     = _int(res.get("n_acr"))
    n_defense = _int(res.get("n_defense"))
    n_cdef    = _int(cdef.get("n_anti_defense"))
    cdef_sys  = (cdef.get("systems_targeted") or "").strip()
    n_rbp     = _int(rbp.get("n_rbp"))
    n_depoly  = _int(rbp.get("n_depolymerase"))

    completeness = qual.get("completeness")
    topology     = (qual.get("topology") or "").strip()
    checkv       = (qual.get("checkv") or "").strip()

    genus      = clean_rank(tax.get("genus"))
    tax_status = (tax.get("status") or "").strip()

    # ── Genome-recovery class (completeness + closure) ───────────────────────
    closed = (topology.lower() in _CLOSED_TOPOLOGIES) or (checkv.lower() == "complete")
    if completeness is None:
        genome_class = _CLASS_UNKNOWN
    elif completeness >= min_comp:
        genome_class = _CLASS_COMPLETE if closed else _CLASS_DRAFT
    else:
        genome_class = _CLASS_PARTIAL

    # ── Feature summary string ───────────────────────────────────────────────
    feats: list[str] = [f"lifestyle: {final_call}"]
    if genus:
        feats.append(f"genus: {genus}")
    elif tax and tax_status not in RETRYABLE_STATUSES:
        feats.append("unclassified (possible novel phage)")
    feats.append(f"AMR: {n_amr}")
    feats.append(f"virulence: {n_vir}")
    if n_ta:
        feats.append(f"toxin-antitoxin: {n_ta}")
    if n_defense:
        feats.append(f"defense: {n_defense}")
    if n_cdef:
        feats.append(f"anti-defense: {n_cdef}" + (f" vs {cdef_sys}" if cdef_sys else ""))
    if n_depoly:
        feats.append(f"depolymerase: {n_depoly}")
    features = "; ".join(feats)

    return {
        "sample_id":         sample_id,
        "candidate_id":      candidate_id,
        "genome_class":      genome_class,
        "lifestyle":         final_call,
        "completeness":      "" if completeness is None else f"{completeness:.1f}",
        "topology":          topology,
        "genus":             genus,
        "n_amr":             str(n_amr),
        "n_virulence":       str(n_vir),
        "n_toxin_antitoxin": str(n_ta),
        "n_acr":             str(n_acr),
        "n_defense":         str(n_defense),
        "n_counterdefense":  str(n_cdef),
        "n_rbp":             str(n_rbp),
        "n_depolymerase":    str(n_depoly),
        "features":          features,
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
    tags = fasta_header_tags(genome, ("completeness", "topology", "checkv", "length"))
    out: dict = {}
    for key, val in tags.items():
        if key in ("completeness", "length"):
            try:
                out[key] = float(val)
            except ValueError:
                pass
        else:
            out[key] = val
    return out


def _int(value) -> int:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return 0


# ── Output ─────────────────────────────────────────────────────────────────────

_HEADERS = [
    "sample_id", "candidate_id", "genome_class",
    "lifestyle", "completeness", "topology", "genus",
    "n_amr", "n_virulence", "n_toxin_antitoxin", "n_acr", "n_defense",
    "n_counterdefense", "n_rbp", "n_depolymerase",
    "features",
]

_CLASS_COLOR = {
    _CLASS_COMPLETE: "bold green",
    _CLASS_DRAFT:    "bold cyan",
    _CLASS_PARTIAL:  "bold yellow",
    _CLASS_UNKNOWN:  "dim white",
}


def _print_panel(candidate_id: str, rpt_dir: Path, row: dict) -> None:
    color = _CLASS_COLOR.get(row["genome_class"], "bold white")

    comp = f"{row['completeness']}%" if row["completeness"] else "n/a"
    lines = [
        "[bold]Genome synthesis[/bold]",
        f"  [cyan]Recovery class :[/cyan] [{color}]{row['genome_class']}[/{color}]",
        f"  [cyan]Completeness   :[/cyan] {comp}"
        + (f"   topology: {row['topology']}" if row["topology"] else ""),
        f"  [cyan]Taxonomy       :[/cyan] {row['genus'] or 'unclassified'}",
        f"  [cyan]Lifestyle      :[/cyan] {row['lifestyle']}",
        "",
        "[bold]Gene content[/bold]",
        f"  [cyan]AMR / virulence:[/cyan] {row['n_amr']} / {row['n_virulence']}",
        f"  [cyan]Defense / anti :[/cyan] {row['n_defense']} / {row['n_counterdefense']}",
        f"  [cyan]Depolymerases  :[/cyan] {row['n_depolymerase']}",
        "",
        f"  [dim]{row['features']}[/dim]",
        "",
        "[dim]Bioinformatic synthesis of genome recovery and content; "
        "lifestyle and host range need experimental confirmation.[/dim]",
        "",
        "[bold]Output[/bold]",
        f"  Summary : {rpt_dir / (candidate_id + '_therapeutic_summary.tsv')}",
    ]
    console.print(Panel("\n".join(lines), border_style=color, expand=False))
