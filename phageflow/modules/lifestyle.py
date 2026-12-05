"""PhageFlow Module 09 — Lifestyle prediction (lytic vs temperate).

Goal: predict whether each annotation-ready phage candidate is **virulent
(lytic)** or **temperate (lysogenic)**. This is a primary candidate-selection
and biosafety criterion for phage therapy: temperate phages can integrate into
the host chromosome and mobilise bacterial genes (including AMR / virulence) via
transduction, so they are generally excluded from therapeutic use.

The prediction is run on genomes already confirmed as viral and quality-tiered
by Modules 04–05, which is important: lifestyle classifiers assume a phage
genome as input and mis-call whole bacterial chromosomes as temperate.

Evidence sources (dual-evidence, mirroring resistance.py)
---------------------------------------------------------
1. PhaTYP    — BERT model (PhaBOX2). Works on both complete and *fragmented*
   contigs, so it covers every quality tier.
   Shang et al. 2023, Brief Bioinform 24:bbac487.
2. Integrase evidence — presence of an integrase / recombinase / excisionase
   among the Pharokka PHROG annotations (Module 07) is a direct, mechanistic
   marker of lysogeny and is combined as supporting evidence.

Consensus
---------
A candidate is called TEMPERATE when PhaTYP calls it temperate with high
confidence or an integrase is annotated; LYTIC when PhaTYP calls it virulent
with no integrase; otherwise UNCERTAIN. ``temperate_flag = YES`` whenever any
temperate evidence is present — a conservative biosafety stance.

IMPORTANT: these are *predictions*. Lifestyle must be confirmed experimentally
(e.g. induction assays) before therapeutic use
(Pharmaceuticals 2025 review on phage genomics for therapeutic development).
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
from phageflow.utils.tsv import upsert_aggregate, write_row_tsv

STEP = "09_lifestyle"

# Probability at/above which a predictor call is treated as "high confidence".
_MIN_CONFIDENCE_DEFAULT = 0.5

# PHROG-annotation keywords that mechanistically indicate lysogeny. Matched
# case-insensitively against the Pharokka per-CDS annotation text.
_LYSOGENY_KEYWORDS = (
    "integrase",
    "recombinase",
    "excisionase",
    "transposase",
    "cre recombinase",
    "serine recombinase",
    "tyrosine recombinase",
)

_CALL_TEMPERATE = "temperate"
_CALL_LYTIC     = "lytic"
_CALL_UNCERTAIN = "uncertain"


# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:       Config,
    sample_id: str,
    genome:    Path,
    force:     bool = False,
) -> Path:
    """Predict lifestyle for a single annotation-ready candidate genome.

    Parameters
    ----------
    genome : nucleotide FASTA of one candidate (annotation_ready/phages/*.fasta)

    Returns
    -------
    Path to the per-candidate ``lifestyle_summary.tsv``.
    """
    genome       = Path(genome)
    candidate_id = genome.stem

    out_dir = cfg.results(STEP) / sample_id / candidate_id
    rpt_dir = cfg.reports(STEP) / sample_id / candidate_id
    mkdirs(out_dir, rpt_dir)

    summary_tsv = rpt_dir / f"{candidate_id}_lifestyle_summary.tsv"
    log_f       = rpt_dir / f"{candidate_id}_lifestyle.log"

    log_step(f"Module 09 — lifestyle prediction  [{candidate_id}]")

    if not genome.exists():
        log_warn(f"  Genome not found: {genome}")
        return summary_tsv

    if summary_tsv.exists() and not force:
        log_info("  Already predicted — skipping  (--force to re-run)")
        return summary_tsv

    lc = getattr(cfg, "lifestyle", None)
    use_phatyp   = getattr(lc, "phatyp",   True)
    min_conf     = float(getattr(lc, "min_confidence", _MIN_CONFIDENCE_DEFAULT))

    active_warnings: list[str] = []

    # ── 1. PhaTYP (PhaBOX2) ──────────────────────────────────────────────────────
    phatyp = {"call": "", "prob": "", "status": "skipped"}
    if use_phatyp:
        phatyp = _run_phatyp(genome, candidate_id, out_dir, cfg, log_f)
        if phatyp["status"] == "missing_tool":
            active_warnings.append("PhaTYP (phabox2) not in PATH — install PhaBOX2 to enable")
        elif phatyp["status"] == "missing_db":
            active_warnings.append("PhaTYP database not set — set lifestyle.phatyp_db in config")

    # ── 2. Integrase evidence (Pharokka) ─────────────────────────────────────────
    integrase = _integrase_evidence(cfg, sample_id, candidate_id)

    # ── Consensus ────────────────────────────────────────────────────────────────
    final_call, rationale, temperate_flag = _consensus(
        phatyp, integrase, min_conf,
    )

    row = {
        "sample_id":         sample_id,
        "candidate_id":      candidate_id,
        "final_call":        final_call,
        "temperate_flag":    "YES" if temperate_flag else "NO",
        "phatyp_call":       phatyp["call"] or "NA",
        "phatyp_prob":       phatyp["prob"] or "NA",
        "integrase_found":   "YES" if integrase["found"] else "NO",
        "integrase_hits":    ";".join(integrase["hits"]) if integrase["hits"] else "",
        "rationale":         rationale,
    }

    write_row_tsv(summary_tsv, _HEADERS, row)
    upsert_aggregate(cfg.reports(STEP) / "lifestyle_aggregate.tsv", _HEADERS, row)
    _print_panel(candidate_id, out_dir, rpt_dir, row, active_warnings)

    log_step(f"Module 09 completed ✓  [{candidate_id}]")
    return summary_tsv


# ── PhaTYP (PhaBOX2) ────────────────────────────────────────────────────────────

def _run_phatyp(genome: Path, candidate_id: str, out_dir: Path, cfg, log_f: Path) -> dict:
    """Run PhaTYP via PhaBOX2 and parse its prediction table.

    Gated on the ``phabox2`` executable and a configured ``lifestyle.phatyp_db``.
    PhaBOX2 writes its lifestyle table under the output directory; the exact
    filename varies by version, so the parser searches for it.
    """
    if not check_tool("phabox2"):
        log_warn("  [PhaTYP] phabox2 not found in PATH — skipping")
        return {"call": "", "prob": "", "status": "missing_tool"}

    db = getattr(getattr(cfg, "lifestyle", None), "phatyp_db", None)
    if not db or not Path(db).exists():
        log_warn("  [PhaTYP] database not found — set lifestyle.phatyp_db — skipping")
        return {"call": "", "prob": "", "status": "missing_db"}

    phatyp_out = out_dir / "phatyp"
    mkdirs(phatyp_out)
    try:
        run_silent(
            ["phabox2", "--task", "phatyp",
             "--contigs", str(genome),
             "--outpth", str(phatyp_out),
             "--dbdir", str(db),
             "--threads", str(cfg.threads)],
            log_file=log_f, check=True,
        )
    except Exception as e:
        log_warn(f"  [PhaTYP] failed: {e}")
        return {"call": "", "prob": "", "status": "error"}

    result = _parse_phatyp(phatyp_out)
    if result["status"] == "ok":
        log_ok(f"  [PhaTYP] {result['call']} (score={result['prob']})")
    return result


def _parse_phatyp(out_dir: Path) -> dict:
    """Parse a PhaBOX2 PhaTYP prediction table (CSV or TSV).

    Looks for a file whose name contains 'phatyp' and 'prediction', then reads
    the first data row's lifestyle label and score. Column names vary across
    PhaBOX versions, so candidate names are tried in order.
    """
    out_dir = Path(out_dir)
    if not out_dir.exists():
        return {"call": "", "prob": "", "status": "error"}

    candidates = sorted(
        p for p in out_dir.rglob("*prediction*")
        if p.suffix.lower() in (".tsv", ".csv") and "phatyp" in p.name.lower()
    )
    if not candidates:
        candidates = sorted(
            p for p in out_dir.rglob("*phatyp*")
            if p.suffix.lower() in (".tsv", ".csv")
        )
    if not candidates:
        return {"call": "", "prob": "", "status": "error"}

    path = candidates[0]
    delim = "\t" if path.suffix.lower() == ".tsv" else ","
    try:
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f, delimiter=delim))
    except Exception:
        return {"call": "", "prob": "", "status": "error"}
    if not rows:
        return {"call": "", "prob": "", "status": "error"}

    row = rows[0]
    lower = {k.lower(): k for k in row}

    # PhaBOX2 (v2.x) writes `final_prediction/phatyp_prediction.tsv` with the
    # header `Accession  Length  TYPE  PhaTYPScore` (TYPE = virulent/temperate,
    # PhaTYPScore = deep-learning score). Older/alternative builds use Pred/Score,
    # so accept both — including PhaBOX2's `PhaTYPScore` (no underscore).
    pred_col  = next((lower[c] for c in ("type", "pred", "lifestyle", "prediction") if c in lower), None)
    score_col = next((lower[c] for c in ("phatypscore", "score", "phatyp_score", "pred_score", "confidence") if c in lower), None)
    if pred_col is None:
        return {"call": "", "prob": "", "status": "error"}

    label = (row.get(pred_col) or "").strip().lower()
    score = (row.get(score_col) or "").strip() if score_col else ""
    if "temperate" in label or "lysogen" in label:
        call = _CALL_TEMPERATE
    elif "virulent" in label or "lytic" in label:
        call = _CALL_LYTIC
    else:
        return {"call": "", "prob": "", "status": "error"}
    return {"call": call, "prob": score, "status": "ok"}


# ── Integrase evidence (Pharokka) ───────────────────────────────────────────────

def _integrase_evidence(cfg, sample_id: str, candidate_id: str) -> dict:
    """Scan Pharokka per-CDS annotations for lysogeny-associated functions."""
    ann_dir = cfg.results("07_annotation") / sample_id / candidate_id
    if not ann_dir.exists():
        legacy = cfg.results("07_annotation") / candidate_id
        if (legacy / "pharokka").exists():
            ann_dir = legacy
    merged = ann_dir / "pharokka" / f"{candidate_id}_cds_final_merged_output.tsv"

    hits: list[str] = []
    if not merged.exists():
        return {"found": False, "hits": hits}

    try:
        with open(merged, newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            # Annotation text may live in 'annot', 'product' or 'phrog'/'function'.
            fields = reader.fieldnames or []
            text_cols = [c for c in fields
                         if c.lower() in ("annot", "product", "function", "description")]
            for r in reader:
                blob = " ".join((r.get(c) or "") for c in text_cols).lower()
                for kw in _LYSOGENY_KEYWORDS:
                    if kw in blob:
                        hits.append(kw)
                        break
    except Exception:
        return {"found": False, "hits": hits}

    # De-duplicate while preserving order
    seen: set = set()
    uniq = [h for h in hits if not (h in seen or seen.add(h))]
    return {"found": bool(uniq), "hits": uniq}


# ── Consensus ────────────────────────────────────────────────────────────────

def _consensus(phatyp: dict, integrase: dict, min_conf: float):
    """Combine the PhaTYP prediction + integrase evidence into a final call.

    Returns (final_call, rationale, temperate_flag).
    """
    reasons: list[str] = []

    def _high_conf(pred: dict) -> bool:
        try:
            return pred["status"] == "ok" and float(pred["prob"]) >= min_conf
        except (ValueError, TypeError, KeyError):
            return pred.get("status") == "ok"  # score missing but a call was made

    temperate_votes = 0
    lytic_votes     = 0
    if phatyp.get("status") == "ok" and phatyp.get("call"):
        hc = _high_conf(phatyp)
        reasons.append(f"PhaTYP={phatyp['call']}"
                       + (f"({phatyp['prob']})" if phatyp.get("prob") else "")
                       + ("" if hc else " [low-conf]"))
        if phatyp["call"] == _CALL_TEMPERATE:
            temperate_votes += 1 if hc else 0
        elif phatyp["call"] == _CALL_LYTIC:
            lytic_votes += 1 if hc else 0

    if integrase["found"]:
        reasons.append("integrase annotated")

    have_predictor = phatyp.get("status") == "ok"

    # Decision
    if integrase["found"] or temperate_votes > 0:
        final = _CALL_TEMPERATE
    elif have_predictor and lytic_votes > 0 and temperate_votes == 0:
        final = _CALL_LYTIC
    elif not have_predictor:
        final = _CALL_UNCERTAIN
        reasons.append("no predictor available")
    else:
        final = _CALL_UNCERTAIN

    temperate_flag = final == _CALL_TEMPERATE or integrase["found"]
    rationale = "; ".join(reasons) if reasons else "no evidence"
    return final, rationale, temperate_flag


# ── Output ─────────────────────────────────────────────────────────────────────

_HEADERS = [
    "sample_id", "candidate_id", "final_call", "temperate_flag",
    "phatyp_call", "phatyp_prob",
    "integrase_found", "integrase_hits", "rationale",
]


def _print_panel(candidate_id, out_dir, rpt_dir, row, active_warnings) -> None:
    call = row["final_call"]
    color = {"temperate": "bold yellow", "lytic": "bold green"}.get(call, "bold white")
    flag_color = "bold red" if row["temperate_flag"] == "YES" else "bold green"

    lines = [
        "[bold]Lifestyle prediction[/bold]",
        f"  [cyan]Final call    :[/cyan] [{color}]{call.upper()}[/{color}]",
        f"  [cyan]Temperate flag:[/cyan] [{flag_color}]{row['temperate_flag']}[/{flag_color}]",
        "",
        "[bold]Evidence[/bold]",
        f"  [cyan]PhaTYP   :[/cyan] {row['phatyp_call']} (score={row['phatyp_prob']})",
        f"  [cyan]Integrase:[/cyan] {row['integrase_found']}"
        + (f"  ({row['integrase_hits']})" if row['integrase_hits'] else ""),
        "",
        f"  [dim]{row['rationale']}[/dim]",
        "",
        "[dim]Prediction only — confirm lysogeny experimentally before therapeutic use.[/dim]",
        "",
        "[bold]Output[/bold]",
        f"  Summary : {rpt_dir / (candidate_id + '_lifestyle_summary.tsv')}",
    ]
    if active_warnings:
        lines += ["", "[bold yellow]Warnings[/bold yellow]"]
        lines += [f"  [yellow]⚠ {w}[/yellow]" for w in active_warnings]

    console.print(Panel(
        "\n".join(lines),
        title=f"[bold cyan]Lifestyle — {candidate_id}[/bold cyan]",
        border_style="cyan", padding=(0, 2), width=120,
    ))
