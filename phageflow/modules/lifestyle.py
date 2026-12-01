"""PhageFlow Module 08 — Lifestyle prediction (lytic vs temperate).

Goal: predict whether each annotation-ready phage candidate is **virulent
(lytic)** or **temperate (lysogenic)**. This is a primary candidate-selection
and biosafety criterion for phage therapy: temperate phages can integrate into
the host chromosome and mobilise bacterial genes (including AMR / virulence) via
transduction, so they are generally excluded from therapeutic use.

The prediction is run on genomes already confirmed as viral and quality-tiered
by Modules 04–05, which is important: lifestyle classifiers assume a phage
genome as input and mis-call whole bacterial chromosomes as temperate
(Hockenberry & Wilke 2021).

Evidence sources (dual/triple-evidence, mirroring resistance.py)
----------------------------------------------------------------
1. BACPHLIP  — Random Forest over conserved lysogeny-associated protein
   domains (HMMER). High accuracy on *complete* genomes.
   Hockenberry & Wilke 2021, PeerJ 9:e11396.
2. PhaTYP    — BERT model (PhaBOX2). Designed to also work on *fragmented*
   contigs, complementing BACPHLIP on MQ/LQ tiers.
   Shang et al. 2023, Brief Bioinform 24:bbac487.
3. Integrase evidence — presence of an integrase / recombinase / excisionase
   among the Pharokka PHROG annotations (Module 06) is a direct, mechanistic
   marker of lysogeny and is combined as supporting evidence.

Consensus
---------
A candidate is called TEMPERATE when a high-confidence predictor says so or an
integrase is annotated; LYTIC when the predictor(s) agree on virulent with no
integrase; otherwise UNCERTAIN. ``temperate_flag = YES`` whenever any temperate
evidence is present — a conservative biosafety stance.

IMPORTANT: these are *predictions*. Lifestyle must be confirmed experimentally
(e.g. induction assays) before therapeutic use
(Pharmaceuticals 2025 review on phage genomics for therapeutic development).
"""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

from rich.panel import Panel

from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_ok, log_warn, console,
)
from phageflow.utils.tools import check_tool, run_silent, mkdirs

STEP = "08_lifestyle"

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

    log_step(f"Module 08 — lifestyle prediction  [{candidate_id}]")

    if not genome.exists():
        log_warn(f"  Genome not found: {genome}")
        return summary_tsv

    if summary_tsv.exists() and not force:
        log_info("  Already predicted — skipping  (--force to re-run)")
        return summary_tsv

    lc = getattr(cfg, "lifestyle", None)
    use_bacphlip = getattr(lc, "bacphlip", True)
    use_phatyp   = getattr(lc, "phatyp",   True)
    min_conf     = float(getattr(lc, "min_confidence", _MIN_CONFIDENCE_DEFAULT))

    active_warnings: list[str] = []

    # ── 1. BACPHLIP ────────────────────────────────────────────────────────────
    bacphlip = {"call": "", "prob": "", "status": "skipped"}
    if use_bacphlip:
        bacphlip = _run_bacphlip(genome, out_dir, log_f)
        if bacphlip["status"] == "missing_tool":
            active_warnings.append("BACPHLIP not in PATH — install with `pip install bacphlip`")

    # ── 2. PhaTYP (PhaBOX2) ──────────────────────────────────────────────────────
    phatyp = {"call": "", "prob": "", "status": "skipped"}
    if use_phatyp:
        phatyp = _run_phatyp(genome, candidate_id, out_dir, cfg, log_f)
        if phatyp["status"] == "missing_tool":
            active_warnings.append("PhaTYP (phabox2) not in PATH — install PhaBOX2 to enable")
        elif phatyp["status"] == "missing_db":
            active_warnings.append("PhaTYP database not set — set lifestyle.phatyp_db in config")

    # ── 3. Integrase evidence (Pharokka) ─────────────────────────────────────────
    integrase = _integrase_evidence(cfg, sample_id, candidate_id)

    # ── Consensus ────────────────────────────────────────────────────────────────
    final_call, rationale, temperate_flag = _consensus(
        bacphlip, phatyp, integrase, min_conf,
    )

    row = {
        "sample_id":         sample_id,
        "candidate_id":      candidate_id,
        "final_call":        final_call,
        "temperate_flag":    "YES" if temperate_flag else "NO",
        "bacphlip_call":     bacphlip["call"] or "NA",
        "bacphlip_prob":     bacphlip["prob"] or "NA",
        "phatyp_call":       phatyp["call"] or "NA",
        "phatyp_prob":       phatyp["prob"] or "NA",
        "integrase_found":   "YES" if integrase["found"] else "NO",
        "integrase_hits":    ";".join(integrase["hits"]) if integrase["hits"] else "",
        "rationale":         rationale,
    }

    _write_summary(summary_tsv, row)
    _update_aggregate(cfg.reports(STEP) / "lifestyle_aggregate.tsv", row)
    _print_panel(candidate_id, out_dir, rpt_dir, row, active_warnings)

    log_step(f"Module 08 completed ✓  [{candidate_id}]")
    return summary_tsv


# ── BACPHLIP ──────────────────────────────────────────────────────────────────

def _run_bacphlip(genome: Path, out_dir: Path, log_f: Path) -> dict:
    """Run BACPHLIP on a single genome and parse its probability output.

    BACPHLIP writes ``<input>.bacphlip`` next to the input file, so the genome
    is copied into *out_dir* first to keep the annotation_ready directory clean.
    """
    if not check_tool("bacphlip"):
        log_warn("  [BACPHLIP] not found in PATH — skipping")
        return {"call": "", "prob": "", "status": "missing_tool"}

    local = out_dir / genome.name
    try:
        shutil.copyfile(genome, local)
    except Exception as e:  # pragma: no cover - defensive
        log_warn(f"  [BACPHLIP] could not stage genome: {e}")
        return {"call": "", "prob": "", "status": "error"}

    try:
        run_silent(
            ["bacphlip", "-i", str(local), "--force_overwrite"],
            log_file=log_f, check=True,
        )
    except Exception as e:
        log_warn(f"  [BACPHLIP] failed: {e}")
        return {"call": "", "prob": "", "status": "error"}

    result = _parse_bacphlip(Path(str(local) + ".bacphlip"))
    if result["status"] == "ok":
        log_ok(f"  [BACPHLIP] {result['call']} (P={result['prob']})")
    return result


def _parse_bacphlip(path: Path) -> dict:
    """Parse a BACPHLIP ``.bacphlip`` TSV (columns: Virulent, Temperate)."""
    if not Path(path).exists():
        return {"call": "", "prob": "", "status": "error"}
    try:
        with open(path, newline="") as f:
            reader = csv.reader(f, delimiter="\t")
            header = next(reader, [])
            data   = next(reader, [])
        # header like ["", "Virulent", "Temperate"]; data like ["0", "0.98", "0.02"]
        cols = {name.strip().lower(): i for i, name in enumerate(header)}
        vi = cols.get("virulent")
        ti = cols.get("temperate")
        if vi is None or ti is None:
            return {"call": "", "prob": "", "status": "error"}
        p_vir  = float(data[vi])
        p_temp = float(data[ti])
    except Exception:
        return {"call": "", "prob": "", "status": "error"}

    if p_temp >= p_vir:
        return {"call": _CALL_TEMPERATE, "prob": f"{p_temp:.3f}", "status": "ok"}
    return {"call": _CALL_LYTIC, "prob": f"{p_vir:.3f}", "status": "ok"}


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

    pred_col  = next((lower[c] for c in ("pred", "type", "lifestyle", "prediction") if c in lower), None)
    score_col = next((lower[c] for c in ("score", "phatyp_score", "pred_score", "confidence") if c in lower), None)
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
    ann_dir = cfg.results("06_annotation") / sample_id / candidate_id
    if not ann_dir.exists():
        legacy = cfg.results("06_annotation") / candidate_id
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

def _consensus(bacphlip: dict, phatyp: dict, integrase: dict, min_conf: float):
    """Combine predictors + integrase evidence into a final call.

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
    for name, pred in (("BACPHLIP", bacphlip), ("PhaTYP", phatyp)):
        if pred.get("status") != "ok" or not pred.get("call"):
            continue
        hc = _high_conf(pred)
        reasons.append(f"{name}={pred['call']}"
                       + (f"({pred['prob']})" if pred.get("prob") else "")
                       + ("" if hc else " [low-conf]"))
        if pred["call"] == _CALL_TEMPERATE:
            temperate_votes += 1 if hc else 0
        elif pred["call"] == _CALL_LYTIC:
            lytic_votes += 1 if hc else 0

    if integrase["found"]:
        reasons.append("integrase annotated")

    have_predictor = (bacphlip.get("status") == "ok") or (phatyp.get("status") == "ok")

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
    "bacphlip_call", "bacphlip_prob", "phatyp_call", "phatyp_prob",
    "integrase_found", "integrase_hits", "rationale",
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
        f"  [cyan]BACPHLIP :[/cyan] {row['bacphlip_call']} (P={row['bacphlip_prob']})",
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
