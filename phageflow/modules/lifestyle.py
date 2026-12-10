"""PhageFlow Module 09 — Lifestyle prediction (lytic vs temperate).

Goal: predict whether each annotation-ready phage candidate is **virulent
(lytic)** or **temperate (lysogenic)**. Lifestyle is a core genomic feature of
a phage: temperate phages carry the machinery to integrate into the host
chromosome and can mobilise bacterial genes (including AMR / virulence) via
transduction. It is reported as a descriptive feature of the recovered genome,
not as a pass/fail selection gate.

The prediction is run on genomes already confirmed as viral and quality-tiered
by Modules 05–06, which is important: lifestyle classifiers assume a phage
genome as input and mis-call whole bacterial chromosomes as temperate.

Evidence sources (dual-evidence, mirroring resistance.py)
---------------------------------------------------------
1. PhaStyle  — fine-tuned ProkBERT genomic language model working directly on
   the nucleotide sequence (contigs are split into 512-nt segments whose
   probabilities are aggregated), so it handles complete *and* fragmented
   genomes. Runs on GPU automatically when one is available.
   Ligeti et al. 2024, Front Microbiol 14:1331233 (ProkBERT family);
   github.com/nbrg-ppcu/PhaStyle (CC BY-NC-ND 4.0 — academic use).
2. Integrase evidence — an integrase / recombinase / excisionase, or a PHROG
   "integration and excision" category, among the Module 07 annotations
   (Pharokka PHROG annotations) is a direct,
   mechanistic marker of lysogeny and is combined as supporting evidence.

Consensus
---------
A candidate is called TEMPERATE when PhaStyle calls it temperate with high
confidence or an integrase is annotated; LYTIC when PhaStyle calls it virulent
with high confidence and no integrase; otherwise UNCERTAIN.
``temperate_flag = YES`` whenever any temperate evidence is present — a
conservative call that favours flagging lysogeny signals.

IMPORTANT: these are *predictions*. A lifestyle call can be confirmed
experimentally (e.g. induction assays) where the downstream use requires it.
"""
from __future__ import annotations

import csv
import importlib.util
import os
import sys
from pathlib import Path

from rich.panel import Panel

from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_ok, log_warn, console, is_compact, log_completion,
)
from phageflow.utils.tools import run_silent, mkdirs
from phageflow.utils.tsv import summary_is_final, upsert_aggregate, write_row_tsv

STEP = "09_lifestyle"

# Probability at/above which a predictor call is treated as "high confidence".
# PhaStyle is a binary classifier, so the winning class always has p >= 0.5:
# a 0.5 threshold would make every call "confident" and UNCERTAIN unreachable.
_MIN_CONFIDENCE_DEFAULT = 0.7

# Hugging Face id of the fine-tuned PhaStyle model (downloaded on first use
# into the Hugging Face cache; a local directory path also works).
_PHASTYLE_MODEL_DEFAULT = "neuralbioinfo/PhaStyle-mini"

# PhaStyle's own script relies on prokbert 0.0.48 (later prokbert releases
# dropped the star-import chain that supplies `argparse` to PhaStyle.py).
_PROKBERT_HINT = "pip install --no-deps prokbert==0.0.48"
# PhaStyle builds a transformers `TrainingArguments`, which with a PyTorch
# backend imports `accelerate`; it is not pulled in by `prokbert --no-deps`.
_ACCELERATE_HINT = "pip install 'accelerate>=0.26.0'"

# Annotation keywords that mechanistically indicate lysogeny. Matched
# case-insensitively against the Pharokka per-CDS annotation text.
# "integration and excision" is the PHROG functional category that groups
# integrases, excisionases and site-specific recombinases. A bare "recombinase"
# is deliberately NOT used: homologous-recombination enzymes such as T4's
# "UvsX-like recombinase" or Red/RecT-like recombinases occur in strictly lytic
# phages and would turn them into false temperate calls.
_LYSOGENY_KEYWORDS = (
    "integration and excision",
    "integrase",
    "excisionase",
    "site-specific recombinase",
    "serine recombinase",
    "tyrosine recombinase",
    "transposase",
)

_CALL_TEMPERATE = "temperate"
_CALL_LYTIC     = "lytic"
_CALL_UNCERTAIN = "uncertain"
_CALL_CHRONIC   = "chronic"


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
    log_f       = cfg.log_file(sample_id, f"{candidate_id}_lifestyle")

    if not is_compact():
        log_step(f"Module 09 — lifestyle prediction  [{candidate_id}]")

    if not genome.exists():
        log_warn(f"  Genome not found: {genome}")
        return summary_tsv

    if not force and summary_is_final(summary_tsv):
        log_info("  Already predicted — skipping  (--force to re-run)")
        return summary_tsv

    # Start a fresh log per prediction so stale errors from earlier attempts
    # are not mistaken for the current run's.
    log_f.unlink(missing_ok=True)

    lc = getattr(cfg, "lifestyle", None)
    use_phastyle = getattr(lc, "phastyle", True)
    min_conf     = float(getattr(lc, "min_confidence", _MIN_CONFIDENCE_DEFAULT))

    active_warnings: list[str] = []

    # ── 1. PhaStyle (ProkBERT) ───────────────────────────────────────────────
    phastyle = {"call": "", "prob": "", "status": "skipped"}
    if use_phastyle:
        phastyle = _run_phastyle(genome, out_dir, cfg, log_f)
        if phastyle["status"] == "missing_tool":
            active_warnings.append(
                "PhaStyle not configured — set lifestyle.phastyle_path to the "
                "cloned PhaStyle repo (git clone https://github.com/nbrg-ppcu/PhaStyle)")
        elif phastyle["status"] == "missing_prokbert":
            active_warnings.append(f"prokbert not installed — {_PROKBERT_HINT}")
        elif phastyle["status"] == "missing_accelerate":
            active_warnings.append(f"accelerate not installed — {_ACCELERATE_HINT}")
        elif phastyle["status"] == "error":
            active_warnings.append(f"PhaStyle failed — see {log_f}")

    # ── 2. Integrase evidence (Pharokka) ─────────────────────────────────────
    integrase = _integrase_evidence(cfg, sample_id, candidate_id)
    if not integrase["annotation_found"]:
        active_warnings.append(
            "Module 07 annotation not found — integrase evidence unavailable")

    # ── Consensus ────────────────────────────────────────────────────────────
    # geNomad family (Module 05) lets us flag chronic (Inoviridae) lifecycles
    # that a dsDNA lytic/temperate predictor cannot represent.
    from phageflow.modules.quality import read_candidate_genomad_family
    genomad_family = read_candidate_genomad_family(cfg, sample_id).get(candidate_id, "")
    final_call, rationale, temperate_flag = _consensus(
        phastyle, integrase, min_conf, genomad_family)

    # A result is "final" (worth caching across a plain re-run) only if it rests
    # on real evidence: a PhaStyle call, or Module 07 annotation for the
    # integrase marker. With neither (PhaStyle not set up / failed AND no
    # annotation) the UNCERTAIN call is provisional, so mark it retryable — the
    # same contract the other characterisation modules use via summary_is_final.
    have_predictor = phastyle.get("status") == "ok" and bool(phastyle.get("call"))
    status = "ok" if (have_predictor or integrase["annotation_found"]) else "no_predictor"

    row = {
        "sample_id":         sample_id,
        "candidate_id":      candidate_id,
        "status":            status,
        "final_call":        final_call,
        "temperate_flag":    "YES" if temperate_flag else "NO",
        "genomad_family":    genomad_family or "",
        "phastyle_call":     phastyle["call"] or "NA",
        "phastyle_prob":     phastyle["prob"] or "NA",
        "integrase_found":   "YES" if integrase["found"] else "NO",
        "integrase_hits":    ";".join(integrase["hits"]) if integrase["hits"] else "",
        "rationale":         rationale,
    }

    write_row_tsv(summary_tsv, _HEADERS, row)
    upsert_aggregate(cfg.reports(STEP) / "lifestyle_aggregate.tsv", _HEADERS, row)

    phastyle_note = (f"PhaStyle={phastyle['call']}({phastyle['prob']})"
                     if phastyle.get("call") else "PhaStyle=NA")
    compact_summary = (f"{final_call}  {phastyle_note}  "
                       f"integrase={'YES' if integrase['found'] else 'NO'}")
    log_completion(candidate_id, compact_summary,
                   lambda: _print_panel(candidate_id, rpt_dir, row, active_warnings),
                   warn=(status != "ok"))

    if not is_compact():
        log_step(f"Module 09 completed ✓  [{candidate_id}]")
    return summary_tsv


# ── PhaStyle (ProkBERT) ─────────────────────────────────────────────────────────

def _phastyle_script(cfg) -> Path | None:
    """Resolve ``lifestyle.phastyle_path`` (repo dir or the script) to PhaStyle.py."""
    p = getattr(getattr(cfg, "lifestyle", None), "phastyle_path", None)
    if not p:
        return None
    p = Path(p).expanduser()
    if p.is_dir():
        p = p / "bin" / "PhaStyle.py"
    return p if p.is_file() else None


def _phastyle_env() -> dict:
    """Child environment for PhaStyle.

    transformers 4.x imports its TensorFlow backend whenever TensorFlow is
    installed (geNomad pulls it in), which aborts under Keras 3. PhaStyle is
    pure PyTorch, so TensorFlow is switched off for the child process only.
    """
    env = dict(os.environ)
    env["USE_TF"] = "0"
    env["USE_TORCH"] = "1"
    env.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
    env.setdefault("TOKENIZERS_PARALLELISM", "false")
    return env


def _run_phastyle(genome: Path, out_dir: Path, cfg, log_f: Path) -> dict:
    """Run PhaStyle on *genome* and parse its per-contig prediction table.

    Gated on a configured ``lifestyle.phastyle_path`` and an importable
    ``prokbert``. PhaStyle is executed with this interpreter so it sees the
    same environment as PhageFlow; it writes a scratch folder into its working
    directory, so it runs inside the module's output folder.
    """
    script = _phastyle_script(cfg)
    if script is None:
        log_warn("  [PhaStyle] lifestyle.phastyle_path not set or invalid — skipping")
        return {"call": "", "prob": "", "status": "missing_tool"}
    if importlib.util.find_spec("prokbert") is None:
        log_warn(f"  [PhaStyle] prokbert not installed ({_PROKBERT_HINT}) — skipping")
        return {"call": "", "prob": "", "status": "missing_prokbert"}
    if importlib.util.find_spec("accelerate") is None:
        # PhaStyle gets through tokenization and then fails at TrainingArguments
        # with a bare ImportError (exit 1); check up front for a clear hint.
        log_warn(f"  [PhaStyle] accelerate not installed ({_ACCELERATE_HINT}) — skipping")
        return {"call": "", "prob": "", "status": "missing_accelerate"}

    lc        = getattr(cfg, "lifestyle", None)
    model     = str(getattr(lc, "phastyle_model", None) or _PHASTYLE_MODEL_DEFAULT)
    batch     = int(getattr(lc, "phastyle_batch_size", 32) or 32)
    work_dir  = (out_dir / "phastyle").resolve()
    pred_tsv  = work_dir / "phastyle_predictions.tsv"
    mkdirs(work_dir)
    pred_tsv.unlink(missing_ok=True)

    try:
        run_silent(
            [sys.executable, str(script.resolve()),
             "--fastain", str(genome.resolve()),
             "--out", str(pred_tsv),
             "--ftmodel", model,
             "--num-cores", str(cfg.threads),
             "--batch-size", str(batch)],
            log_file=log_f, check=True, cwd=work_dir, env=_phastyle_env(),
        )
    except Exception as e:  # noqa: BLE001 — degrade gracefully to integrase-only
        code = getattr(e, "returncode", "?")
        log_warn(f"  [PhaStyle] failed (exit {code})")
        return {"call": "", "prob": "", "status": "error"}

    result = _parse_phastyle(pred_tsv)
    if result["status"] == "ok":
        log_ok(f"  [PhaStyle] {result['call']} (p={result['prob']})")
    else:
        log_warn(f"  [PhaStyle] no usable prediction in {pred_tsv.name}")
    return result


def _parse_phastyle(pred_tsv: Path) -> dict:
    """Parse PhaStyle's TSV into a single per-candidate call.

    PhaStyle writes one row per FASTA record::

        sequence_id  fasta_id  predicted_label  score_temperate  score_virulent

    A multi-contig candidate is summarised by the mean of each class score; the
    call is the higher mean and ``prob`` is that mean (the call's probability).
    """
    pred_tsv = Path(pred_tsv)
    if not pred_tsv.exists():
        return {"call": "", "prob": "", "status": "error"}
    try:
        with open(pred_tsv, newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
    except (OSError, csv.Error):
        return {"call": "", "prob": "", "status": "error"}

    vir: list[float] = []
    tem: list[float] = []
    for r in rows:
        try:
            v = float(r.get("score_virulent", ""))
            t = float(r.get("score_temperate", ""))
        except (TypeError, ValueError):
            continue
        vir.append(v)
        tem.append(t)
    if not vir:
        return {"call": "", "prob": "", "status": "error"}

    mean_vir = sum(vir) / len(vir)
    mean_tem = sum(tem) / len(tem)
    if mean_vir >= mean_tem:
        return {"call": _CALL_LYTIC, "prob": f"{mean_vir:.4f}", "status": "ok"}
    return {"call": _CALL_TEMPERATE, "prob": f"{mean_tem:.4f}", "status": "ok"}


# ── Integrase evidence (Pharokka) ───────────────────────────────────────────────

def _annotation_tables(cfg, sample_id: str, candidate_id: str) -> list[tuple[str, Path]]:
    """Return the existing per-CDS annotation tables for *candidate_id*."""
    ann_dir = cfg.results("07_annotation") / sample_id / candidate_id
    if not ann_dir.exists():
        legacy = cfg.results("07_annotation") / candidate_id
        if (legacy / "pharokka").exists():
            ann_dir = legacy

    tables: list[tuple[str, Path]] = []
    merged = ann_dir / "pharokka" / f"{candidate_id}_cds_final_merged_output.tsv"
    if merged.exists():
        tables.append(("pharokka", merged))
    return tables


def _integrase_evidence(cfg, sample_id: str, candidate_id: str) -> dict:
    """Scan Pharokka per-CDS annotations for lysogeny functions."""
    tables = _annotation_tables(cfg, sample_id, candidate_id)
    hits: list[str] = []
    for source, path in tables:
        try:
            with open(path, newline="") as f:
                reader = csv.DictReader(f, delimiter="\t")
                fields = reader.fieldnames or []
                text_cols = [c for c in fields if c.lower() in
                             ("annot", "product", "function", "category", "description")]
                for r in reader:
                    blob = " ".join((r.get(c) or "") for c in text_cols).lower()
                    for kw in _LYSOGENY_KEYWORDS:
                        if kw in blob:
                            hits.append(f"{kw} ({source})")
                            break
        except (OSError, csv.Error):
            continue

    seen: set = set()
    uniq = [h for h in hits if not (h in seen or seen.add(h))]
    return {"found": bool(uniq), "hits": uniq, "annotation_found": bool(tables)}


# ── Consensus ────────────────────────────────────────────────────────────────

def _consensus(phastyle: dict, integrase: dict, min_conf: float,
               genomad_family: str = ""):
    """Combine the PhaStyle prediction + integrase evidence into a final call.

    Returns (final_call, rationale, temperate_flag).

    ``genomad_family`` (Module 05) takes precedence for families whose lifecycle
    a dsDNA lytic/temperate predictor cannot represent. Inoviridae are ssDNA
    filamentous phages with a **chronic** lifecycle: progeny are extruded without
    lysing the host, so they are neither strictly lytic nor lysogenic/temperate.
    PhaStyle (and taxmyPHAGE) do not classify ssDNA, so this call relies on the
    geNomad family alone.
    """
    reasons: list[str] = []

    if (genomad_family or "").strip().lower() == "inoviridae":
        return (_CALL_CHRONIC,
                "geNomad family=Inoviridae (ssDNA filamentous — chronic infection, "
                "no host lysis)",
                False)

    def _high_conf(pred: dict) -> bool:
        try:
            return float(pred["prob"]) >= min_conf
        except (ValueError, TypeError, KeyError):
            return True  # a call was made but no score was reported

    have_predictor = phastyle.get("status") == "ok" and bool(phastyle.get("call"))
    temperate_votes = 0
    lytic_votes     = 0
    if have_predictor:
        hc = _high_conf(phastyle)
        reasons.append(f"PhaStyle={phastyle['call']}"
                       + (f"({phastyle['prob']})" if phastyle.get("prob") else "")
                       + ("" if hc else " [low-conf]"))
        if hc and phastyle["call"] == _CALL_TEMPERATE:
            temperate_votes += 1
        elif hc and phastyle["call"] == _CALL_LYTIC:
            lytic_votes += 1

    if integrase["found"]:
        reasons.append("integrase annotated")

    if integrase["found"] or temperate_votes > 0:
        final = _CALL_TEMPERATE
    elif lytic_votes > 0:
        final = _CALL_LYTIC
    else:
        final = _CALL_UNCERTAIN
        if not have_predictor:
            reasons.append("no predictor available")

    temperate_flag = final == _CALL_TEMPERATE
    rationale = "; ".join(reasons) if reasons else "no evidence"
    return final, rationale, temperate_flag


# ── Output ─────────────────────────────────────────────────────────────────────

_HEADERS = [
    "sample_id", "candidate_id", "status", "final_call", "temperate_flag",
    "genomad_family", "phastyle_call", "phastyle_prob",
    "integrase_found", "integrase_hits", "rationale",
]


def _print_panel(candidate_id, rpt_dir, row, active_warnings) -> None:
    call = row["final_call"]
    color = {"temperate": "bold yellow", "lytic": "bold green",
             "chronic": "bold red"}.get(call, "bold white")
    flag_color = "bold red" if row["temperate_flag"] == "YES" else "bold green"

    lines = [
        "[bold]Lifestyle prediction[/bold]",
        f"  [cyan]Final call    :[/cyan] [{color}]{call.upper()}[/{color}]",
        f"  [cyan]Temperate flag:[/cyan] [{flag_color}]{row['temperate_flag']}[/{flag_color}]",
        "",
        "[bold]Evidence[/bold]",
        f"  [cyan]PhaStyle :[/cyan] {row['phastyle_call']} (p={row['phastyle_prob']})",
        f"  [cyan]Integrase:[/cyan] {row['integrase_found']}"
        + (f"  ({row['integrase_hits']})" if row['integrase_hits'] else ""),
        "",
        f"  [dim]{row['rationale']}[/dim]",
        "",
        "[dim]Prediction only — a lysogeny call can be confirmed experimentally if needed.[/dim]",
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
