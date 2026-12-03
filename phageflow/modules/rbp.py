"""Module 11 — receptor-binding proteins (RBPs) and depolymerases.

The proteins at the tip of the phage tail decide **which host it adsorbs to and
how it breaches the cell surface**, so they are central to host-range and
therapeutic reasoning:

* **Receptor-binding proteins (RBPs)** — tail fibres, tailspikes, and baseplate
  components — recognise the primary host receptor and set strain-level
  specificity (Boeckaerts et al. 2022, *Sci Rep* 12:1676).
* **Depolymerases** — frequently tailspike enzymes carrying a polysaccharide
  lyase/hydrolase domain — degrade capsules, exopolysaccharide and biofilm. They
  are a sought-after therapeutic trait against encapsulated pathogens such as
  *Klebsiella pneumoniae* (Latka et al. 2017; Pires et al. 2016).

This module reuses the **structure-informed** annotations PhageFlow already
produces (Phold → Foldseek, falling back to Pharokka) and classifies each CDS by
protein-function signature — no new heavy dependency, so it always runs once a
genome has been annotated. An optional HMM set (e.g. PhageRBPdetect profiles)
can be supplied via ``rbp.hmm_db`` to add sequence-profile RBP evidence through
``hmmsearch``; it is skipped silently when absent.

Outputs per candidate: the RBP and depolymerase CDS with the evidence for each,
counts, and a ``has_depolymerase`` flag that the therapeutic scorecard surfaces
as a positive note.
"""
from __future__ import annotations

import csv
from pathlib import Path

from rich.panel import Panel

from phageflow.utils.config import Config
from phageflow.utils.logger import console, log_info, log_ok, log_step, log_warn
from phageflow.utils.tools import check_tool, mkdirs, run_silent

STEP = "11_rbp"

# ── Function-signature vocabularies ────────────────────────────────────────────
# Matched case-insensitively as substrings of the annotated product string.

_RBP_TERMS = (
    "receptor binding", "receptor-binding", "rbp",
    "tail fiber", "tail fibre", "tailspike", "tail spike",
    "long tail fiber", "short tail fiber", "side tail fiber",
    "central tail fiber", "distal tail", "l-shaped tail fiber",
    "baseplate", "host specificity protein", "adhesin",
)

# Unambiguous depolymerase / capsule-degrading enzyme signatures.
_DEPOLY_STRONG = (
    "depolymerase", "pectin lyase", "pectate lyase", "pectin/pectate lyase",
    "polysaccharide lyase", "alginate lyase", "sialidase", "neuraminidase",
    "endosialidase", "endo-n-acetylneuraminidase", "levanase", "dextranase",
    "rhamnosidase", "hyaluronidase", "chondroitinase", "sgnh",
    "exopolysaccharide", "capsular", "k-specific",
)

# Weaker enzymatic terms — only count as a depolymerase when fused to a
# tail/structural context (reduces false positives from generic hydrolases).
_DEPOLY_WEAK = ("lyase", "hydrolase", "esterase", "glycosidase",
                "galactosidase", "glucosidase", "xylosidase")
_TAIL_CONTEXT = ("tailspike", "tail spike", "tail fiber", "tail fibre",
                 "tail protein", "structural")


# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:       Config,
    sample_id: str,
    genome:    Path,
    force:     bool = False,
) -> Path:
    """Detect RBPs and depolymerases for a single candidate genome.

    Returns the per-candidate ``rbp_summary.tsv`` path.
    """
    genome       = Path(genome)
    candidate_id = genome.stem

    out_dir = cfg.results(STEP) / sample_id / candidate_id
    rpt_dir = cfg.reports(STEP) / sample_id / candidate_id
    mkdirs(out_dir, rpt_dir)

    summary_tsv = rpt_dir / f"{candidate_id}_rbp_summary.tsv"
    log_f       = rpt_dir / f"{candidate_id}_rbp.log"

    log_step(f"Module 11 — RBP + depolymerase  [{candidate_id}]")

    rc = getattr(cfg, "rbp", None)
    if rc is not None and not getattr(rc, "enabled", True):
        log_info("  RBP/depolymerase detection disabled in config — skipping")
        return summary_tsv

    if summary_tsv.exists() and not force:
        log_info("  Already screened — skipping  (--force to re-run)")
        return summary_tsv

    # ── Locate annotation (Phold preferred, Pharokka fallback) ───────────────
    ann_dir = cfg.results("06_annotation") / sample_id / candidate_id
    if not ann_dir.exists():
        legacy = cfg.results("06_annotation") / candidate_id
        if legacy.exists():
            ann_dir = legacy
    if not ann_dir.exists():
        log_warn(f"  Annotation directory not found: {ann_dir}. Run annotate first.")
        _write_summary(summary_tsv, _empty_row(sample_id, candidate_id, "no_annotation"))
        _update_aggregate(cfg.reports(STEP) / "rbp_aggregate.tsv",
                          _empty_row(sample_id, candidate_id, "no_annotation"))
        return summary_tsv

    cds = _load_cds(ann_dir, candidate_id)
    hits = _classify(cds)

    # ── Optional: PhageRBPdetect-style HMM evidence ──────────────────────────
    hmm_db = getattr(rc, "hmm_db", None) if rc is not None else None
    if hmm_db and check_tool("hmmsearch"):
        extra = _hmm_rbp_evidence(cfg, ann_dir, candidate_id, hmm_db, out_dir, log_f,
                                  evalue=float(getattr(rc, "evalue", 1e-5)))
        _merge_hmm(hits, extra)
    elif hmm_db and not check_tool("hmmsearch"):
        log_warn("  rbp.hmm_db set but hmmsearch not installed — profile step skipped")

    _write_detail(out_dir / f"{candidate_id}_rbp.tsv", hits)
    row = _summarise(sample_id, candidate_id, hits)
    _write_summary(summary_tsv, row)
    _update_aggregate(cfg.reports(STEP) / "rbp_aggregate.tsv", row)

    if hits:
        log_ok(f"  {row['n_rbp']} RBP + {row['n_depolymerase']} depolymerase CDS "
               f"(has_depolymerase={row['has_depolymerase']})")
    else:
        log_info("  No RBP / depolymerase CDS identified")

    _print_panel(candidate_id, rpt_dir, row, hits)
    return summary_tsv


# ── Annotation loading ──────────────────────────────────────────────────────────

def _load_cds(ann_dir: Path, candidate_id: str) -> list[dict]:
    """Return per-CDS {locus, product, source, confidence}.

    Phold's structure-informed per-CDS table is preferred; Pharokka's merged
    table is the fallback. Each CDS's single best product string is used.
    """
    phold = ann_dir / "phold" / f"{candidate_id}_per_cds_predictions.tsv"
    # phold filename varies slightly across versions; glob as a fallback
    if not phold.exists():
        cand = sorted((ann_dir / "phold").glob("*per_cds*predictions*.tsv")) \
            if (ann_dir / "phold").exists() else []
        phold = cand[0] if cand else phold

    rows: list[dict] = []
    if phold.exists():
        with open(phold, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                locus = (r.get("cds_id") or r.get("locus_tag") or "").strip()
                prod  = (r.get("product") or "").strip()
                if locus:
                    rows.append({
                        "locus": locus, "product": prod, "source": "phold",
                        "confidence": (r.get("annotation_confidence") or "").strip(),
                    })
        if rows:
            return rows

    # Fallback: Pharokka merged per-CDS
    merged = ann_dir / "pharokka" / f"{candidate_id}_cds_final_merged_output.tsv"
    if merged.exists():
        with open(merged, newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            headers = reader.fieldnames or []
            locus_col = next((c for c in ("gene", "locus_tag", "ID", "id", "seq_id")
                              if c in headers), "gene")
            for r in reader:
                locus = (r.get(locus_col) or "").strip()
                prod  = (r.get("annot") or r.get("product") or "").strip()
                if locus:
                    rows.append({"locus": locus, "product": prod,
                                 "source": "pharokka", "confidence": ""})
    return rows


# ── Classification ─────────────────────────────────────────────────────────────

def _classify(cds: list[dict]) -> list[dict]:
    """Tag each CDS as RBP and/or depolymerase by function signature."""
    hits: list[dict] = []
    for c in cds:
        prod_l = c["product"].lower()
        if not prod_l:
            continue
        is_rbp     = any(t in prod_l for t in _RBP_TERMS)
        is_depoly, why = _is_depolymerase(prod_l)
        if not (is_rbp or is_depoly):
            continue
        classes = []
        if is_rbp:
            classes.append("RBP")
        if is_depoly:
            classes.append("depolymerase")
        hits.append({
            "locus":      c["locus"],
            "product":    c["product"],
            "classes":    "+".join(classes),
            "evidence":   why or "annotation keyword",
            "source":     c["source"],
            "confidence": c["confidence"],
        })
    return hits


def _is_depolymerase(prod_l: str) -> tuple[bool, str]:
    for t in _DEPOLY_STRONG:
        if t in prod_l:
            return True, f"depolymerase signature: {t}"
    has_tail = any(t in prod_l for t in _TAIL_CONTEXT)
    if has_tail:
        for t in _DEPOLY_WEAK:
            if t in prod_l:
                return True, f"enzymatic tail protein: {t}"
    return False, ""


# ── Optional HMM (PhageRBPdetect-style) evidence ───────────────────────────────

def _hmm_rbp_evidence(cfg, ann_dir, candidate_id, hmm_db, out_dir, log_f, evalue) -> set[str]:
    """Return the set of loci hitting any RBP HMM profile (best-effort)."""
    hmm = _resolve_hmm(hmm_db)
    faa = ann_dir / "pharokka" / f"{candidate_id}.faa"
    if hmm is None or not faa.exists():
        return set()
    tbl = out_dir / f"{candidate_id}_rbp_hmm.tbl"
    cmd = ["hmmsearch", "--tblout", str(tbl), "-E", str(evalue),
           "--cpu", str(cfg.threads), str(hmm), str(faa)]
    try:
        run_silent(cmd, log_file=log_f)
    except Exception as e:  # noqa: BLE001 - never fatal
        log_warn(f"  RBP hmmsearch failed ({e}) — see {log_f}")
        return set()
    loci: set[str] = set()
    if tbl.exists():
        with open(tbl) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.split()
                if cols:
                    loci.add(cols[0])
    return loci


def _merge_hmm(hits: list[dict], hmm_loci: set[str]) -> None:
    """Add HMM-only RBP evidence and tag loci already found by annotation."""
    seen = {h["locus"] for h in hits}
    for h in hits:
        if h["locus"] in hmm_loci and "RBP" not in h["classes"]:
            h["classes"] = ("RBP+" + h["classes"]) if h["classes"] else "RBP"
            h["evidence"] += "; PhageRBPdetect HMM"
    for locus in hmm_loci - seen:
        hits.append({
            "locus": locus, "product": "(predicted RBP)", "classes": "RBP",
            "evidence": "PhageRBPdetect HMM", "source": "hmm", "confidence": "",
        })


def _resolve_hmm(db) -> Path | None:
    if not db:
        return None
    db = Path(db)
    if db.is_file():
        return db
    if db.is_dir():
        hmms = sorted(db.glob("*.hmm"))
        if hmms:
            return hmms[0]
    return None


# ── Summary / output ────────────────────────────────────────────────────────────

def _summarise(sample_id: str, candidate_id: str, hits: list[dict]) -> dict:
    rbp_loci    = [h["locus"] for h in hits if "RBP" in h["classes"]]
    depoly_loci = [h["locus"] for h in hits if "depolymerase" in h["classes"]]
    return {
        "sample_id":        sample_id,
        "candidate_id":     candidate_id,
        "status":           "ok",
        "n_rbp":            str(len(rbp_loci)),
        "n_depolymerase":   str(len(depoly_loci)),
        "has_depolymerase": "YES" if depoly_loci else "NO",
        "rbp_loci":         "; ".join(rbp_loci),
        "depolymerase_loci": "; ".join(depoly_loci),
    }


def _empty_row(sample_id: str, candidate_id: str, status: str) -> dict:
    return {
        "sample_id":        sample_id,
        "candidate_id":     candidate_id,
        "status":           status,
        "n_rbp":            "0",
        "n_depolymerase":   "0",
        "has_depolymerase": "NO",
        "rbp_loci":         "",
        "depolymerase_loci": "",
    }


_HEADERS = [
    "sample_id", "candidate_id", "status",
    "n_rbp", "n_depolymerase", "has_depolymerase",
    "rbp_loci", "depolymerase_loci",
]

_DETAIL_HEADERS = ["locus", "product", "classes", "evidence", "source", "confidence"]


def _write_detail(path: Path, hits: list[dict]) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=_DETAIL_HEADERS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for h in hits:
            w.writerow(h)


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


def _print_panel(candidate_id: str, rpt_dir: Path, row: dict, hits: list[dict]) -> None:
    depoly = row["has_depolymerase"] == "YES"
    color = "bold green" if depoly else ("cyan" if row["n_rbp"] != "0" else "dim")
    lines = [
        "[bold]Receptor-binding proteins & depolymerases[/bold]",
        f"  [cyan]RBP CDS          :[/cyan] {row['n_rbp']}",
        f"  [cyan]Depolymerase CDS :[/cyan] "
        f"[{'bold green' if depoly else 'dim'}]{row['n_depolymerase']}[/]"
        f"  (has_depolymerase={row['has_depolymerase']})",
    ]
    for h in hits[:6]:
        lines.append(f"    [dim]{h['locus']}  {h['classes']}: {h['product']}[/dim]")
    if len(hits) > 6:
        lines.append(f"    [dim]… {len(hits) - 6} more[/dim]")
    lines += [
        "",
        "[dim]Depolymerases degrade capsule/biofilm (therapeutic trait); RBPs set "
        "host specificity. Confirm by host-range / activity assays.[/dim]",
        "",
        "[bold]Output[/bold]",
        f"  Summary : {rpt_dir / (candidate_id + '_rbp_summary.tsv')}",
    ]
    console.print(Panel("\n".join(lines), border_style=color, expand=False))
