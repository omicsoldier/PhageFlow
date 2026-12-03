"""Module 10 — anti-defense (counter-defense) arsenal prediction.

Bacteria carry an expanding arsenal of anti-phage immune systems (restriction-
modification, CRISPR-Cas, BREX, CBASS, Pycsar, Thoeris, Gabija, …). Phages, in
turn, encode **anti-defense** proteins that neutralise these systems, and the
set a phage carries is a direct predictor of which hosts it can productively
infect — information of first-order importance for therapy and host-range
reasoning.

Where the ``resistance`` module (07) screens for traits that would make a phage
*unsafe* (AMR, virulence, toxins) and reports host-targeting defense systems,
this module screens for the phage's *offensive* capability against host
immunity. It searches the candidate's predicted proteins against the
**dbAPIS** collection of anti-prokaryotic immune-system protein families
(Yan et al. 2024, *Nucleic Acids Res* 52:D419 — https://bcb.unl.edu/dbAPIS)
with HMMER, and reports, per candidate, which anti-defense families are present
and which host immune systems they are known to antagonise.

The module is entirely **optional**: it is auto-skipped when ``hmmsearch`` is
not installed or no dbAPIS database is configured, so stock installations are
unaffected. It never fails the pipeline.
"""
from __future__ import annotations

import csv
from pathlib import Path

from rich.panel import Panel

from phageflow.utils.config import Config
from phageflow.utils.logger import console, log_info, log_ok, log_step, log_warn
from phageflow.utils.tools import check_tool, mkdirs, run_silent

STEP = "10_counterdefense"


# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:       Config,
    sample_id: str,
    genome:    Path,
    force:     bool = False,
) -> Path:
    """Predict the anti-defense arsenal of a single candidate genome.

    Parameters
    ----------
    genome : nucleotide FASTA of one candidate (annotation_ready/phages/*.fasta);
             used only to derive the candidate id — the proteins come from the
             Pharokka output of Module 06.

    Returns
    -------
    Path to the per-candidate ``counterdefense_summary.tsv``.
    """
    genome       = Path(genome)
    candidate_id = genome.stem

    out_dir = cfg.results(STEP) / sample_id / candidate_id
    rpt_dir = cfg.reports(STEP) / sample_id / candidate_id
    mkdirs(out_dir, rpt_dir)

    summary_tsv = rpt_dir / f"{candidate_id}_counterdefense_summary.tsv"
    log_f       = rpt_dir / f"{candidate_id}_counterdefense.log"

    log_step(f"Module 10 — counter-defense arsenal  [{candidate_id}]")

    cd = getattr(cfg, "counterdefense", None)
    if cd is not None and not getattr(cd, "enabled", True):
        log_info("  counter-defense disabled in config — skipping")
        return summary_tsv

    if summary_tsv.exists() and not force:
        log_info("  Already screened — skipping  (--force to re-run)")
        return summary_tsv

    active_warnings: list[str] = []

    # ── Gate: tool + database ────────────────────────────────────────────────
    if not check_tool("hmmsearch"):
        log_warn("  hmmsearch (HMMER) not installed — counter-defense skipped "
                 "(conda install -c bioconda hmmer)")
        _write_summary(summary_tsv, _empty_row(sample_id, candidate_id, "no_hmmsearch"))
        _update_aggregate(cfg.reports(STEP) / "counterdefense_aggregate.tsv",
                          _empty_row(sample_id, candidate_id, "no_hmmsearch"))
        return summary_tsv

    hmm = _resolve_hmm(getattr(cd, "db", None) if cd is not None else None)
    if hmm is None:
        log_warn("  No dbAPIS database configured (counterdefense.db) — skipped. "
                 "Download from https://bcb.unl.edu/dbAPIS")
        _write_summary(summary_tsv, _empty_row(sample_id, candidate_id, "no_db"))
        _update_aggregate(cfg.reports(STEP) / "counterdefense_aggregate.tsv",
                          _empty_row(sample_id, candidate_id, "no_db"))
        return summary_tsv

    # ── Locate candidate proteins (Pharokka .faa from Module 06) ─────────────
    faa = _find_proteins(cfg, sample_id, candidate_id)
    if faa is None:
        log_warn("  Predicted proteins (.faa) not found — run annotate first")
        _write_summary(summary_tsv, _empty_row(sample_id, candidate_id, "no_proteins"))
        _update_aggregate(cfg.reports(STEP) / "counterdefense_aggregate.tsv",
                          _empty_row(sample_id, candidate_id, "no_proteins"))
        return summary_tsv

    evalue = float(getattr(cd, "evalue", 1e-5)) if cd is not None else 1e-5
    tbl    = out_dir / f"{candidate_id}_dbapis.tbl"

    cmd = [
        "hmmsearch",
        "--tblout", str(tbl),
        "-E", str(evalue),
        "--cpu", str(cfg.threads),
        str(hmm), str(faa),
    ]
    try:
        run_silent(cmd, log_file=log_f)
    except Exception as e:  # noqa: BLE001 - never fatal
        log_warn(f"  hmmsearch failed ({e}) — see {log_f}")
        _write_summary(summary_tsv, _empty_row(sample_id, candidate_id, "hmmsearch_error"))
        _update_aggregate(cfg.reports(STEP) / "counterdefense_aggregate.tsv",
                          _empty_row(sample_id, candidate_id, "hmmsearch_error"))
        return summary_tsv

    family_map = _load_family_map(hmm)
    hits = _parse_tblout(tbl, family_map)

    _write_detail(out_dir / f"{candidate_id}_counterdefense.tsv", hits)
    row = _summarise(sample_id, candidate_id, hits)
    _write_summary(summary_tsv, row)
    _update_aggregate(cfg.reports(STEP) / "counterdefense_aggregate.tsv", row)

    if hits:
        log_ok(f"  {len(hits)} anti-defense hit(s) — systems targeted: "
               f"{row['systems_targeted'] or 'unknown'}")
    else:
        log_info("  No anti-defense proteins detected")

    _print_panel(candidate_id, rpt_dir, row, active_warnings)
    return summary_tsv


# ── Database / input resolution ────────────────────────────────────────────────

def _resolve_hmm(db) -> Path | None:
    """Resolve the configured dbAPIS path to a single ``.hmm`` file."""
    if not db:
        return None
    db = Path(db)
    if db.is_file():
        return db
    if db.is_dir():
        # Prefer a concatenated profile, else the first .hmm present.
        for name in ("dbAPIS.hmm", "dbapis.hmm", "all.hmm"):
            if (db / name).exists():
                return db / name
        hmms = sorted(db.glob("*.hmm"))
        if hmms:
            return hmms[0]
    return None


def _find_proteins(cfg, sample_id: str, candidate_id: str) -> Path | None:
    """Return the Pharokka amino-acid FASTA for this candidate, if present."""
    base = cfg.results("06_annotation") / sample_id / candidate_id
    candidates = [base / "pharokka" / f"{candidate_id}.faa"]
    # legacy layout (before per-sample scoping)
    legacy = cfg.results("06_annotation") / candidate_id
    candidates.append(legacy / "pharokka" / f"{candidate_id}.faa")
    for p in candidates:
        if p.exists() and p.stat().st_size > 0:
            return p
    return None


def _load_family_map(hmm: Path) -> dict:
    """Best-effort family → antagonised-immune-system map from dbAPIS metadata.

    dbAPIS ships a family information table; if one sits next to the HMM file we
    use it to translate family names into the immune system each one counters.
    When absent, hits are reported by family name only.
    """
    mapping: dict = {}
    db_dir = hmm.parent
    for pat in ("*family*info*.tsv", "*family*.tsv", "*APIS*.tsv", "*metadata*.tsv"):
        for meta in sorted(db_dir.glob(pat)):
            try:
                with open(meta, newline="") as f:
                    reader = csv.DictReader(f, delimiter="\t")
                    fam_col = _first_col(reader.fieldnames, ("family", "apis", "name", "id"))
                    sys_col = _first_col(reader.fieldnames,
                                         ("immune_system", "target", "defense_system",
                                          "system", "antagonize", "antagonizes"))
                    if not fam_col or not sys_col:
                        continue
                    for r in reader:
                        fam = (r.get(fam_col) or "").strip()
                        sys = (r.get(sys_col) or "").strip()
                        if fam and sys:
                            mapping[fam] = sys
                    if mapping:
                        return mapping
            except Exception:
                continue
    return mapping


def _first_col(fieldnames, keys) -> str | None:
    if not fieldnames:
        return None
    lower = {c.lower(): c for c in fieldnames}
    for k in keys:
        if k in lower:
            return lower[k]
    return None


# ── hmmsearch parsing ──────────────────────────────────────────────────────────

def _parse_tblout(tbl: Path, family_map: dict) -> list[dict]:
    """Parse an hmmsearch ``--tblout`` table into per-protein best hits.

    Columns (whitespace-delimited): 1=target(protein) 3=query(HMM family)
    5=full-sequence E-value 6=full-sequence score.  A protein may hit several
    families; we keep its single best (lowest E-value) hit.
    """
    best: dict[str, dict] = {}
    if not tbl.exists():
        return []
    with open(tbl) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.split()
            if len(cols) < 6:
                continue
            protein = cols[0]
            family  = cols[2]
            try:
                evalue = float(cols[4])
                score  = float(cols[5])
            except ValueError:
                continue
            prev = best.get(protein)
            if prev is None or evalue < prev["evalue"]:
                best[protein] = {
                    "protein":       protein,
                    "family":        family,
                    "immune_system": family_map.get(family, ""),
                    "evalue":        evalue,
                    "score":         score,
                }
    return sorted(best.values(), key=lambda h: h["evalue"])


def _summarise(sample_id: str, candidate_id: str, hits: list[dict]) -> dict:
    families = sorted({h["family"] for h in hits})
    systems  = sorted({h["immune_system"] for h in hits if h["immune_system"]})
    return {
        "sample_id":        sample_id,
        "candidate_id":     candidate_id,
        "status":           "ok",
        "n_anti_defense":   str(len(hits)),
        "n_families":       str(len(families)),
        "families":         "; ".join(families),
        "systems_targeted": "; ".join(systems),
    }


def _empty_row(sample_id: str, candidate_id: str, status: str) -> dict:
    return {
        "sample_id":        sample_id,
        "candidate_id":     candidate_id,
        "status":           status,
        "n_anti_defense":   "0",
        "n_families":       "0",
        "families":         "",
        "systems_targeted": "",
    }


# ── Output ─────────────────────────────────────────────────────────────────────

_HEADERS = [
    "sample_id", "candidate_id", "status",
    "n_anti_defense", "n_families", "families", "systems_targeted",
]

_DETAIL_HEADERS = ["protein", "family", "immune_system", "evalue", "score"]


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


def _print_panel(candidate_id: str, rpt_dir: Path, row: dict, warnings: list[str]) -> None:
    n = row["n_anti_defense"]
    color = "bold green" if n != "0" else "dim"
    lines = [
        "[bold]Counter-defense arsenal[/bold]",
        f"  [cyan]Anti-defense proteins :[/cyan] [{color}]{n}[/{color}]"
        f"  ({row['n_families']} family/families)",
        f"  [cyan]Host systems targeted :[/cyan] {row['systems_targeted'] or '[dim]unknown[/dim]'}",
    ]
    if row["families"]:
        lines.append(f"  [cyan]Families              :[/cyan] [dim]{row['families']}[/dim]")
    lines += [
        "",
        "[dim]Predicted from dbAPIS HMM profiles — a larger arsenal suggests a "
        "broader host range; confirm infectivity experimentally.[/dim]",
        "",
        "[bold]Output[/bold]",
        f"  Summary : {rpt_dir / (candidate_id + '_counterdefense_summary.tsv')}",
    ]
    console.print(Panel("\n".join(lines), border_style=color, expand=False))
