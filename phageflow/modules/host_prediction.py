"""Module 15 — CRISPR spacer-based host prediction (SpacePHARER).

Computes a *computational* host prediction for each candidate phage genome by
matching prokaryotic CRISPR spacers against the candidate's six-frame-translated
ORFs with SpacePHARER (Zhang et al. 2021, *Bioinformatics* 37:3364), which adapts
the MMseqs2 search core to short spacer sequences and aggregates spacer hits into
phage–host matches with a controlled false-discovery rate (FDR).

This fills the one therapy-relevant axis the pipeline did not compute: Module 14
reported host range as "requires experimental confirmation". It stays a
*prediction* — spacer matching has high precision but partial coverage (only a
fraction of phages carry a spacer hit), so for isolates whose propagation host is
already known it is independent confirmation rather than discovery, and for
metagenomic candidates it is a lead, not a verdict.

No new dependency burden beyond a single leaf binary: SpacePHARER embeds the
MMseqs2 core (already a PhageFlow dependency via Pharokka) and installs from
bioconda as one package with no Python deps. The spacer catalogue
(``spacers_dion_et_al_2021`` — the CRISPROpenDB spacer set of Dion et al. 2021,
carrying host taxonomy) is fetched by ``phageflow download-databases
--spacepharer`` and configured as ``databases.spacepharer``.

Run-level (all candidates of a sample at once), like Module 13. Self-skips
cleanly when spacepharer or the spacer DB is absent, so it never breaks a run.

Per candidate it reports the predicted host (taxonomy where the spacer DB
provides it, else the matching host accession), the SpacePHARER combined score,
the spacer-hit count and the FDR used; aggregated for Module 14 to surface.
"""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

from rich.panel import Panel

from phageflow.utils.config import Config
from phageflow.utils.logger import (
    console, is_compact, log_completion, log_info, log_ok, log_step, log_warn,
)
from phageflow.utils.tools import check_tool, mkdirs, run_silent
from phageflow.utils.tsv import summary_is_final, upsert_aggregate

STEP = "15_host_prediction"

_TOOL = "spacepharer"

_HEADERS = [
    "sample_id", "candidate_id", "status",
    "predicted_host", "host_rank", "host_taxid",
    "s_comb", "n_spacer_hits", "n_host_matches",
]

# MMseqs2 taxonomy ranks, most-specific first — used to pick the most informative
# label when the per-target LCA file reports a rank/name pair.
_RANK_ORDER = (
    "species", "genus", "family", "order", "class", "phylum",
    "superkingdom", "kingdom", "no rank",
)


# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:       Config,
    sample_id: str,
    genomes:   list[Path],
    force:     bool = False,
) -> Path:
    """Predict the host of every candidate of *sample_id* (run-level).

    Parameters
    ----------
    genomes : the sample's candidate FASTAs (annotation_ready/phages/*.fasta).

    Returns
    -------
    Path to the per-sample ``{sample_id}_host_prediction.tsv`` detail table.
    """
    genomes = [Path(g) for g in genomes]
    rpt_dir = cfg.reports(STEP) / sample_id
    out_dir = cfg.results(STEP) / sample_id
    detail_tsv = rpt_dir / f"{sample_id}_host_prediction.tsv"
    aggregate  = cfg.reports(STEP) / "host_prediction_aggregate.tsv"
    log_f      = cfg.log_file(sample_id, "host_prediction")

    if not is_compact():
        log_step(f"Module 15 — host prediction  [{sample_id}]")

    hp = getattr(cfg, "host_prediction", None)
    if hp is not None and not getattr(hp, "enabled", True):
        log_info("  host prediction disabled in config — skipping")
        return detail_tsv

    # ── Self-skip when the optional tool / DB is absent (never fatal) ─────────
    db = getattr(cfg.databases, "spacepharer", None)
    if not db or not Path(db).exists():
        log_info("  spacepharer DB not configured — skipping  "
                 "(install with: phageflow download-databases --spacepharer)")
        return detail_tsv
    if not check_tool(_TOOL):
        log_warn("  spacepharer not installed — host prediction skipped  "
                 "(conda install -c bioconda spacepharer)")
        return detail_tsv
    if not genomes:
        log_info("  No candidates — skipping")
        return detail_tsv

    if not force and summary_is_final(detail_tsv):
        log_info("  Already predicted — skipping  (--force to re-run)")
        return detail_tsv

    fdr = float(getattr(hp, "fdr", 0.05)) if hp is not None else 0.05

    mkdirs(rpt_dir, out_dir)
    work = out_dir / "tmp"
    if work.exists():
        shutil.rmtree(work, ignore_errors=True)
    mkdirs(work)

    try:
        predictions = _run_spacepharer(cfg, genomes, Path(db), work, fdr, log_f)
    except Exception as e:  # noqa: BLE001 — never fatal to the pipeline
        log_warn(f"  spacepharer failed ({e}) — see {log_f}")
        shutil.rmtree(work, ignore_errors=True)
        return detail_tsv

    rows = _parse_predictions(sample_id, genomes, predictions)
    shutil.rmtree(work, ignore_errors=True)

    _write_detail(detail_tsv, rows)
    for row in rows:
        upsert_aggregate(aggregate, _HEADERS, row)

    n_pred = sum(1 for r in rows if r["predicted_host"])
    compact_summary = f"host predicted for {n_pred}/{len(rows)} candidate(s)"
    log_completion(sample_id, compact_summary,
                   lambda: _print_panel(sample_id, rpt_dir, rows, fdr))
    if not is_compact():
        log_ok(f"  {compact_summary}")
    return detail_tsv


# ── SpacePHARER invocation ──────────────────────────────────────────────────────

def _run_spacepharer(cfg, genomes, db, work, fdr, log_f) -> Path:
    """Build target/control set DBs from the candidates and run predictmatch.

    Returns the predictions ``.tsv`` path. The spacer DB (``db``) is the query
    set created by ``download-databases --spacepharer`` and already carries host
    taxonomy, so SpacePHARER also writes a ``*_lca_per_target.tsv`` mapping each
    candidate genome file to its host LCA.
    """
    threads   = str(cfg.threads)
    target    = work / "targetSetDB"
    control   = work / "controlSetDB"
    out_tsv   = work / "predictions.tsv"
    paths     = [str(g) for g in genomes]

    # Target set = candidate genomes; control set = the same genomes with their
    # ORFs reversed, against which no true spacer match is expected (SpacePHARER
    # uses it to calibrate the S_comb cutoff at the requested FDR).
    run_silent([_TOOL, "createsetdb", *paths, str(target), str(work / "tmp_t"),
                "--threads", threads], log_file=log_f)
    run_silent([_TOOL, "createsetdb", *paths, str(control), str(work / "tmp_c"),
                "--reverse-fragments", "1", "--threads", threads], log_file=log_f)
    run_silent([_TOOL, "predictmatch", str(db), str(target), str(control),
                str(out_tsv), str(work / "tmp_p"),
                "--fdr", str(fdr), "--threads", threads], log_file=log_f)
    return out_tsv


# ── Output parsing ──────────────────────────────────────────────────────────────

def _contig_to_candidate(genomes: list[Path]) -> dict:
    """Map every contig accession (FASTA header first token) to its candidate id."""
    mapping: dict = {}
    for g in genomes:
        cid = g.stem
        try:
            with open(g) as fh:
                for line in fh:
                    if line.startswith(">"):
                        acc = line[1:].split()[0].strip()
                        if acc:
                            mapping[acc] = cid
        except OSError:
            continue
    return mapping


def _parse_lca_per_target(predictions: Path) -> dict:
    """Return {candidate_id: (taxid, rank, name)} from the ``*_lca_per_target.tsv``.

    SpacePHARER appends this file when the spacer (query) DB carries taxonomy.
    Its first column is the phage genome *file name*; the remaining columns are
    the MMseqs2 taxonomy fields (taxID, rank, scientific name). Parsed
    defensively because exact column counts vary by SpacePHARER build.
    """
    out: dict = {}
    for cand in predictions.parent.glob("*_lca_per_target.tsv"):
        try:
            with open(cand) as fh:
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 2:
                        continue
                    cid = Path(parts[0].strip()).stem
                    taxid = parts[1].strip() if len(parts) > 1 else ""
                    rank  = parts[2].strip() if len(parts) > 2 else ""
                    name  = parts[3].strip() if len(parts) > 3 else ""
                    if cid and (name or (taxid and taxid != "0")):
                        out[cid] = (taxid, rank, name)
        except OSError:
            continue
    return out


def _parse_matches(predictions: Path, contig2cand: dict) -> dict:
    """Aggregate SpacePHARER match lines per candidate.

    Match lines start with ``#``: ``prok_acc  phage_acc  S_comb  num_hits`` and,
    when the spacer DB has taxonomy, extra appended taxonomy columns. Returns
    {candidate_id: {best_host, s_comb, n_hits, n_matches, tax}}.
    """
    agg: dict = {}
    if not predictions.exists():
        return agg
    with open(predictions) as fh:
        for line in fh:
            if not line.startswith("#"):
                continue
            f = line[1:].rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            prok, phage = f[0].strip(), f[1].strip()
            try:
                s_comb = float(f[2]); n_hits = int(float(f[3]))
            except ValueError:
                continue
            cid = contig2cand.get(phage) or contig2cand.get(Path(phage).stem) \
                or Path(phage).stem
            tax = [c.strip() for c in f[4:] if c.strip()]
            cur = agg.get(cid)
            if cur is None:
                agg[cid] = {"best_host": prok, "s_comb": s_comb,
                            "n_hits": n_hits, "n_matches": 1, "tax": tax}
            else:
                cur["n_matches"] += 1
                if s_comb > cur["s_comb"]:
                    cur.update(best_host=prok, s_comb=s_comb, n_hits=n_hits, tax=tax)
    return agg


def _parse_predictions(sample_id, genomes, predictions) -> list[dict]:
    contig2cand = _contig_to_candidate(genomes)
    matches     = _parse_matches(predictions, contig2cand)
    lca         = _parse_lca_per_target(predictions)

    rows: list[dict] = []
    for g in genomes:
        cid = g.stem
        m = matches.get(cid)
        tax = lca.get(cid)
        host = rank = taxid = ""
        if tax:
            taxid, rank, host = tax
        if not host and m:
            # Fall back to taxonomy appended on the match line, else the host
            # accession SpacePHARER matched.
            host = (m["tax"][-1] if m.get("tax") else "") or m["best_host"]
        rows.append({
            "sample_id":     sample_id,
            "candidate_id":  cid,
            "status":        "ok",
            "predicted_host": host,
            "host_rank":     rank,
            "host_taxid":    taxid,
            "s_comb":        f"{m['s_comb']:.3f}" if m else "",
            "n_spacer_hits": str(m["n_hits"]) if m else "0",
            "n_host_matches": str(m["n_matches"]) if m else "0",
        })
    return rows


def _write_detail(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=_HEADERS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def _print_panel(sample_id: str, rpt_dir: Path, rows: list[dict], fdr: float) -> None:
    predicted = [r for r in rows if r["predicted_host"]]
    color = "bold green" if predicted else "dim"
    lines = [
        "[bold]CRISPR spacer host prediction (SpacePHARER)[/bold]",
        f"  [cyan]Candidates     :[/cyan] {len(rows)}",
        f"  [cyan]With a host hit:[/cyan] {len(predicted)}   [dim](FDR ≤ {fdr})[/dim]",
    ]
    for r in predicted[:8]:
        rank = f" ({r['host_rank']})" if r["host_rank"] else ""
        lines.append(f"    [dim]{r['candidate_id']}[/dim] → {r['predicted_host']}{rank}"
                     f"  [dim]S={r['s_comb']}, hits={r['n_spacer_hits']}[/dim]")
    if len(predicted) > 8:
        lines.append(f"    [dim]… {len(predicted) - 8} more[/dim]")
    lines += [
        "",
        "[dim]Prediction only — spacer matching has high precision but partial[/dim]",
        "[dim]coverage; confirm host range experimentally.[/dim]",
        "",
        "[bold]Output[/bold]",
        f"  Table : {rpt_dir / (sample_id + '_host_prediction.tsv')}",
    ]
    console.print(Panel("\n".join(lines), border_style=color, expand=False))
