"""Per-sample mini-summary printed at the end of a ``phageflow run`` sample.

A single compact digest that replaces scrolling back through every module's
output: how the sample was processed and what was recovered, from the run-level
candidates manifest plus the genome-rescue reconciliation. It is **read-only**
and **never fatal** — anything absent is simply left out.

Fragment awareness
------------------
A single phage genome can be reported as several candidates — either
near-identical duplicates (collapsed by the Module 13 comparison into one
``species_cluster``) or genuine **fragments of one molecule** that the assembly
left broken and the genome-rescue step linked back together (reconciliation
groups spanning more than one contig). The digest surfaces both so that "5
candidates" is not mistaken for "5 distinct genomes".
"""
from __future__ import annotations

import csv
from pathlib import Path

from rich import box
from rich.panel import Panel
from rich.table import Table

from phageflow.modules.manifest import MANIFEST_NAME
from phageflow.utils.config import Config
from phageflow.utils.logger import console, get_verbosity, VERBOSITY_QUIET

_RESCUE = "rescue_signals"

# checkv_quality / tier values that mean the genome is essentially whole.
_COMPLETE_TIERS = {"complete", "high-quality", "high quality", "hq"}


def summarize(cfg: Config, sample_id: str, candidates: list[Path],
              host_label: str = "") -> None:
    """Print the per-sample mini-summary. Silent at QUIET verbosity."""
    if get_verbosity() <= VERBOSITY_QUIET or not candidates:
        return
    try:
        rows = _manifest_rows(cfg, sample_id, candidates)
        recon = _reconciliation(cfg, sample_id)
        console.print(_render(sample_id, rows, recon, host_label, len(candidates)))
    except Exception:  # pragma: no cover - a digest must never break a run
        return


# ── Rendering ────────────────────────────────────────────────────────────────

def _render(sample_id, rows, recon, host_label, n_candidates):
    table = Table(box=box.SIMPLE_HEAD, expand=True, pad_edge=False, show_edge=False)
    table.add_column("candidate", overflow="fold", ratio=3)
    table.add_column("length", justify="right", no_wrap=True)
    table.add_column("compl%", justify="right", no_wrap=True)
    table.add_column("abund%", justify="right", no_wrap=True)
    table.add_column("topology", no_wrap=True)
    table.add_column("tier", no_wrap=True)
    table.add_column("taxonomy", overflow="fold", ratio=3)
    table.add_column("lifestyle", no_wrap=True)

    for r in rows:
        table.add_row(
            r.get("display_name") or r.get("candidate_id") or "—",
            _kb(r.get("length_bp")),
            _pct(r.get("completeness_pct")),
            _pct(r.get("rel_abundance_pct")),
            r.get("topology") or "—",
            r.get("tier") or r.get("checkv_quality") or "—",
            _taxon(r),
            r.get("lifestyle") or "—",
        )

    header = [f"[step]Summary · {sample_id}[/step]"]
    if host_label:
        header.append(f"host-removal: {host_label}")
    header.append(f"candidates: {n_candidates}")

    frag = _fragment_note(rows, recon, n_candidates)
    body = [table]
    if frag:
        body = [table, "", *(f"[warn]⚠[/warn] {line}" for line in frag)]

    from rich.console import Group
    return Panel(Group(*body), title="  ·  ".join(header),
                 title_align="left", border_style="cyan", box=box.ROUNDED)


def _fragment_note(rows, recon, n_candidates) -> list[str]:
    """Lines warning that several candidates may be one genome."""
    notes: list[str] = []

    # (1) Module 13 redundancy: distinct species clusters < candidates.
    clusters = {(r.get("species_cluster") or "").strip()
                for r in rows if (r.get("species_cluster") or "").strip()}
    if clusters and len(clusters) < n_candidates:
        notes.append(
            f"{n_candidates} candidates collapse into {len(clusters)} genome(s) by "
            f"redundancy (Module 13).")

    # (2) Rescue reconciliation: groups that link >1 contig = linked fragments.
    multi = [g for g in recon if g > 1]
    if multi:
        notes.append(
            f"rescue linked fragments in {len(multi)} reconciliation group(s) "
            f"(up to {max(multi)} contigs).")

    # (3) Fallback: several incomplete candidates and no clustering evidence.
    if not notes:
        incompletes = sum(
            1 for r in rows
            if (r.get("tier") or r.get("checkv_quality") or "").strip().lower()
            not in _COMPLETE_TIERS)
        if incompletes > 1:
            notes.append(
                f"{incompletes} incomplete candidates — check whether they are "
                f"fragments of one genome (reconciliation / ANI).")
    return notes


# ── Data access ──────────────────────────────────────────────────────────────

def _manifest_rows(cfg: Config, sample_id: str, candidates: list[Path]) -> list[dict]:
    """Manifest rows for this sample's candidates, in candidate order."""
    path = cfg.reports_dir / MANIFEST_NAME
    wanted = [Path(c).stem for c in candidates]
    by_id: dict[str, dict] = {}
    if path.exists():
        try:
            with open(path, newline="") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    if (r.get("sample_id") or "").strip() == sample_id:
                        by_id[(r.get("candidate_id") or "").strip()] = r
        except OSError:
            pass
    return [by_id.get(cid, {"candidate_id": cid}) for cid in wanted]


def _reconciliation(cfg: Config, sample_id: str) -> list[int]:
    """List of ``n_contigs`` per genome-rescue reconciliation group (empty if none)."""
    path = (cfg.results(_RESCUE) / sample_id / f"{sample_id}_reconciliation.tsv")
    out: list[int] = []
    if not Path(path).exists():
        return out
    try:
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                try:
                    out.append(int(float(r.get("n_contigs", 0))))
                except (TypeError, ValueError):
                    continue
    except OSError:
        return out
    return out


# ── Formatting helpers ───────────────────────────────────────────────────────

def _kb(v) -> str:
    try:
        n = int(float(v))
    except (TypeError, ValueError):
        return "—"
    return f"{n/1000:.1f} kb" if n >= 1000 else f"{n} bp"


def _pct(v) -> str:
    try:
        return f"{float(v):.0f}"
    except (TypeError, ValueError):
        return "—"


def _taxon(r: dict) -> str:
    species = (r.get("taxmyphage_species") or "").strip()
    genus = (r.get("taxmyphage_genus") or "").strip()
    fam = (r.get("genomad_family") or "").strip()
    return species or genus or fam or "—"
