"""Final per-candidate output bundle.

The pipeline writes each candidate's artifacts across several module trees
(``results/07_annotation/…``, ``reports/08_resistance/…`` and so on). This
module gathers them into one curated folder per phage, grouped by Module 06
quality tier in a numbered subfolder (so a file browser lists the best
candidates first) and named ``{candidate_id}-{taxon}`` (id first, taxon as a
readable tag), so a candidate's sequence, annotation, plots and reports sit
together ready for hand-off or deposition::

    final/{sample}/{N_tier}/{candidate_id}-{taxon}/
    ├── REPORT.md            human-readable one-page summary
    ├── candidate.json       the manifest row + the list of bundled files
    ├── sequence/            the annotation-ready genome FASTA
    ├── annotation/          GBK / GFF / proteins / per-CDS predictions
    ├── plots/               circular genome map (PNG + SVG)
    └── reports/             the per-candidate 08–14 summary TSVs

The quality tiers are ``1_complete``, ``2_high-quality``, ``3_medium-quality``,
``4_large-nd`` and ``5_bin-rescue`` (a candidate with no recognised tier lands
in ``9_other``); the numeric prefix keeps the alphabetical sort in quality
order.

One extra folder is written once per *sample* (the assembly graph is shared by
all of a sample's candidates), as a backup for visual inspection in Bandage::

    final/{sample}/assembly_graph/   SPAdes GFA / FASTG (open in Bandage)

By default artifacts are *linked* (hard link, falling back to a symlink) so the
bundle adds no disk footprint; pass ``copy=True`` for a self-contained,
portable copy. It only ever reads existing outputs and never raises: anything
that is absent (a module that was skipped or not installed) is simply left out.
"""
from __future__ import annotations

import csv
import json
import os
import re
import shutil
from pathlib import Path

from phageflow.modules.manifest import MANIFEST_NAME
from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_info, log_ok, log_step, log_warn, log_detail, is_summary,
)
from phageflow.utils.tools import find_annotation_proteins, mkdirs

_ANNOTATION = "07_annotation"
_QUALITY = "06_quality"
_ASSEMBLY = "03_assembly"

# SPAdes assembly-graph files retained by Module 03's cleanup, backed up once per
# sample for visual inspection in Bandage (preferred graph first).
_GRAPH_FILES = (
    "assembly_graph_with_scaffolds.gfa",
    "assembly_graph_after_simplification.gfa",
    "assembly_graph.gfa",
    "assembly_graph.fastg",
)

# Per-candidate report summaries to collect, keyed by the module's reports step.
_SUMMARY_STEPS = {
    "08_resistance":    "resistance",
    "09_lifestyle":     "lifestyle",
    "10_taxonomy":      "taxonomy",
    "11_counterdefense": "counterdefense",
    "12_rbp":           "rbp",
    "14_therapeutic":   "therapeutic",
}


def run(
    cfg:        Config,
    sample_id:  str,
    candidates: list[Path] | None = None,
    *,
    copy:       bool = False,
    force:      bool = False,
) -> list[Path]:
    """Build the final bundle for *sample_id*'s candidates.

    *candidates* defaults to every annotation-ready FASTA of the sample. Returns
    the list of bundle directories created (one per candidate).
    """
    if candidates is None:
        ann_ready = cfg.results(_QUALITY) / sample_id / "annotation_ready" / "phages"
        candidates = sorted(ann_ready.glob("*.fasta")) if ann_ready.exists() else []
    if not candidates:
        log_warn(f"  [{sample_id}] No candidates to bundle")
        return []

    log_step(f"Final output bundle  [{sample_id}]")
    manifest = _read_manifest(cfg.reports_dir / MANIFEST_NAME)
    final_root = cfg.final_dir / sample_id

    made: list[Path] = []
    for genome in candidates:
        candidate_id = Path(genome).stem
        row = manifest.get(candidate_id, {})
        # Group by Module 06 quality tier (complete / high-quality / …) in a
        # numbered subfolder so a file browser lists the best candidates first.
        # Within it: id first + a short taxon tag. A single hyphen marks the
        # id/taxon boundary — ids and slugs only ever contain word chars and
        # underscores, so '-' is never ambiguous.
        dest = final_root / _tier_dir(row) / f"{candidate_id}-{_taxon_slug(row)}"
        bundled = _bundle_one(cfg, sample_id, candidate_id, genome, dest,
                              row, copy=copy, force=force)
        made.append(dest)
        # One line per candidate floods a virome's final bundle; in summary mode
        # route it to detail (-v) and keep only the "{n} bundle(s) under …" total.
        (log_detail if is_summary() else log_ok)(
            f"  {candidate_id} → {dest}  ({len(bundled)} file(s))")

    _place_assembly_graph(cfg, sample_id, final_root, copy=copy, force=force)

    log_info(f"  {len(made)} bundle(s) under {final_root}")
    return made


def _place_assembly_graph(cfg, sample_id, final_root, *, copy, force):
    """Back up the retained SPAdes assembly graph once per sample (Bandage input)."""
    spades_dir = cfg.results(_ASSEMBLY) / f"{sample_id}_spades"
    if not spades_dir.is_dir():
        return
    dest = final_root / "assembly_graph"
    mkdirs(dest)
    placed: list[str] = []
    for name in _GRAPH_FILES:
        _place(spades_dir / name, dest / name, placed, copy=copy, force=force)
    if placed:
        log_ok(f"  assembly graph → {dest}  ({len(placed)} file(s), open in Bandage)")


# ── Internals ──────────────────────────────────────────────────────────────────

def _bundle_one(cfg, sample_id, candidate_id, genome, dest, row, *, copy, force):
    """Populate one candidate's bundle directory; return the relative paths put in."""
    ann_dir = cfg.results(_ANNOTATION) / sample_id / candidate_id
    pharokka = ann_dir / "pharokka"
    plots = ann_dir / "plots"

    mkdirs(dest, dest / "sequence", dest / "annotation", dest / "plots", dest / "reports")
    placed: list[str] = []

    # sequence
    _place(Path(genome), dest / "sequence" / f"{candidate_id}.fasta",
           placed, copy=copy, force=force)

    # annotation: Pharokka GBK is the canonical annotation output
    _place(pharokka / f"{candidate_id}.gbk",
           dest / "annotation" / f"{candidate_id}.gbk", placed, copy=copy, force=force)
    _place(pharokka / f"{candidate_id}.gff",
           dest / "annotation" / f"{candidate_id}.gff", placed, copy=copy, force=force)
    _place(pharokka / f"{candidate_id}_cds_final_merged_output.tsv",
           dest / "annotation" / f"{candidate_id}_cds_final_merged_output.tsv",
           placed, copy=copy, force=force)
    proteins = find_annotation_proteins(ann_dir, candidate_id)
    if proteins:
        _place(proteins, dest / "annotation" / f"{candidate_id}_proteins.faa",
               placed, copy=copy, force=force)

    # plots
    if plots.exists():
        for img in sorted(plots.glob("*.png")) + sorted(plots.glob("*.svg")):
            _place(img, dest / "plots" / img.name, placed, copy=copy, force=force)

    # per-candidate report summaries
    for step, kind in _SUMMARY_STEPS.items():
        src = (cfg.reports(step) / sample_id / candidate_id
               / f"{candidate_id}_{kind}_summary.tsv")
        if src.exists():
            _place(src, dest / "reports" / src.name, placed, copy=copy, force=force)

    # generated (never links): machine-readable row + human-readable page
    (dest / "candidate.json").write_text(
        json.dumps({"candidate": row, "files": placed}, indent=2) + "\n")
    (dest / "REPORT.md").write_text(_report_md(candidate_id, row, placed))
    return placed


def _place(src: Path, dst: Path, placed: list[str], *, copy: bool, force: bool) -> None:
    """Link (or copy) *src* → *dst*, idempotently. Missing sources are skipped."""
    src = Path(src)
    if not src.exists() or src.stat().st_size == 0:
        return
    if dst.exists() or dst.is_symlink():
        if not force:
            placed.append(_rel(dst))
            return
        dst.unlink()
    try:
        if copy:
            shutil.copy2(src, dst)
        else:
            try:
                os.link(src, dst)          # hard link: no extra disk, same filesystem
            except OSError:
                os.symlink(src.resolve(), dst)  # cross-device: fall back to symlink
    except OSError as e:
        log_warn(f"    could not place {dst.name}: {e}")
        return
    placed.append(_rel(dst))


def _rel(p: Path) -> str:
    """Path relative to the candidate bundle root (…/sequence/x.fasta)."""
    return str(Path(p.parent.name) / p.name)


def _slug(text: str) -> str:
    """Filesystem-safe slug: word chars kept, runs of others → single underscore."""
    s = re.sub(r"[^0-9A-Za-z]+", "_", text).strip("_")
    return s or "unclassified"


def _taxon_slug(row: dict) -> str:
    """Short taxon tag for the final folder name, by descending rank precedence:
    taxmyPHAGE genus → taxmyPHAGE family → geNomad family → ``unclassified``.
    Rank words (``sp.``/``phage``) are intentionally omitted, and the candidate
    id is not included here — the caller prepends it as ``{candidate_id}-``."""
    for key in ("taxmyphage_genus", "taxmyphage_family", "genomad_family"):
        v = (row.get(key) or "").strip()
        if v and v != "Unknown":
            return _slug(v)
    return "unclassified"


# Module 06 quality tiers → numbered final/ subfolder. The numeric prefix keeps
# a file browser's alphabetical sort in quality order (complete first), which a
# bare tier name would not ("large-nd" sorts before "medium-quality"). A
# candidate whose tier is missing or unrecognised lands in a trailing bucket.
_TIER_DIRS: dict[str, str] = {
    "complete":        "1_complete",
    "high-quality":    "2_high-quality",
    "medium-quality":  "3_medium-quality",
    "large-nd":        "4_large-nd",
    "bin-rescue":      "5_bin-rescue",
}
_TIER_DIR_OTHER = "9_other"


def _tier_dir(row: dict) -> str:
    """Numbered quality-tier subfolder for a candidate, from its manifest row.
    Falls back to ``checkv_quality`` then to a trailing ``9_other`` bucket."""
    tier = (row.get("tier") or row.get("checkv_quality") or "").strip().lower()
    return _TIER_DIRS.get(tier, _TIER_DIR_OTHER)


def _read_manifest(path: Path) -> dict[str, dict]:
    path = Path(path)
    out: dict[str, dict] = {}
    if not path.exists():
        return out
    try:
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cid = (r.get("candidate_id") or "").strip()
                if cid:
                    out[cid] = r
    except OSError:
        return out
    return out


def _report_md(candidate_id: str, row: dict, placed: list[str]) -> str:
    """One-page Markdown summary from the manifest row."""
    def g(k: str, default: str = "—") -> str:
        v = (row.get(k) or "").strip()
        return v if v else default

    lines = [
        f"# {g('display_name', candidate_id)}",
        "",
        f"- **Candidate ID**: `{candidate_id}`",
        f"- **Genome SHA1**: `{g('genome_sha1')}`",
        f"- **Length**: {g('length_bp')} bp · **Completeness**: {g('completeness_pct')}%"
        f" · **Topology**: {g('topology')} · **CheckV**: {g('checkv_quality')}",
        f"- **Taxonomy (taxmyPHAGE)**: {g('taxmyphage_family')} / "
        f"{g('taxmyphage_genus')} / {g('taxmyphage_species')} "
        f"({g('taxonomy_status')})",
        f"- **geNomad family**: {g('genomad_family')}",
        f"- **Lifestyle**: {g('lifestyle')}",
        f"- **Genome class**: {g('genome_class')}",
        "",
        "> `display_name` is a provisional label — confirm before deposition.",
        "",
        "## Bundled files",
        "",
    ]
    lines += [f"- `{p}`" for p in placed] or ["- (none found)"]
    lines += ["", "## Provenance",
              "Generated by `phageflow bundle`; artifacts are linked from the "
              "per-module `results/` and `reports/` trees. Re-run with `--copy` "
              "for a self-contained, portable bundle.", ""]
    return "\n".join(lines)
