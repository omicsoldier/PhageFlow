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

Three folders are written once per *sample* (shared by all of its candidates)::

    final/{sample}/00_SUMMARY/           run-level provenance:
      ├── SUMMARY.md                     candidate table + genome-group section
      ├── candidates_manifest.tsv        the master candidate table
      └── compare_*.tsv                  Module 13 fragments / clusters / matrix
    final/{sample}/reconciled_genomes/   for each Module 13 fragment group, its
      └── G*_fragments.fasta             member contigs as SEPARATE records
                                         (unordered — not a single sequence)
    final/{sample}/assembly_graph/       SPAdes GFA / FASTG (open in Bandage)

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

from collections import Counter

from rich.panel import Panel

from phageflow.modules.manifest import MANIFEST_NAME
from phageflow.utils.config import Config
from phageflow.utils.logger import (
    console, log_ok, log_step, log_warn, log_detail, is_summary,
)
from phageflow.utils.tools import find_annotation_proteins, mkdirs

_ANNOTATION = "07_annotation"
_QUALITY = "06_quality"
_ASSEMBLY = "03_assembly"
_COMPARE = "13_compare"

# Run-level folders written once per sample (sort before the numbered tiers).
_SUMMARY_DIR = "00_SUMMARY"
_RECONCILED_DIR = "reconciled_genomes"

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
    # Which candidates Module 13 reconciled into one fragmented genome, so each
    # candidate's bundle can say it is a fragment (and not be mistaken for a
    # separate phage), and the group's contigs can be gathered in one place.
    frag_by_cand, frag_groups = _read_fragment_groups(
        cfg.reports(_COMPARE) / sample_id / "compare_fragments.tsv")
    final_root = cfg.final_dir / sample_id
    genome_by_cand = {Path(g).stem: Path(g) for g in candidates}

    made: list[Path] = []
    for genome in candidates:
        candidate_id = Path(genome).stem
        row = dict(manifest.get(candidate_id, {}))
        # Surface the reconciliation group (computed by Module 13) on the row so
        # candidate.json / REPORT.md record it.
        frag = frag_by_cand.get(candidate_id)
        if frag:
            row["genome_group"] = frag["fragment_group"]
            row["genome_group_members"] = ", ".join(frag["members"])
            row["genome_group_completeness"] = frag["group_combined_completeness"]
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

    # Run-level: a summary folder (tables + a readable page) and, for each
    # reconciled multi-fragment genome, its member contigs gathered in one file.
    _write_run_summary(cfg, sample_id, final_root, manifest, candidates,
                       frag_groups, force=force)
    _write_reconciled_genomes(final_root, frag_groups, genome_by_cand, force=force)

    _print_bundle_panel(sample_id, final_root, made, manifest, candidates,
                        frag_groups, _read_viral_survey(cfg, sample_id))
    return made


def _print_bundle_panel(sample_id, final_root, made, manifest, candidates,
                        frag_groups, survey) -> None:
    """One completion panel for the final bundle: how many candidates landed in
    each quality tier, how many reconciled genome groups, and where to look."""
    tier_counts = Counter(
        _tier_dir(dict(manifest.get(Path(g).stem, {}))) for g in candidates)
    tier_str = "  ".join(f"{d.split('_', 1)[1]} {tier_counts[d]}"
                         for d in sorted(tier_counts))

    lines = [
        "[bold]Bundled candidates[/bold]",
        f"  [cyan]Total        :[/cyan] {len(made)} candidate bundle(s)",
        f"  [cyan]By tier      :[/cyan] {tier_str or '—'}",
    ]
    n_groups = len(frag_groups)
    if n_groups:
        n_frag_cands = sum(len(g.get("members", [])) for g in frag_groups.values())
        lines.append(
            f"  [cyan]Genome groups:[/cyan] {n_groups} reconciled "
            f"({n_frag_cands} fragment candidate(s)) [dim]→ count each group as "
            "ONE phage[/dim]")
    if survey:
        lines.append(
            f"  [cyan]Viral survey :[/cyan] {survey['known']} ({survey['pct']}%) "
            "of retained reads match known viruses [dim](informational)[/dim]")

    lines += [
        "",
        "[bold]Where to look[/bold]",
        f"  Final bundles : {final_root}",
        f"  Run summary   : {final_root / _SUMMARY_DIR / 'SUMMARY.md'}",
    ]
    if n_groups:
        lines.append(f"  Genome groups : {final_root / _RECONCILED_DIR}")
    if (final_root / 'assembly_graph').exists():
        lines.append(f"  Assembly graph: {final_root / 'assembly_graph'}  "
                     "[dim](open in Bandage)[/dim]")

    console.print(Panel("\n".join(lines),
                        title=f"[bold green]Final output bundle — {sample_id}"
                              "[/bold green]",
                        border_style="green", padding=(0, 2)))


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


def _read_fragment_groups(path: Path):
    """Read Module 13's ``compare_fragments.tsv`` into reconciliation groups.

    Returns ``(by_cand, groups)`` where ``groups`` maps a group id (``G1`` …) to
    ``{members, completeness}`` and ``by_cand`` maps each member candidate to its
    group. Singletons and unreadable/absent files yield empty maps."""
    path = Path(path)
    groups: dict[str, dict] = {}
    by_cand: dict[str, dict] = {}
    if not path.exists():
        return by_cand, groups
    try:
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                gid = (r.get("fragment_group") or "").strip()
                cid = (r.get("candidate_id") or "").strip()
                if not cid or gid.lower() in ("", "singleton"):
                    continue
                g = groups.setdefault(gid, {
                    "members": [],
                    "completeness": (r.get("group_combined_completeness") or "").strip(),
                })
                g["members"].append(cid)
    except OSError:
        return {}, {}
    for gid, g in groups.items():
        for cid in g["members"]:
            by_cand[cid] = {
                "fragment_group": gid,
                "members": g["members"],
                "group_combined_completeness": g["completeness"],
            }
    return by_cand, groups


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
    ]
    if row.get("genome_group"):
        lines += [
            f"> **Fragment of reconciled genome {row['genome_group']}** — "
            f"Module 13 links candidates {row.get('genome_group_members', '')} "
            f"as fragments of one genome (combined completeness "
            f"{row.get('genome_group_completeness', '?')}%). Treat them as ONE "
            f"phage, not several; see `00_SUMMARY/` and `reconciled_genomes/`.",
            "",
        ]
    lines += [
        "## Bundled files",
        "",
    ]
    lines += [f"- `{p}`" for p in placed] or ["- (none found)"]
    lines += ["", "## Provenance",
              "Generated by `phageflow bundle`; artifacts are linked from the "
              "per-module `results/` and `reports/` trees. Re-run with `--copy` "
              "for a self-contained, portable bundle.", ""]
    return "\n".join(lines)


def _write_run_summary(cfg, sample_id, final_root, manifest, candidates,
                       groups, *, force) -> None:
    """Write ``final/{sample}/00_SUMMARY/``: copies of the run-level tables that
    explain the candidate set (manifest + Module 13 comparison) plus a readable
    ``SUMMARY.md``, so the bundle carries its own provenance (MIUViG-style)."""
    sdir = final_root / _SUMMARY_DIR
    mkdirs(sdir)
    # The summary folder is the portable face of the bundle, so always copy
    # (never link) these small tables.
    _place(cfg.reports_dir / MANIFEST_NAME, sdir / MANIFEST_NAME, [],
           copy=True, force=force)
    comp = cfg.reports(_COMPARE) / sample_id
    for name in ("compare_fragments.tsv", "compare_clusters.tsv",
                 "compare_similarity_matrix.tsv"):
        _place(comp / name, sdir / name, [], copy=True, force=force)
    survey = _read_viral_survey(cfg, sample_id)
    if survey:
        _place(survey["path"], sdir / survey["path"].name, [],
               copy=True, force=force)
    (sdir / "SUMMARY.md").write_text(
        _summary_md(sample_id, manifest, candidates, groups, survey))


def _read_viral_survey(cfg, sample_id):
    """Read the Module 02 viral-survey TSV headline, if present. Returns
    ``{total, known, pct, path}`` or ``None`` (the survey is optional)."""
    path = cfg.reports("02_host_removal") / sample_id / f"{sample_id}_viral_survey.tsv"
    if not path.exists():
        return None
    total = known = None
    pct = ""
    try:
        with open(path) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                if cols[0] == "total_pairs" and len(cols) >= 2:
                    total = cols[1]
                elif cols[0] == "known_viral" and len(cols) >= 3:
                    known, pct = cols[1], cols[2]
    except OSError:
        return None
    if total is None or known is None:
        return None
    return {"total": total, "known": known, "pct": pct, "path": path}


def _summary_md(sample_id, manifest, candidates, groups, survey=None) -> str:
    """One-page run summary: a candidate table (in the given quality order) and a
    genome-groups section listing reconciled fragments."""
    lines = [
        f"# PhageFlow summary — {sample_id}",
        "",
        f"{len(candidates)} candidate(s) bundled, grouped by Module 06 quality "
        "tier under `../`.",
        "",
        "| candidate | tier | length (bp) | compl % | topology | taxonomy | lifestyle | genome group |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for genome in candidates:
        cid = Path(genome).stem
        r = manifest.get(cid, {})
        def g(k, d="—"):
            v = (r.get(k) or "").strip()
            return v if v else d
        tax = g("taxmyphage_genus") if g("taxmyphage_genus") != "—" else g("genomad_family")
        lines.append(
            f"| `{cid}` | {g('tier', g('checkv_quality'))} | {g('length_bp')} | "
            f"{g('completeness_pct')} | {g('topology')} | {tax} | {g('lifestyle')} | "
            f"{g('genome_group') if r.get('genome_group') else '—'} |")
    if groups:
        lines += ["", "## Reconciled genome groups",
                  "",
                  "Module 13 links these candidates as **fragments of one "
                  "genome** (short reads cannot span the repeats that break "
                  "them). Count each group as ONE phage. The member contigs are "
                  "gathered — unordered, not scaffolded — in "
                  "`../reconciled_genomes/`; long-read or hybrid sequencing is "
                  "needed to close them (Elek et al. 2023; Nayfach et al. 2021).",
                  ""]
        for gid, grp in sorted(groups.items()):
            comp = grp.get("completeness") or "?"
            lines.append(f"- **{gid}** ({comp}% combined): "
                         f"{', '.join(grp['members'])}")
    if survey:
        lines += ["", "## Viral survey (informational)",
                  "",
                  f"Of {survey['total']} read pairs retained after host "
                  f"removal, **{survey['known']} ({survey['pct']}%)** match "
                  "known viruses (viral-specific Kraken2 DB). A low fraction is "
                  "expected — novel phages do not match reference viruses and "
                  "are recovered by geNomad/CheckV. See "
                  f"`{survey['path'].name}`.",
                  ""]
    lines.append("")
    return "\n".join(lines)


def _write_reconciled_genomes(final_root, groups, genome_by_cand,
                              *, force) -> None:
    """For each multi-fragment group, gather its member contigs into one
    MULTI-RECORD FASTA. Fragments are kept as separate records — never
    concatenated into one sequence, since they are not ordered or oriented
    (INSDC deposits a split genome as separate contigs, not a fused sequence)."""
    multi = {gid: g for gid, g in groups.items()
             if len([m for m in g["members"] if m in genome_by_cand]) >= 2}
    if not multi:
        return
    out_dir = final_root / _RECONCILED_DIR
    mkdirs(out_dir)
    (out_dir / "README.txt").write_text(
        "Each G*.fasta holds the contigs that Module 13 reconciled into ONE\n"
        "genome, as SEPARATE records. They are NOT ordered, oriented or\n"
        "scaffolded — do not treat a file as a single contiguous sequence.\n"
        "Long-read or hybrid sequencing is needed to close these genomes.\n")
    for gid, g in multi.items():
        members = [m for m in g["members"] if m in genome_by_cand]
        dest = out_dir / f"{gid}_fragments.fasta"
        if dest.exists() and not force:
            continue
        chunks: list[str] = []
        for cid in members:
            try:
                text = Path(genome_by_cand[cid]).read_text()
            except OSError:
                continue
            if text and not text.endswith("\n"):
                text += "\n"
            chunks.append(text)
        if chunks:
            dest.write_text("".join(chunks))
