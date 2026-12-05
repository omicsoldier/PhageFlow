"""Run-level candidates manifest.

The candidate identifier (``{sample}_candidate_{NNN}``) is deliberately stable
and taxonomy-free so it never becomes misleading and survives
``--from-module`` resumes. This module gathers the *rich* per-candidate
information that lives spread across several reports — geNomad family (Module
05/06), the authoritative taxmyPHAGE genus/species (Module 10), lifestyle
(Module 09) and the therapeutic verdict (Module 14) — into a single
``reports/candidates_manifest.tsv`` and derives a human-readable
``display_name`` suitable as a provisional label for genome deposition.

It only *reads* existing reports and never fails the pipeline: any input that
is absent (a module that was skipped or not installed) simply leaves its
columns blank.
"""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path

from phageflow.modules.taxonomy import clean_rank
from phageflow.utils.config import Config
from phageflow.utils.logger import log_info, log_ok, log_step
from phageflow.utils.tsv import upsert_aggregate

MANIFEST_NAME = "candidates_manifest.tsv"

_HEADERS = [
    "sample_id", "candidate_id", "genome_sha1",
    "provisional_name", "display_name", "name_source", "name_changed",
    "species_cluster", "is_representative", "n_redundant_with",
    "length_bp", "completeness_pct", "topology", "checkv_quality", "tier",
    "genomad_family",
    "taxmyphage_family", "taxmyphage_genus", "taxmyphage_species", "taxonomy_status",
    "lifestyle", "therapeutic_verdict",
]


def build(cfg: Config, sample_id: str, candidates: list[Path]) -> Path | None:
    """Assemble/refresh the run-level manifest for *sample_id*'s candidates.

    Returns the manifest path, or ``None`` when there are no candidates.
    """
    if not candidates:
        return None

    log_step(f"Candidates manifest  [{sample_id}]")

    rename   = _read_rename_map(cfg.reports(_QUALITY) / sample_id / "rename_map.tsv")
    clusters = _read_clusters(cfg.reports(_COMPARE) / sample_id / "compare_clusters.tsv")
    manifest_path = cfg.reports_dir / MANIFEST_NAME

    for genome in candidates:
        candidate_id = Path(genome).stem
        meta = rename.get(candidate_id, {})
        clu  = clusters.get(candidate_id, {})
        tax  = _first_row(_summary(cfg, _TAXONOMY,  sample_id, candidate_id, "taxonomy"))
        life = _first_row(_summary(cfg, _LIFESTYLE, sample_id, candidate_id, "lifestyle"))
        ther = _first_row(_summary(cfg, _THERAPEUTIC, sample_id, candidate_id, "therapeutic"))

        genomad_family = (meta.get("genomad_family") or "").strip()
        tax_family     = clean_rank(tax.get("family"))
        tax_genus      = clean_rank(tax.get("genus"))
        tax_species    = clean_rank(tax.get("species"))

        # Name evolution, tracked: the provisional label is what Module 05/06
        # geNomad alone can say; the final display_name upgrades to the
        # authoritative taxmyPHAGE rank (Module 10) when available. Both are
        # recorded, with the rank the final name came from and whether it moved.
        provisional, _ = _label(candidate_id, "", "", genomad_family)
        display, source = _label(candidate_id, tax_genus, tax_family, genomad_family)

        row = {
            "sample_id":          sample_id,
            "candidate_id":       candidate_id,
            "genome_sha1":        _genome_sha1(genome),
            "provisional_name":   provisional,
            "display_name":       display,
            "name_source":        source,
            "name_changed":       "YES" if display != provisional else "NO",
            "species_cluster":    (clu.get("species_cluster") or "").strip(),
            "is_representative":  (clu.get("representative") or "").strip(),
            "n_redundant_with":   (clu.get("n_redundant_with") or "").strip(),
            "length_bp":          (meta.get("contig_length") or "").strip(),
            "completeness_pct":   (meta.get("completeness") or "").strip(),
            "topology":           (meta.get("topology") or "").strip(),
            "checkv_quality":     (meta.get("checkv_quality") or "").strip(),
            "tier":               (meta.get("tier") or "").strip(),
            "genomad_family":     genomad_family or "Unknown",
            "taxmyphage_family":  tax_family,
            "taxmyphage_genus":   tax_genus,
            "taxmyphage_species": tax_species,
            "taxonomy_status":    (tax.get("status") or "").strip(),
            "lifestyle":          (life.get("final_call") or "").strip(),
            "therapeutic_verdict": (ther.get("verdict") or "").strip(),
        }
        upsert_aggregate(manifest_path, _HEADERS, row)

    log_ok(f"  {len(candidates)} candidate(s) → {manifest_path}")
    log_info("  display_name is a provisional label — confirm before deposition.")
    return manifest_path


# ── Internals ──────────────────────────────────────────────────────────────────

_QUALITY     = "06_quality"
_LIFESTYLE   = "09_lifestyle"
_TAXONOMY    = "10_taxonomy"
_COMPARE     = "13_compare"
_THERAPEUTIC = "14_therapeutic"


def _genome_sha1(path: Path) -> str:
    """Content fingerprint of a candidate FASTA: a stable, run-independent
    identity for the phage, unaffected by how many other candidates share the
    sample or by the ``_NNN`` ordering. Hashes the upper-cased nucleotide
    sequence only (headers and whitespace ignored), so it survives re-naming.
    """
    h = hashlib.sha1()
    try:
        with open(path) as f:
            for line in f:
                if line.startswith(">"):
                    continue
                h.update(line.strip().upper().encode())
    except OSError:
        return ""
    return h.hexdigest()[:12]


def _read_clusters(path: Path) -> dict[str, dict]:
    """Map candidate_id → Module 13 cluster row (species_cluster, representative,
    n_redundant_with). Empty when comparative genomics did not run."""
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
    except Exception:
        return out
    return out


def _label(candidate_id: str, tax_genus: str, tax_family: str,
           genomad_family: str) -> tuple[str, str]:
    """Return ``(deposition_label, source_rank)`` from the best available rank.

    Precedence: taxmyPHAGE genus > taxmyPHAGE family > geNomad family >
    unclassified. ``source_rank`` names which one supplied the label, so the
    geNomad → taxmyPHAGE evolution stays traceable in the manifest.
    """
    if tax_genus:
        return f"{tax_genus} sp. {candidate_id}", "taxmyphage_genus"
    if tax_family and tax_family != "Unknown":
        return f"{tax_family} phage {candidate_id}", "taxmyphage_family"
    if genomad_family and genomad_family != "Unknown":
        return f"{genomad_family} phage {candidate_id}", "genomad_family"
    return f"unclassified phage {candidate_id}", "unclassified"


def _summary(cfg: Config, step: str, sample_id: str, candidate_id: str,
             kind: str) -> Path:
    return (cfg.reports(step) / sample_id / candidate_id
            / f"{candidate_id}_{kind}_summary.tsv")


def _first_row(path: Path) -> dict:
    """Return the first data row of a one-row summary TSV, or ``{}``."""
    path = Path(path)
    if not path.exists():
        return {}
    try:
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                return r
    except Exception:
        return {}
    return {}


def _read_rename_map(path: Path) -> dict[str, dict]:
    """Map candidate_id → representative metadata row from rename_map.tsv.

    A bin-rescue candidate spans several contigs sharing one candidate_id; the
    longest contig's row is kept as representative.
    """
    path = Path(path)
    out: dict[str, dict] = {}
    if not path.exists():
        return out
    try:
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cid = (r.get("candidate_id") or "").strip()
                if not cid:
                    continue
                prev = out.get(cid)
                if prev is None or _int(r.get("contig_length")) > _int(prev.get("contig_length")):
                    out[cid] = r
    except Exception:
        return out
    return out


def _int(v) -> int:
    try:
        return int(float(str(v)))
    except (TypeError, ValueError):
        return 0
