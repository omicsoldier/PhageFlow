"""Run-level candidates manifest.

The candidate identifier (``{sample}_candidate_{NNN}``) is deliberately stable
and taxonomy-free so it never becomes misleading and survives
``--from-module`` resumes. This module gathers the *rich* per-candidate
information that lives spread across several reports — geNomad family (Module
05/06), the authoritative taxmyPHAGE genus/species (Module 10), lifestyle
(Module 09) and the genome-synthesis class (Module 14) — into a single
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
    "mean_depth", "rel_abundance_pct", "rel_abundance_tpm",
    "genomad_family",
    "taxmyphage_family", "taxmyphage_genus", "taxmyphage_species", "taxonomy_status",
    "lifestyle", "genome_class",
    "ensemble_completeness", "ensemble_agreement",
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
    rescue_cal = _read_rescue_calibrated(
        cfg.results(_RESCUE) / sample_id / f"{sample_id}_rescue_scored.tsv")
    manifest_path = cfg.reports_dir / MANIFEST_NAME

    # Relative abundance across THIS sample's candidates, from the mean read
    # depth already computed by Module 04/06 (no re-mapping). mean_depth is
    # proportional to reads-per-base (depth = reads × read_len / length), so a
    # depth-normalised share is a length-corrected relative abundance: TPM_i =
    # depth_i / Σ depth × 1e6 (read length is uniform within a sample and
    # cancels). Candidates with no coverage data are left blank.
    rel_pct, rel_tpm = _relative_abundance(candidates, rename)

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

        # Ensemble completeness: fuse CheckV completeness (meta) with the
        # reference-free rescue calibrated probability (looked up by the
        # representative contig) and temper by geNomad's virus score. All three
        # are optional — absent inputs degrade gracefully (see rescue.ensemble).
        ens = _ensemble_row(meta, rescue_cal)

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
            "mean_depth":         (meta.get("mean_depth") or "").strip(),
            "rel_abundance_pct":  rel_pct.get(candidate_id, ""),
            "rel_abundance_tpm":  rel_tpm.get(candidate_id, ""),
            "genomad_family":     genomad_family or "Unknown",
            "taxmyphage_family":  tax_family,
            "taxmyphage_genus":   tax_genus,
            "taxmyphage_species": tax_species,
            "taxonomy_status":    (tax.get("status") or "").strip(),
            "lifestyle":          (life.get("final_call") or "").strip(),
            "genome_class":       (ther.get("genome_class") or "").strip(),
            "ensemble_completeness": ens[0],
            "ensemble_agreement":    ens[1],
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
_RESCUE      = "rescue_signals"


def _read_rescue_calibrated(path: Path) -> dict[str, float]:
    """Map contig → calibrated completeness probability from the rescue scores.

    Reads ``<sample>_rescue_scored.tsv`` (written by Module RS). A missing or
    malformed file yields an empty map, so the ensemble simply falls back to
    CheckV alone.
    """
    out: dict[str, float] = {}
    path = Path(path)
    if not path.exists():
        return out
    try:
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                contig = (r.get("contig") or "").strip()
                val = r.get("calibrated_confidence")
                if not contig or val in (None, ""):
                    continue
                try:
                    out[contig] = float(val)
                except ValueError:
                    continue
    except OSError:
        return out
    return out


def _ensemble_row(meta: dict, rescue_cal: dict[str, float]) -> tuple[str, str]:
    """Return (ensemble_completeness, agreement) strings for one candidate.

    Fuses CheckV completeness, the rescue calibrated probability (looked up by
    the representative contig ``seq_name``) and geNomad's virus score via
    :func:`phageflow.rescue.ensemble.ensemble_completeness`. Returns empty
    strings only when there is no completeness evidence at all.
    """
    from phageflow.rescue.ensemble import ensemble_completeness

    checkv = _float_or_none(meta.get("completeness"))
    genomad = _float_or_none(meta.get("virus_score"))
    contig = (meta.get("seq_name") or "").strip()
    rescue = rescue_cal.get(contig)

    if checkv is None and rescue is None:
        return "", ""
    e = ensemble_completeness(checkv_completeness=checkv,
                              rescue_calibrated=rescue,
                              genomad_score=genomad)
    return f"{e.probability:.4f}", e.agreement


def _float_or_none(v) -> float | None:
    try:
        s = str(v).strip()
        return float(s) if s != "" else None
    except (TypeError, ValueError):
        return None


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


def _relative_abundance(candidates: list, rename: dict[str, dict]
                        ) -> tuple[dict[str, str], dict[str, str]]:
    """Per-candidate relative abundance from mean read depth.

    ``mean_depth`` (Module 04/06, already in ``rename_map``) is proportional to
    reads-per-base, so it is a length-corrected abundance signal. Normalising it
    across the sample's candidates gives:

      * ``rel_abundance_pct`` : share of summed depth (``depth_i / Σ depth × 100``)
      * ``rel_abundance_tpm`` : the same on the TPM scale (``× 1e6``), the
        standard transcripts/fragments-per-million style metric.

    Returns ``(pct, tpm)`` dicts keyed by candidate_id, holding formatted
    strings only for candidates with positive depth. When no candidate has
    coverage data both dicts are empty, so the manifest columns stay blank.
    """
    depth: dict[str, float] = {}
    for genome in candidates:
        cid = Path(genome).stem
        d = _float_or_none((rename.get(cid, {}) or {}).get("mean_depth"))
        if d and d > 0:
            depth[cid] = d

    total = sum(depth.values())
    if total <= 0:
        return {}, {}

    pct = {cid: f"{d / total * 100.0:.2f}" for cid, d in depth.items()}
    tpm = {cid: f"{d / total * 1_000_000.0:.1f}" for cid, d in depth.items()}
    return pct, tpm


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
