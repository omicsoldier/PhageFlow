"""PhageFlow Module 06 — Genome quality assessment and selection (CheckV).

Goal: evaluate viral contigs from viral_id, assign quality tiers based on
completeness and genome integrity, dereplicate near-identical genomes, and
produce annotation-ready FASTA files for annotate.py.

Tool: CheckV end-to-end (Nayfach et al. 2021, Nat Biotechnol 39:578)
  CheckV estimates genome completeness via two complementary methods:
  AAI-based    : amino acid identity against curated viral genome DB.
                 Most precise when a close reference exists in the DB.
  HMM-based    : gene-content lower bound using viral protein HMMs.
                 Used for novel lineages without close DB references.
                 Tends to UNDERESTIMATE completeness for divergent viruses;
                 a contig reporting 40-49% completeness via HMM may be
                 genuinely complete but divergent from all DB entries.

Quality tiers (priority order)
  complete     : CheckV = Complete (DTR or ITR detected in sequence)
                 → annotation_ready/phages/
  high-quality : completeness ≥ 90%
                 → annotation_ready/phages/
  medium-quality: completeness ≥ min_completeness (default 50%)
                 MIUViG standard for medium-quality draft genomes.
                 Roux et al. 2019 (Nat Biotechnol 37:505).
                 → annotation_ready/phages/
  large-nd     : Not-determined, length ≥ large_nd_rescue_bp (20 kb),
                 ≥ 1 viral gene. Captures large divergent phages with no
                 CheckV reference. Jumbo phages (>200 kb) frequently fall
                 in this tier (Al-Shayeb et al. 2020, Nature 578:425).
                 → annotation_ready/phages/
  lq-draft     : length ≥ length_rescue (10 kb), ≥ min_viral_genes (1).
                 Candidate for co-binning by taxonomy.
                 → drafts/ or bin-rescue
  bin-rescue   : LQ drafts of the same naming_level with combined
                 length ≥ min_bin_rescue_bp (30 kb). Captures fragmented
                 genomes where no single contig meets quality thresholds.
                 → annotation_ready/phages/ (multi-contig FASTA)
  discarded    : length < min_contig_bp or no viral genes.

Topology resolution (CheckV > geNomad, confirmed > predicted)
  CheckV termini_type takes precedence over geNomad topology prediction:
  CheckV confirms DTR/ITR by detecting ≥20 bp terminal repeats in the
  actual assembled sequence. geNomad predicts topology from sequence
  composition, which is less reliable for novel lineages.
  Priority: CheckV DTR → DTR (circular, most tailed dsDNA phages)
            CheckV ITR → ITR (linear with ITR, e.g. T7-like phages)
            CheckV NA  → geNomad topology or "No terminal repeats"
  Downstream: DTR → circular genome map + dnaapler reorientation
              ITR → linear genome map + dnaapler terL detection
              other → linear genome map

Dereplication strategy (ANI-based, strain-level)
  Applied to single-contig annotation_ready candidates only.
  Large genomes (≥20 kb): blastn all-vs-all (ANI ≥ 95%, coverage ≥ 80%).
    blastn detects near-identical non-overlapping fragments that mash
    misses due to disjoint k-mer content (see quality.py BLAST discussion).
  Small genomes (<20 kb): minimap2 asm5 all-vs-all (identity ≥ 95%,
    max coverage ≥ 80%). mash is unreliable at this size range due to
    sparse k-mer sketch sampling.
  Fallbacks: mash → cd-hit-est if blastn/minimap2 unavailable.
  Threshold: 95% ANI = ICTV species boundary (Turner et al. 2021,
    Arch Virol 166:2633). Clusters at 95% retain strain-level diversity.
  Within each cluster: longest contig is kept as representative.

Special case warnings (never discards)
  Concatemers : kmer_freq > 1.5 OR genome_copies > 1.5.
                High-coverage lytic replication generates DNA concatemers.
                The sequence is valid; the contig may represent N linked
                genome copies. Common in purified phage preparations.
  Host genes  : host_genes > 0 indicates possible residual contamination
                that survived host removal. Inspect contamination.tsv.

Coverage validation (read recruitment)
  Post-dereplication, post-host-removal reads are mapped back to
  annotation_ready candidates using bwa-mem2.
  Metrics: mean_depth, breadth (≥1x positions), CV (depth uniformity).
  breadth < 95%: uncovered region — possible assembly gap or chimera.
  CV > 1.5     : uneven depth — possible concatemer or chimeric assembly.
  Roux et al. 2019 (eLife 8:e42923) — read recruitment as genome integrity
  validation; Nayfach et al. 2021 (Nat Biotechnol 39:578).

Output layout
  results/06_quality/{sample_id}/
    annotation_ready/phages/   {sample_id}_{N:03d}.fasta        (e.g. uce01_001)
    annotation_ready/proviruses/
    drafts/                    {sample_id}_draft_{N:03d}.fasta
    checkv/                    raw CheckV output
  reports/06_quality/{sample_id}/
    rename_map.tsv             contig→candidate + all metadata (critical link)
    quality_summary.tsv        module-level statistics
    coverage/                  read recruitment BAM + depth TSV
"""
from __future__ import annotations
import csv
import math
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Optional

from rich.panel import Panel
from rich.progress import (
    Progress, SpinnerColumn, TextColumn,
    BarColumn, MofNCompleteColumn, TimeElapsedColumn,
)

from phageflow.modules.ani import compute_ani_af, pyskani_available
from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_detail, log_ok, log_warn, log_error, console,
)
from phageflow.utils.tools import require_tools, run_silent, run_pipeline, q, mkdirs

STEP  = "06_quality"
TOOLS = ["checkv"]

# Quality tier constants
_TIER_COMPLETE  = "complete"
_TIER_HQ        = "high-quality"
_TIER_MQ        = "medium-quality"
_TIER_LARGE_ND  = "large-nd"
_TIER_LQ_DRAFT  = "lq-draft"
_TIER_BIN       = "bin-rescue"
_TIER_DEREP     = "dereplicated"
_TIER_DISCARD   = "discarded"

# Tiers that go to annotation_ready (before dereplication / co-binning)
_ANNOTATION_TIERS = {_TIER_COMPLETE, _TIER_HQ, _TIER_MQ, _TIER_LARGE_ND}

# CheckV quality column values
_CKV_COMPLETE = "Complete"
_CKV_HQ       = "High-quality"
_CKV_MQ       = "Medium-quality"
_CKV_LQ       = "Low-quality"
_CKV_ND       = "Not-determined"

# Mash ANI dereplication threshold (>98% ANI → same strain)
# ICTV species boundary is 95% ANI. Turner et al. 2021, Arch Virol 166:2633.
_MASH_DIST_THRESH = 0.02

# BLAST-based dereplication thresholds (used for large genomes, more sensitive than mash)
# 95% ANI = ICTV species boundary (Turner et al. 2021, Arch Virol 166:2633)
# 80% coverage = minimum overlap to consider same genome
_BLAST_ANI_THRESH = 95.0
_BLAST_COV_THRESH = 0.80

# Genome size threshold for dereplication method selection.
# < threshold : minimap2 asm5 (mash unreliable on small genomes — sparse sketch)
# ≥ threshold : mash (fast pairwise on full genome k-mer content)
_SMALL_GENOME_THRESH = 20_000

# ANI-based dereplication thresholds (MIUViG species-level vOTU clustering).
# Preferred method: skani ANI + aligned fraction, which is robust to circular
# rotation / strand because the whole-genome aligned fraction is rotation-
# invariant (Shaw & Yu 2023, Nat Methods 20:1661). Thresholds follow the vOTU
# standard of 95% ANI over 85% aligned fraction of the shorter genome
# (Roux et al. 2019, Nat Biotechnol 37:29 [MIUViG]; Nayfach et al. 2021,
# Nat Biotechnol 39:578 [CheckV aniclust]; representative pick per dRep,
# Olm et al. 2017, ISME J 11:2864).
_ANI_DEREP_THRESH = 95.0   # % ANI
_AF_DEREP_THRESH  = 85.0   # % aligned fraction (max of the two genomes)

# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:          Config,
    sample_id:    str,
    virus_fna:    Path,
    force:        bool = False,
    metadata_tsv: Optional[Path] = None,
) -> tuple[Path, Path]:
    """Assess quality, dereplicate, and select annotation-ready viral genomes.

    Returns (ann_phages, drafts_dir) paths.
    """
    virus_fna = Path(virus_fna)
    out_dir   = cfg.results(STEP) / sample_id
    rpt_dir   = cfg.reports(STEP) / sample_id
    checkv_dir = out_dir / "checkv"
    ann_phages = out_dir / "annotation_ready" / "phages"
    ann_prov   = out_dir / "annotation_ready" / "proviruses"
    drafts_dir = out_dir / "drafts"
    log_f      = cfg.log_file(sample_id, "quality")
    mkdirs(out_dir, rpt_dir, checkv_dir, ann_phages, ann_prov, drafts_dir)

    log_step(f"Module 06 — quality  [{sample_id}]")
    log_info(f"  Viral FASTA : {virus_fna}")

    if not virus_fna.exists() or virus_fna.stat().st_size == 0:
        log_warn("  Viral FASTA is empty — no candidates to evaluate.")
        return ann_phages, drafts_dir

    # Auto-discover metadata from viral_id step if not provided
    if metadata_tsv is None:
        metadata_tsv = cfg.results("05_viral_id") / f"{sample_id}_metadata.tsv"
    if not Path(metadata_tsv).exists():
        log_warn(
            f"  viral_id metadata not found at {metadata_tsv}. "
            "Topology and genetic_code will use CheckV/defaults."
        )
        metadata_tsv = None

    # Check if annotation_ready already has outputs (for idempotency)
    existing = list(ann_phages.glob("*.fasta"))
    if existing and not force:
        log_info(
            f"  {len(existing)} candidate(s) already in annotation_ready — "
            "skipping  (--force to re-run)"
        )
        return ann_phages, drafts_dir

    # Clear output dirs if re-running
    if force:
        for d in [ann_phages, ann_prov, drafts_dir]:
            shutil.rmtree(d, ignore_errors=True)
            d.mkdir(parents=True, exist_ok=True)

    db = cfg.databases.checkv
    if not db or not Path(db).exists():
        log_error(
            "  CheckV database not found. "
            "Set databases.checkv in config.yaml or run: "
            "checkv download_database databases/checkv_db"
        )
        raise FileNotFoundError(f"CheckV database not found: {db}")

    require_tools(*TOOLS)
    active_warnings: list[str] = []

    with Progress(
        SpinnerColumn(spinner_name="dots2"),
        TextColumn("[bold cyan]{task.description:<60}"),
        BarColumn(bar_width=20, complete_style="cyan", finished_style="green"),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
        console=console,
        transient=True,
    ) as progress:
        task = progress.add_task("Initializing...", total=6)

        # ── Step 1: CheckV ────────────────────────────────────────────────────
        progress.update(task, description="[1/6] CheckV  — completeness + quality assessment")
        _run_checkv(virus_fna, checkv_dir, Path(db), cfg.threads, log_f, force)
        progress.advance(task)

        # ── Step 2: Load results + assign tiers ───────────────────────────────
        progress.update(task, description="[2/6] Parsing quality results + assigning tiers")
        checkv_rows = _load_checkv_results(checkv_dir)
        metadata    = _load_metadata(metadata_tsv) if metadata_tsv else {}
        seqs        = _load_fasta(virus_fna)

        contigs     = _assign_tiers(checkv_rows, metadata, cfg)
        _warn_special_cases(contigs, active_warnings, cfg)
        progress.advance(task)

        # ── Step 3: Dereplication ─────────────────────────────────────────────
        progress.update(task, description="[3/6] Dereplicating annotation_ready candidates")
        contigs = _dereplicate(contigs, seqs, cfg.threads, active_warnings)
        # Warn about redundancy AFTER dereplication to avoid false positives
        # from circular rotations that dereplication already resolved.
        _warn_naming_level_redundancy(contigs, active_warnings)
        progress.advance(task)

        # ── Step 4: Co-bin LQ drafts by taxon ─────────────────────────────────
        progress.update(task, description="[4/6] Co-binning draft contigs by taxonomy")
        contigs = _cobin_drafts(contigs, cfg.checkv.min_bin_rescue_bp)
        progress.advance(task)

        # ── Step 5: Write FASTAs + rename_map ─────────────────────────────────
        progress.update(task, description="[5/6] Writing candidate FASTAs + rename_map")
        stats = _write_outputs(
            contigs, seqs, ann_phages, ann_prov, drafts_dir,
            rpt_dir, sample_id,
        )
        progress.advance(task)

        # ── Step 6: Read recruitment + coverage validation ────────────────────
        progress.update(task, description="[6/6] Read recruitment — coverage validation")
        coverage = _read_recruitment_coverage(
            list(ann_phages.glob("*.fasta")),
            sample_id, cfg, rpt_dir, log_f, active_warnings,
            metagenomic=_is_metagenomic(cfg, sample_id),
        )
        # Annotate rename_map with coverage metrics if available
        if coverage:
            _annotate_rename_map_coverage(rpt_dir / "rename_map.tsv", coverage)
        progress.advance(task)

    _save_tsv({**stats, "sample": sample_id}, rpt_dir / "quality_summary.tsv")
    _print_completion_panel(
        sample_id, ann_phages, drafts_dir, rpt_dir, stats, active_warnings,
    )
    return ann_phages, drafts_dir

# ── CheckV ────────────────────────────────────────────────────────────────────

def _run_checkv(
    virus_fna: Path, checkv_dir: Path, db: Path,
    threads: int, log_f: Path, force: bool,
) -> None:
    """Run CheckV end_to_end.

    CheckV estimates genome completeness via:
    1. AAI alignment against a curated viral genome database
    2. HMM-based gene content (lower bound for novel viruses)
    Nayfach et al. 2021, Nat Biotechnol 39:578.
    """
    summary = checkv_dir / "quality_summary.tsv"
    if summary.exists() and not force:
        log_info("  [CheckV] output already exists — skipping")
        return
    run_silent(
        [
            "checkv", "end_to_end",
            str(virus_fna),
            str(checkv_dir),
            "-d", str(db),
            "-t", str(threads),
            "--remove_tmp",
        ],
        log_file=log_f,
    )
    log_ok("  [CheckV] quality assessment complete")

def _load_checkv_results(checkv_dir: Path) -> list[dict]:
    """Load CheckV quality_summary.tsv."""
    summary = checkv_dir / "quality_summary.tsv"
    if not summary.exists():
        raise FileNotFoundError(
            f"CheckV quality_summary.tsv not found in {checkv_dir}."
        )
    rows = []
    with open(summary, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            rows.append(dict(row))
    return rows

def _load_metadata(path: Path) -> dict:
    """Load viral_id metadata TSV as {seq_name: {topology, genetic_code, ...}}."""
    meta = {}
    if not path or not Path(path).exists():
        return meta
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            meta[row["seq_name"]] = dict(row)
    return meta

def _load_fasta(path: Path) -> dict[str, str]:
    """Load FASTA into {seq_id: sequence} dict."""
    seqs: dict[str, str] = {}
    current_id = ""
    parts: list[str] = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if current_id:
                    seqs[current_id] = "".join(parts)
                current_id = line[1:].split()[0].strip()
                parts = []
            else:
                parts.append(line.rstrip())
        if current_id:
            seqs[current_id] = "".join(parts)
    return seqs

# ── Tier assignment ───────────────────────────────────────────────────────────

def _assign_tiers(
    checkv_rows: list[dict],
    metadata:    dict,
    cfg:         Config,
) -> dict:
    """Assign quality tier to each contig.

    Returns {seq_name: info_dict} with tier, topology, genetic_code, etc.
    """
    result: dict = {}

    for row in checkv_rows:
        seq_name = row.get("contig_id", "").strip()
        if not seq_name:
            continue

        # Numeric fields with safe defaults
        def _int(key, default=0):
            v = row.get(key, "") or ""
            try: return int(float(v))
            except (ValueError, TypeError): return default

        def _float(key, default=0.0):
            v = row.get(key, "") or ""
            try: return float(v)
            except (ValueError, TypeError): return default

        length           = _int("contig_length")
        viral_genes      = _int("viral_genes")
        host_genes       = _int("host_genes")
        completeness     = _float("completeness")
        kmer_freq        = _float("kmer_freq")
        genome_copies    = _float("genome_copies")
        checkv_quality   = (row.get("checkv_quality") or "").strip()
        termini_type     = (row.get("termini_type")   or "").strip()
        comp_method      = (row.get("completeness_method") or "").strip()
        warnings_str     = (row.get("warnings")       or "").strip()

        # Topology: CheckV (confirmed in sequence) > geNomad (predicted)
        meta = metadata.get(seq_name, {})
        if termini_type == "DTR":
            topology = "DTR"
        elif termini_type == "ITR":
            topology = "ITR"
        else:
            # geNomad topology as fallback context
            genomad_topo = meta.get("topology", "") or ""
            topology = genomad_topo if genomad_topo else "No terminal repeats"

        genetic_code = int(meta.get("genetic_code", 11) or 11)
        naming_level = (meta.get("naming_level") or "Phage").strip() or "Phage"
        virus_score  = _float_safe(meta.get("virus_score", "0"))

        # ── Tier assignment (priority order) ──────────────────────────────────
        if checkv_quality == _CKV_COMPLETE:
            tier = _TIER_COMPLETE
        elif checkv_quality == _CKV_HQ or completeness >= 90.0:
            tier = _TIER_HQ
        elif checkv_quality == _CKV_MQ or (
            completeness >= cfg.checkv.min_completeness and completeness > 0
        ):
            tier = _TIER_MQ
        elif (
            checkv_quality in (_CKV_ND, _CKV_LQ, "")
            and length >= cfg.checkv.large_nd_rescue_bp
            and viral_genes >= 1
        ):
            # Large ND rescue: captures jumbo phages without CheckV references
            tier = _TIER_LARGE_ND
        elif (
            length >= cfg.checkv.min_contig_bp
            and length >= cfg.checkv.length_rescue
            and viral_genes >= cfg.checkv.min_viral_genes
        ):
            tier = _TIER_LQ_DRAFT
        else:
            tier = _TIER_DISCARD

        result[seq_name] = {
            "tier":               tier,
            "topology":           topology,
            "genetic_code":       genetic_code,
            "naming_level":       naming_level,
            "genomad_family":     (meta.get("family") or "Unknown").strip() or "Unknown",
            "virus_score":        virus_score,
            "checkv_quality":     checkv_quality,
            "completeness":       completeness,
            "completeness_method": comp_method,
            "contig_length":      length,
            "viral_genes":        viral_genes,
            "host_genes":         host_genes,
            "kmer_freq":          kmer_freq,
            "genome_copies":      genome_copies,
            "termini_type":       termini_type,
            "checkv_warnings":    warnings_str,
            # candidate_id assigned later
            "candidate_id":       "",
        }

    return result

def _float_safe(val) -> float:
    try: return float(val)
    except (ValueError, TypeError): return 0.0

# ── Special case warnings ─────────────────────────────────────────────────────

def _warn_special_cases(
    contigs: dict, active_warnings: list[str], cfg: Config,
) -> None:
    """WARN on concatemers and host gene contamination. Never discard."""
    n_concat = 0
    n_host   = 0
    for seq, info in contigs.items():
        if info["tier"] == _TIER_DISCARD:
            continue
        kmer_freq     = info["kmer_freq"]
        genome_copies = info["genome_copies"]
        host_genes    = info["host_genes"]
        if (kmer_freq > cfg.checkv.max_kmer_freq or
                genome_copies > cfg.checkv.max_genome_copies):
            n_concat += 1
        if host_genes > 0:
            n_host += 1

    if n_concat:
        msg = (
            f"{n_concat} contig(s) have kmer_freq>{cfg.checkv.max_kmer_freq} "
            f"or genome_copies>{cfg.checkv.max_genome_copies} — probable "
            "concatemer(s). Sequence is valid; contig may represent multiple "
            "linked genome copies. NOT discarded."
        )
        log_warn(f"  {msg}")
        active_warnings.append(msg)
    if n_host:
        msg = (
            f"{n_host} contig(s) have host_genes > 0 — possible residual "
            "host contamination. Inspect contamination.tsv. NOT discarded."
        )
        log_warn(f"  {msg}")
        active_warnings.append(msg)

# ── Dereplication ─────────────────────────────────────────────────────────────

def _dereplicate(
    contigs: dict,
    seqs:    dict[str, str],
    threads: int,
    active_warnings: list[str],
) -> dict:
    """Dereplicate annotation_ready single-contig candidates into vOTUs.

    Operates on single-contig annotation_ready contigs only.
    Multi-contig bins and drafts are not dereplicated.

    Preferred method: skani ANI + aligned fraction (via Pyskani), clustering at
    the MIUViG species-level vOTU thresholds (95% ANI over 85% aligned
    fraction). skani is alignment-based and whole-genome, so it is invariant to
    a circular genome assembled at a different start position or strand — the
    redundancy a linear-containment check (mash/cd-hit) misses. Fallback when
    Pyskani is absent: minimap2 (small) / blastn (large), both summing coverage
    across alignment blocks so circular rotations are still caught. The cluster
    representative is the most complete (then longest) candidate.

    Roux et al. 2019, Nat Biotechnol 37:29 (MIUViG); Nayfach et al. 2021, Nat
    Biotechnol 39:578 (CheckV aniclust, 95%/85%); Olm et al. 2017, ISME J
    11:2864 (dRep representative selection); Shaw & Yu 2023, Nat Methods 20:1661
    (skani); Turner et al. 2021, Arch Virol 166:2633 (95% ANI = ICTV species).
    """
    singles = [
        seq for seq, info in contigs.items()
        if info["tier"] in _ANNOTATION_TIERS
    ]
    if len(singles) < 2:
        return contigs   # nothing to dereplicate

    # Safety guard: dereplication is designed for a handful of HQ candidates
    # from a purified prep, not for hundreds of short assembly fragments.
    # If there are many candidates, likely a fragmented assembly — skip
    # dereplication to avoid O(N²) mash cost and confusing results.
    # The assembly/host-removal step should be revisited in this case.
    if len(singles) > 200:
        msg = (
            f"{len(singles)} annotation_ready candidates — too many for "
            "pairwise dereplication (expected <20 for purified phage prep). "
            "Likely a fragmented assembly. Dereplication skipped; "
            "review host-removal mode and assembly quality."
        )
        log_warn(f"  [derep] {msg}")
        active_warnings.append(msg)
        return contigs

    # Preferred: alignment-based ANI dereplication with skani (via Pyskani),
    # invariant to circular rotation / strand (so it collapses SPAdes-vs-MEGAHIT
    # reconstructions of one genome). Returns None when Pyskani is absent or
    # reports no aligned fraction → fall back to the size-split aligners below.
    clusters = _cluster_skani(singles, seqs)

    if clusters is not None:
        log_info(
            "  [derep] ANI dereplication via skani/Pyskani "
            f"(MIUViG: ANI≥{_ANI_DEREP_THRESH:.0f}%, AF≥{_AF_DEREP_THRESH:.0f}%)"
        )
        # skani under-samples markers on very short genomes, so an identical
        # small-genome pair (e.g. a ~6.5 kb Inovirus reconstructed by both
        # assemblers) can be left split by the skani pass. Reinforce with a
        # minimap2 alignment pass over the small-genome subset and merge the two
        # clusterings. The merge is monotonic — it can only join clusters, never
        # split them — so it never regresses skani's large-genome result.
        small = [s for s in singles
                 if contigs[s]["contig_length"] < _SMALL_GENOME_THRESH]
        if len(small) >= 2 and shutil.which("minimap2"):
            log_info(
                f"  [derep] + small-genome minimap2 pass ({len(small)} genome(s) "
                f"<{_SMALL_GENOME_THRESH // 1000} kb; skani under-samples markers "
                "at this size)"
            )
            clusters = _merge_clusterings(
                singles, clusters, _cluster_minimap2(small, seqs, threads))
    else:
        # Fallback: split by genome size. mash is unreliable on small genomes
        # (<20 kb) because the k-mer sketch undersamples; minimap2/blastn align
        # directly. Both paths sum coverage across alignment blocks, so a
        # circular genome assembled at a different start is still recognised.
        large = [s for s in singles if contigs[s]["contig_length"] >= _SMALL_GENOME_THRESH]
        small = [s for s in singles if contigs[s]["contig_length"] <  _SMALL_GENOME_THRESH]

        clusters = []
        has_mash    = bool(shutil.which("mash"))
        has_minimap = bool(shutil.which("minimap2"))

        if len(large) >= 2:
            has_blast = bool(shutil.which("blastn") and shutil.which("makeblastdb"))
            if has_blast:
                # First pass: standard single-hit coverage threshold
                clusters_std = _cluster_blastn(large, seqs, threads)
                # Second pass: circular rotation detection (multi-hit combined coverage)
                # Catches DTR genomes assembled with different start positions
                remaining = [
                    s for s in large
                    if not any(s in c and len(c) > 1 for c in clusters_std)
                ]
                clusters_circ = _cluster_blastn_circular(remaining, seqs, threads) if len(remaining) >= 2 else []
                clusters += clusters_std + [c for c in clusters_circ if len(c) > 1]
            elif has_mash:
                log_warn("  [derep] blastn not found — falling back to mash for large genomes.")
                active_warnings.append("blastn not found; used mash for large-genome dereplication (less sensitive)")
                clusters += _cluster_mash(large, seqs, threads)
            else:
                log_warn("  [derep] blastn/mash not found — using cd-hit-est for large genomes.")
                active_warnings.append("blastn/mash not found; used cd-hit-est for large-genome dereplication")
                clusters += _cluster_cdhit(large, seqs, threads)

        if len(small) >= 2:
            if has_minimap:
                log_info(
                    f"  [derep] {len(small)} small genome(s) (<{_SMALL_GENOME_THRESH//1000} kb) "
                    "— using minimap2 asm5 (mash unreliable at this size)"
                )
                clusters += _cluster_minimap2(small, seqs, threads)
            else:
                log_warn("  [derep] minimap2 not found — using cd-hit-est for small genomes.")
                active_warnings.append("minimap2 not found; used cd-hit-est for small-genome dereplication")
                clusters += _cluster_cdhit(small, seqs, threads)

    # Collapse each cluster to its representative: most complete, then longest
    # (dRep-style best-genome selection; Olm et al. 2017, ISME J 11:2864).
    n_before = len(singles)
    n_removed = 0
    for cluster in clusters:
        if len(cluster) < 2:
            continue
        keep = max(cluster, key=lambda s: (contigs[s].get("completeness", 0.0),
                                           contigs[s]["contig_length"]))
        for seq in cluster:
            if seq != keep:
                contigs[seq]["tier"] = _TIER_DEREP
                n_removed += 1

    if n_removed:
        log_info(
            f"  [derep] {n_before} → {n_before - n_removed} candidate(s) "
            f"({n_removed} redundant collapsed to representative)"
        )
    return contigs


def _ani_af_clusters(
    ids: list,
    scored: dict,
    ani_thresh: float = _ANI_DEREP_THRESH,
    af_thresh: float = _AF_DEREP_THRESH,
) -> list[list]:
    """Single-linkage clustering from pairwise (ANI%, AF%) scores.

    ``scored`` maps ``frozenset({A, B})`` → ``(ani_percent, af_percent)``. Two
    candidates join when ANI ≥ ``ani_thresh`` and AF ≥ ``af_thresh`` (MIUViG
    vOTU thresholds). Pure function — no I/O — so the clustering decision is
    testable without any aligner.
    """
    uf = _UnionFind(ids)
    idset = set(ids)
    for pair, val in scored.items():
        try:
            a, b = tuple(pair)
            ani, af = val
        except (ValueError, TypeError):
            continue
        if a in idset and b in idset and ani >= ani_thresh and af >= af_thresh:
            uf.union(a, b)
    return uf.groups()


def _cluster_skani(singles: list, seqs: dict) -> Optional[list[list]]:
    """Cluster candidates by skani ANI + aligned fraction (via Pyskani).

    Returns clusters at the MIUViG vOTU thresholds, or ``None`` when Pyskani is
    unavailable or cannot report an aligned fraction — signalling the caller to
    fall back to an alignment method rather than under-dereplicate.
    """
    if len(singles) < 2 or not pyskani_available():
        return None
    scored = compute_ani_af({s: seqs[s] for s in singles if s in seqs})
    if not scored:
        return None
    return _ani_af_clusters(singles, scored)

class _UnionFind:
    def __init__(self, ids):
        self.parent = {i: i for i in ids}

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, x, y):
        px, py = self.find(x), self.find(y)
        if px != py:
            self.parent[px] = py

    def groups(self) -> list[list]:
        g: dict[str, list] = defaultdict(list)
        for x in self.parent:
            g[self.find(x)].append(x)
        return list(g.values())

def _merge_clusterings(ids: list, *clusterings: list[list]) -> list[list]:
    """Union several clusterings of the same ids into one (single-linkage).

    Each clustering is a list of clusters (lists of ids). Two ids land in the
    same merged cluster when any input clustering grouped them. Pure function and
    monotonic: the merge only ever joins clusters, so combining skani's result
    with a small-genome minimap2 pass can collapse more redundancy but never
    less. Ids absent from ``ids`` are ignored.
    """
    uf = _UnionFind(ids)
    idset = set(ids)
    for clusters in clusterings:
        for cluster in clusters:
            members = [m for m in cluster if m in idset]
            for m in members[1:]:
                uf.union(members[0], m)
    return uf.groups()

def _cluster_mash(singles: list, seqs: dict, threads: int) -> list[list]:
    """Cluster sequences using mash at MASH_DIST_THRESH."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        # Write individual FASTAs for mash -i (per-sequence sketch)
        fasta_combined = tmp / "candidates.fasta"
        with open(fasta_combined, "w") as f:
            for seq in singles:
                if seq in seqs:
                    f.write(f">{seq}\n{seqs[seq]}\n")

        # mash sketch -o PREFIX always appends .msh → final file = PREFIX.msh
        # Pass prefix WITHOUT .msh so the output lands at sketch.msh, not sketch.msh.msh
        sketch_prefix = tmp / "sketch"
        sketch_file   = tmp / "sketch.msh"
        subprocess.run(
            ["mash", "sketch", "-s", "10000", "-i",
             "-o", str(sketch_prefix), str(fasta_combined)],
            capture_output=True, check=True, timeout=120,
        )
        if not sketch_file.exists():
            raise FileNotFoundError(
                f"mash sketch did not produce {sketch_file}. "
                "Check that mash is installed and the input FASTA is valid."
            )
        dist_out = tmp / "distances.tsv"
        with open(dist_out, "w") as dist_fh:
            subprocess.run(
                ["mash", "dist", "-p", str(min(threads, 8)),
                 str(sketch_file), str(sketch_file)],
                stdout=dist_fh, capture_output=False,
                check=True, timeout=300,
            )

        uf = _UnionFind(singles)
        with open(dist_out) as f:
            for line in f:
                parts = line.strip().split("\t")
                if len(parts) < 3:
                    continue
                ref, qry = parts[0], parts[1]
                try:
                    dist = float(parts[2])
                except ValueError:
                    continue
                # Extract seq ID from mash output (may include path)
                ref_id = Path(ref).stem
                qry_id = Path(qry).stem
                if ref_id in singles and qry_id in singles and dist < _MASH_DIST_THRESH:
                    uf.union(ref_id, qry_id)

    return uf.groups()

def _cluster_blastn(singles: list, seqs: dict, threads: int) -> list[list]:
    """Cluster sequences using blastn all-vs-all alignment.

    More sensitive than mash for detecting near-identical sequences,
    including non-overlapping fragments of the same genome whose k-mer
    content is disjoint (mash would report high distance for these).

    Two genomes are considered the same strain if:
      identity (pident) >= 95%  AND  coverage >= 80% of shorter sequence

    The coverage criterion handles assembly artifacts at termini where
    one contig is slightly longer than another but represents the same genome.

    Turner et al. 2021, Arch Virol 166:2633 — 95% ANI = ICTV species boundary.
    """
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        fasta = tmp / "candidates.fasta"
        with open(fasta, "w") as f:
            for seq in singles:
                if seq in seqs:
                    f.write(f">{seq}\n{seqs[seq]}\n")

        db = tmp / "blastdb"
        try:
            subprocess.run(
                ["makeblastdb", "-in", str(fasta), "-dbtype", "nucl",
                 "-out", str(db), "-parse_seqids"],
                capture_output=True, check=True, timeout=60,
            )
        except Exception:
            log_warn("  [derep] makeblastdb failed — falling back to cd-hit-est")
            return _cluster_cdhit(singles, seqs, threads)

        blast_out = tmp / "blast.tsv"
        try:
            subprocess.run(
                ["blastn", "-query", str(fasta), "-db", str(db),
                 "-outfmt", "6 qseqid sseqid pident length qlen slen evalue bitscore",
                 "-evalue", "1e-10",
                 "-num_threads", str(min(threads, 8)),
                 "-out", str(blast_out)],
                capture_output=True, check=True, timeout=600,
            )
        except Exception:
            log_warn("  [derep] blastn failed — falling back to cd-hit-est")
            return _cluster_cdhit(singles, seqs, threads)

        uf = _UnionFind(singles)
        if blast_out.exists():
            with open(blast_out) as f:
                for line in f:
                    parts = line.strip().split("\t")
                    if len(parts) < 6:
                        continue
                    try:
                        qseqid = parts[0]
                        sseqid = parts[1]
                        pident = float(parts[2])
                        aln_len = int(parts[3])
                        qlen   = int(parts[4])
                        slen   = int(parts[5])
                    except (ValueError, IndexError):
                        continue

                    if qseqid == sseqid:
                        continue
                    if qseqid not in singles or sseqid not in singles:
                        continue

                    min_len  = min(qlen, slen)
                    coverage = aln_len / min_len if min_len > 0 else 0.0

                    if pident >= _BLAST_ANI_THRESH and coverage >= _BLAST_COV_THRESH:
                        uf.union(qseqid, sseqid)

        return uf.groups()


def _cluster_blastn_circular(singles: list, seqs: dict, threads: int) -> list[list]:
    """Detect circular genome rotations missed by single-hit coverage threshold.

    Circular genomes assembled with different start positions produce two
    BLAST hits that together cover the full sequence, but neither hit alone
    meets the 80% coverage threshold. Example:

      genome A (rotated): |---X---|---Y---|   157 kb
      genome B (rotated): |---Y---|---X---|   157 kb

      Hit 1: Y vs Y → 100% identity, 65% of A coverage
      Hit 2: X vs X → 100% identity, 35% of A coverage
      Combined      → 100% coverage → same genome, different rotation

    Detection criterion:
      sum of all aligned bases between pair / min(len_A, len_B) >= 0.90
      AND max single-hit pident >= 95%

    This is applied AFTER _cluster_blastn to catch cases it misses.
    Only applies to Complete/DTR candidates (circular topology): a circular
    genome has no canonical start, so independent assemblies rotate it freely.
    """
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        fasta = tmp / "candidates.fasta"
        with open(fasta, "w") as f:
            for seq in singles:
                if seq in seqs:
                    f.write(f">{seq}\n{seqs[seq]}\n")

        db = tmp / "blastdb"
        try:
            subprocess.run(
                ["makeblastdb", "-in", str(fasta), "-dbtype", "nucl",
                 "-out", str(db), "-parse_seqids"],
                capture_output=True, check=True, timeout=60,
            )
        except Exception:
            return [[s] for s in singles]

        blast_out = tmp / "blast.tsv"
        try:
            subprocess.run(
                ["blastn", "-query", str(fasta), "-db", str(db),
                 "-outfmt", "6 qseqid sseqid pident length qlen slen qstart qend",
                 "-evalue", "1e-10",
                 "-num_threads", str(min(threads, 8)),
                 "-out", str(blast_out)],
                capture_output=True, check=True, timeout=600,
            )
        except Exception:
            return [[s] for s in singles]

        # Accumulate total aligned bases per pair
        from collections import defaultdict
        pair_hits: dict[tuple, dict] = defaultdict(lambda: {
            "total_aligned": 0, "max_pident": 0.0, "qlen": 0, "slen": 0
        })

        if blast_out.exists():
            with open(blast_out) as f:
                for line in f:
                    parts = line.strip().split("\t")
                    if len(parts) < 8:
                        continue
                    try:
                        qseqid = parts[0]; sseqid = parts[1]
                        pident = float(parts[2]); aln_len = int(parts[3])
                        qlen = int(parts[4]); slen = int(parts[5])
                    except (ValueError, IndexError):
                        continue
                    if qseqid == sseqid:
                        continue
                    if qseqid not in singles or sseqid not in singles:
                        continue
                    # Canonical pair key (sorted to merge A→B and B→A)
                    pair = tuple(sorted([qseqid, sseqid]))
                    pair_hits[pair]["total_aligned"] += aln_len
                    pair_hits[pair]["max_pident"] = max(
                        pair_hits[pair]["max_pident"], pident
                    )
                    pair_hits[pair]["qlen"] = qlen
                    pair_hits[pair]["slen"] = slen

        uf = _UnionFind(singles)
        for (seq_a, seq_b), hits in pair_hits.items():
            min_len = min(hits["qlen"], hits["slen"])
            if min_len == 0:
                continue
            combined_cov = hits["total_aligned"] / min_len
            if hits["max_pident"] >= 95.0 and combined_cov >= 0.90:
                log_info(
                    f"  [derep-circular] {seq_a} ↔ {seq_b}: "
                    f"combined coverage={combined_cov*100:.1f}% "
                    f"pident={hits['max_pident']:.1f}% — circular rotation detected"
                )
                uf.union(seq_a, seq_b)

        return uf.groups()


def _cluster_minimap2(singles: list, seqs: dict, threads: int) -> list[list]:
    """Dereplicate small genomes (<20 kb) using minimap2 all-vs-all alignment.

    mash is unreliable for genomes below ~15–20 kb because the 10,000-hash
    sketch over-samples the entire k-mer space, producing inaccurate distance
    estimates. minimap2 asm5 performs actual sequence alignment and is accurate
    at any genome size, including circular ssDNA phages (Inoviridae, Microviridae)
    and small tailed phages.

    Two genomes are considered the same if, **summing over all alignment
    blocks** of the pair: identity ≥ 95% AND max(coverage_query,
    coverage_target) ≥ 80%. Summing across blocks (rather than requiring one
    block to clear the cutoff) is what lets this catch a circular genome
    assembled at a different start/strand, which minimap2 splits into two or
    more blocks that are each individually below 80% coverage.
    """
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        fasta = tmp / "small.fasta"
        with open(fasta, "w") as f:
            for seq in singles:
                if seq in seqs:
                    f.write(f">{seq}\n{seqs[seq]}\n")

        paf = tmp / "alignments.paf"
        # asm5: accurate alignment for assemblies with <5% divergence.
        # -c: output CIGAR string (needed for accurate match count).
        with open(paf, "w") as paf_fh:
            result = subprocess.run(
                ["minimap2", "-c", "-x", "asm5",
                 "-t", str(min(threads, 8)),
                 str(fasta), str(fasta)],
                stdout=paf_fh,
                stderr=subprocess.DEVNULL,
                timeout=180,
            )
        if result.returncode != 0 or not paf.exists():
            log_warn("  [derep] minimap2 failed — falling back to cd-hit-est for small genomes")
            return _cluster_cdhit(singles, seqs, threads)

        rows = []
        with open(paf) as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 11:
                    continue
                try:
                    rows.append((
                        parts[0], int(parts[1]), int(parts[2]), int(parts[3]),
                        parts[5], int(parts[6]), int(parts[7]), int(parts[8]),
                        int(parts[9]), int(parts[10]),
                    ))
                except (ValueError, IndexError):
                    continue
        return _cluster_paf_rows(singles, rows)


def _cluster_paf_rows(
    singles: list,
    rows,
    ident_thresh: float = 0.95,
    cov_thresh: float = 0.80,
) -> list[list]:
    """Cluster small genomes from parsed minimap2 PAF rows.

    ``rows`` are tuples ``(qname, qlen, qstart, qend, tname, tlen, tstart, tend,
    matches, block_len)``. Matches and aligned spans are **summed across all
    alignment blocks** of a pair before thresholding, so a circular genome that
    minimap2 splits into two or more blocks — each individually below the
    coverage cutoff — is still recognised as a single genome. Pure function (no
    I/O), so the clustering decision is testable without minimap2. Same genome
    iff combined identity ≥ ``ident_thresh`` and the larger combined coverage
    (capped at 1.0) ≥ ``cov_thresh``.
    """
    idset = set(singles)
    agg: dict[tuple, dict] = {}
    for row in rows:
        try:
            qn, ql, qs, qe, tn, tl, ts, te, matches, block_len = row
        except (ValueError, TypeError):
            continue
        if qn == tn or block_len <= 0 or qn not in idset or tn not in idset:
            continue
        key = tuple(sorted((qn, tn)))
        d = agg.setdefault(
            key, {"matches": 0, "block": 0, "aln": defaultdict(int), "len": {}}
        )
        d["matches"] += matches
        d["block"]   += block_len
        d["aln"][qn] += max(0, qe - qs)
        d["aln"][tn] += max(0, te - ts)
        d["len"][qn]  = ql
        d["len"][tn]  = tl

    uf = _UnionFind(singles)
    for (a, b), d in agg.items():
        if d["block"] <= 0:
            continue
        identity = d["matches"] / d["block"]
        cov_a = min(1.0, d["aln"][a] / d["len"][a]) if d["len"].get(a) else 0.0
        cov_b = min(1.0, d["aln"][b] / d["len"][b]) if d["len"].get(b) else 0.0
        if identity >= ident_thresh and max(cov_a, cov_b) >= cov_thresh:
            uf.union(a, b)
    return uf.groups()

def _cluster_cdhit(singles: list, seqs: dict, threads: int) -> list[list]:
    """Fallback: cd-hit-est at 98% for dereplication."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        inp = tmp / "input.fasta"
        out = tmp / "nr"
        with open(inp, "w") as f:
            for seq in singles:
                if seq in seqs:
                    f.write(f">{seq}\n{seqs[seq]}\n")
        subprocess.run(
            ["cd-hit-est", "-i", str(inp), "-o", str(out),
             "-c", "0.98", "-aS", "0.85", "-n", "8",
             "-T", str(threads), "-M", "0", "-d", "0"],
            capture_output=True, check=False, timeout=300,
        )
        clstr = Path(str(out) + ".clstr")
        if not clstr.exists():
            return [[s] for s in singles]

        clusters: list[list] = []
        current: list[str] = []
        with open(clstr) as f:
            for line in f:
                if line.startswith(">Cluster"):
                    if current:
                        clusters.append(current)
                    current = []
                else:
                    # Extract seq ID: ">seq_id..."
                    parts = line.strip().split(">")
                    if len(parts) > 1:
                        seq_id = parts[1].split("...")[0].strip()
                        if seq_id in singles:
                            current.append(seq_id)
        if current:
            clusters.append(current)
        return clusters or [[s] for s in singles]

# ── Co-binning ────────────────────────────────────────────────────────────────

def _cobin_drafts(contigs: dict, min_bin_bp: int) -> dict:
    """Co-bin LQ draft contigs of the same naming_level.

    Groups lq-draft contigs by naming_level. If combined length ≥ min_bin_bp,
    upgrades all contigs in the group to bin-rescue (annotation_ready).
    Otherwise they remain as lq-draft (→ drafts/).

    Contigs with naming_level = 'Phage' (unclassified) are co-binned together
    only if all drafts are unclassified; this prevents merging genuinely
    distinct phages that share the 'Phage' label due to absent taxonomy.
    """
    drafts = {
        seq: info for seq, info in contigs.items()
        if info["tier"] == _TIER_LQ_DRAFT
    }
    if not drafts:
        return contigs

    # Naming levels that already have annotation_ready singles.
    # Bin-rescue is suppressed for these: the LQ drafts are redundant
    # fragments of the same genome, not a distinct new candidate.
    already_annotated = {
        info["naming_level"]
        for info in contigs.values()
        if info["tier"] in _ANNOTATION_TIERS
    }

    # Group by naming_level
    groups: dict[str, list[str]] = defaultdict(list)
    for seq, info in drafts.items():
        groups[info["naming_level"]].append(seq)

    for naming_level, members in groups.items():
        if naming_level in already_annotated:
            log_info(
                f"  [co-bin] {naming_level}: annotation_ready single(s) exist "
                f"— {len(members)} LQ draft(s) kept as drafts (likely redundant fragments)"
            )
            continue
        combined_len = sum(contigs[m]["contig_length"] for m in members)
        if combined_len >= min_bin_bp:
            for m in members:
                contigs[m]["tier"] = _TIER_BIN
            log_info(
                f"  [co-bin] {naming_level}: {len(members)} contig(s) "
                f"→ bin-rescue ({combined_len:,} bp combined)"
            )

    return contigs

# ── Write outputs ─────────────────────────────────────────────────────────────

def _write_outputs(
    contigs:    dict,
    seqs:       dict[str, str],
    ann_phages: Path,
    ann_prov:   Path,
    drafts_dir: Path,
    rpt_dir:    Path,
    sample_id:  str,
) -> dict:
    """Assign candidate IDs, write FASTAs, write rename_map.tsv."""

    counters: dict[str, int] = defaultdict(int)

    def _next_id(suffix: str) -> str:
        """Stable, taxonomy-free candidate key.

        Candidates get the short ``{sample}_{NNN}`` (e.g. ``uce01_001``); drafts
        keep a ``{sample}_draft_{NNN}`` tag to stay distinguishable. The ID is
        deliberately decoupled from the (provisional) geNomad family so it never
        becomes misleading if the classification is revised, and stays constant
        across ``--from-module`` resumes. The geNomad family and the
        authoritative taxmyPHAGE genus/species are carried as metadata
        (rename_map.tsv → candidates_manifest.tsv) instead of baked into paths.
        Use ``run --sample-id`` to set a short, meaningful sample prefix.
        """
        counters[suffix] += 1
        n = counters[suffix]
        if suffix == "candidate":
            return f"{sample_id}_{n:03d}"
        return f"{sample_id}_{suffix}_{n:03d}"

    # ── Assign candidate IDs ──────────────────────────────────────────────────

    # Annotation-ready singles (complete, HQ, MQ, large-ND)
    # Sorted: complete first, then by completeness desc, then by length desc
    def _sort_key(item):
        tier_order = {
            _TIER_COMPLETE: 0, _TIER_HQ: 1, _TIER_MQ: 2, _TIER_LARGE_ND: 3,
        }
        return (tier_order.get(item[1]["tier"], 99),
                -item[1]["completeness"], -item[1]["contig_length"])

    for seq, info in sorted(contigs.items(), key=_sort_key):
        if info["tier"] in _ANNOTATION_TIERS:
            info["candidate_id"] = _next_id("candidate")

    # Bin-rescue (multi-contig): one candidate_id per naming_level group.
    # naming_level still drives the *biological* co-binning, it just no longer
    # appears in the emitted candidate_id.
    bin_groups: dict[str, list[str]] = defaultdict(list)
    for seq, info in contigs.items():
        if info["tier"] == _TIER_BIN:
            bin_groups[info["naming_level"]].append(seq)

    for naming_level, members in bin_groups.items():
        cand_id = _next_id("candidate")
        for m in members:
            contigs[m]["candidate_id"] = cand_id

    # Drafts
    for seq, info in contigs.items():
        if info["tier"] == _TIER_LQ_DRAFT:
            info["candidate_id"] = _next_id("draft")

    # ── Write FASTAs ──────────────────────────────────────────────────────────

    # Single-contig annotation_ready
    for seq, info in contigs.items():
        if info["tier"] not in _ANNOTATION_TIERS:
            continue
        cand_id = info["candidate_id"]
        fasta   = ann_phages / f"{cand_id}.fasta"
        seq_str = seqs.get(seq, "")
        if not seq_str:
            continue
        with open(fasta, "w") as f:
            # Rename header to candidate_id for clean downstream tools
            f.write(
                f">{cand_id}  "
                f"[original={seq}]  "
                f"[genetic_code={info['genetic_code']}]  "
                f"[length={info['contig_length']}]  "
                f"[completeness={info['completeness']:.1f}%]  "
                f"[topology={info['topology']}]  "
                f"[checkv={info['checkv_quality']}]\n"
            )
            # 60-char line wrap
            for i in range(0, len(seq_str), 60):
                f.write(seq_str[i:i+60] + "\n")

    # Bin-rescue (multi-contig): all members in one FASTA, original headers
    written_bins: set[str] = set()
    for naming_level, members in bin_groups.items():
        cand_id = contigs[members[0]]["candidate_id"]
        if cand_id in written_bins:
            continue
        written_bins.add(cand_id)
        fasta = ann_phages / f"{cand_id}.fasta"
        with open(fasta, "w") as f:
            for m in members:
                seq_str = seqs.get(m, "")
                if seq_str:
                    f.write(
                        f">{m}  [candidate={cand_id}]  "
                        f"[genetic_code={contigs[m]['genetic_code']}]\n"
                    )
                    for i in range(0, len(seq_str), 60):
                        f.write(seq_str[i:i+60] + "\n")

    # Drafts (single-contig per draft)
    for seq, info in contigs.items():
        if info["tier"] != _TIER_LQ_DRAFT:
            continue
        cand_id = info["candidate_id"]
        fasta   = drafts_dir / f"{cand_id}.fasta"
        seq_str = seqs.get(seq, "")
        if not seq_str:
            continue
        with open(fasta, "w") as f:
            f.write(f">{cand_id}  [original={seq}]  [length={info['contig_length']}]\n")
            for i in range(0, len(seq_str), 60):
                f.write(seq_str[i:i+60] + "\n")

    # ── Write rename_map.tsv ──────────────────────────────────────────────────
    _write_rename_map(contigs, rpt_dir / "rename_map.tsv")

    # ── Compute stats ─────────────────────────────────────────────────────────
    tier_counts = Counter(info["tier"] for info in contigs.values())
    n_bin  = len(written_bins)
    n_draft = tier_counts.get(_TIER_LQ_DRAFT, 0)
    n_derep = tier_counts.get(_TIER_DEREP, 0)
    n_disc  = tier_counts.get(_TIER_DISCARD, 0)
    n_candidates = len(list(ann_phages.glob("*.fasta")))

    log_ok(
        f"  [quality] {n_candidates} candidate(s) → annotation_ready  "
        f"[complete={tier_counts.get(_TIER_COMPLETE,0)}  "
        f"HQ={tier_counts.get(_TIER_HQ,0)}  "
        f"MQ={tier_counts.get(_TIER_MQ,0)}  "
        f"large-ND={tier_counts.get(_TIER_LARGE_ND,0)}  "
        f"bin={n_bin}]"
    )

    return {
        "n_input":       str(len(contigs)),
        "n_candidates":  str(n_candidates),
        "n_complete":    str(tier_counts.get(_TIER_COMPLETE,  0)),
        "n_hq":          str(tier_counts.get(_TIER_HQ,        0)),
        "n_mq":          str(tier_counts.get(_TIER_MQ,        0)),
        "n_large_nd":    str(tier_counts.get(_TIER_LARGE_ND,  0)),
        "n_bin":         str(n_bin),
        "n_draft":       str(n_draft),
        "n_dereplicated": str(n_derep),
        "n_discarded":   str(n_disc),
    }

# ── Rename map ────────────────────────────────────────────────────────────────

_RENAME_HEADERS = [
    "seq_name", "candidate_id", "tier",
    "topology", "genetic_code", "naming_level", "genomad_family",
    "virus_score",
    "checkv_quality", "completeness", "completeness_method",
    "contig_length", "viral_genes", "host_genes",
    "kmer_freq", "genome_copies", "termini_type", "checkv_warnings",
]

def read_candidate_genomad_family(cfg: Config, sample_id: str) -> dict[str, str]:
    """Map ``candidate_id`` → geNomad family (Module 05) from rename_map.tsv.

    geNomad assigns a lenient, lineage-level call that often reaches family even
    for genomes taxmyPHAGE cannot classify (ssDNA families such as Inoviridae and
    Microviridae, or genomes with no close ICTV relative). Downstream modules use
    this to recover a family-level signal:

      - Module 09 (lifestyle) flags Inoviridae as chronic (ssDNA filamentous).
      - Module 10 (taxonomy) fills the family column when taxmyPHAGE leaves it
        empty (``novel_genus``).

    The family is reported as ``""`` when geNomad did not resolve one (stored as
    "Unknown" in rename_map.tsv). A bin-rescue candidate spans several contigs
    sharing one candidate_id; the first non-empty family seen is kept.
    """
    path = cfg.reports(STEP) / sample_id / "rename_map.tsv"
    out: dict[str, str] = {}
    if not path.exists():
        return out
    try:
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cid = (r.get("candidate_id") or "").strip()
                if not cid:
                    continue
                fam = (r.get("genomad_family") or "").strip()
                if fam.lower() in ("", "unknown"):
                    fam = ""
                if cid not in out or (not out[cid] and fam):
                    out[cid] = fam
    except Exception:  # noqa: BLE001 — a malformed map is non-fatal: no family
        return out
    return out


def _write_rename_map(contigs: dict, path: Path) -> None:
    """Write rename_map.tsv — the critical metadata link to annotate.py.

    Contains all per-contig metadata needed downstream:
      topology     → annotate.py: circular/linear plot, dnaapler decision
      genetic_code → annotate.py: Pharokka --genetic_code
      naming_level → quality naming, co-binning context
      candidate_id → the output FASTA filename (without .fasta)
      tier         → which output directory the candidate went to
    """
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=_RENAME_HEADERS, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for seq, info in sorted(contigs.items()):
            writer.writerow({
                "seq_name":          seq,
                "candidate_id":      info.get("candidate_id", ""),
                "tier":              info["tier"],
                "topology":          info["topology"],
                "genetic_code":      info["genetic_code"],
                "naming_level":      info["naming_level"],
                "genomad_family":    info.get("genomad_family", ""),
                "checkv_quality":    info["checkv_quality"],
                "completeness":      f"{info['completeness']:.2f}",
                "completeness_method": info.get("completeness_method", ""),
                "contig_length":     info["contig_length"],
                "viral_genes":       info["viral_genes"],
                "host_genes":        info["host_genes"],
                "kmer_freq":         f"{info['kmer_freq']:.3f}",
                "genome_copies":     f"{info['genome_copies']:.3f}",
                "termini_type":      info["termini_type"],
                "checkv_warnings":   info.get("checkv_warnings", ""),
            })

# ── Redundancy warning ───────────────────────────────────────────────────────

def _warn_naming_level_redundancy(contigs: dict, active_warnings: list[str]) -> None:
    """Warn when multiple candidates of the same naming_level look redundant.

    If the combined length of all annotation_ready candidates in a naming_level
    exceeds 1.5× the length of the longest single candidate, the candidates
    are likely overlapping fragments of the same genome rather than distinct
    phages. This is a diagnostic warning — no candidates are discarded.

    Root cause: mash distance between non-overlapping fragments of the same
    large genome appears high (k-mer content is disjoint), so pairwise ANI
    dereplication does not cluster them. The redundancy manifests as multiple
    candidates from the same family representing the same phage genome.
    """
    groups: dict[str, list] = defaultdict(list)
    for seq, info in contigs.items():
        if info["tier"] in _ANNOTATION_TIERS or info["tier"] == _TIER_BIN:
            groups[info["naming_level"]].append(info["contig_length"])

    for naming_level, lengths in groups.items():
        if len(lengths) < 2:
            continue
        total   = sum(lengths)
        largest = max(lengths)
        if total > 1.5 * largest:
            msg = (
                f"{naming_level}: {len(lengths)} candidate(s), combined "
                f"{total:,} bp ({total / largest:.1f}× largest). "
                "Possible redundant fragments of the same genome — "
                "dereplication could not cluster non-overlapping contig pairs. "
                "Review annotation_ready candidates and select the most complete."
            )
            log_warn(f"  [redundancy] {msg}")
            active_warnings.append(msg)

# ── Completion panel ──────────────────────────────────────────────────────────

# Recovery classes in descending quality, with the human label shown in the
# completion panel. annotation_ready candidates are numbered in this same order
# (see the candidate-naming sort key), so grouping the panel by class also lists
# them best-first.
_CLASS_ORDER = [
    (_TIER_COMPLETE, "Complete"),
    (_TIER_HQ,       "High-quality"),
    (_TIER_MQ,       "Medium-quality"),
    (_TIER_LARGE_ND, "Large (no CheckV)"),
    (_TIER_BIN,      "Bin-rescue"),
]
# At most this many candidate ids are listed per class; the rest collapse to a
# "… +N more" tail so a virome's dozens of candidates do not flood the panel.
_PANEL_LIST_CAP = 6


def _read_candidate_tiers(rename_map: Path) -> dict:
    """Map ``candidate_id → tier`` from rename_map.tsv (one entry per candidate;
    a multi-contig bin-rescue candidate has several rows sharing the id/tier).
    Returns an empty map if the file is missing or unreadable."""
    out: dict = {}
    if not Path(rename_map).exists():
        return out
    try:
        with open(rename_map, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cid = (r.get("candidate_id") or "").strip()
                if cid:
                    out[cid] = (r.get("tier") or "").strip()
    except OSError:
        pass
    return out


def _cap_list(ids: list) -> str:
    """Join candidate ids, capping to ``_PANEL_LIST_CAP`` with a ``… +N more``
    tail so a large class lists a few representatives, not all of them."""
    if len(ids) <= _PANEL_LIST_CAP:
        return ", ".join(ids)
    return f"{', '.join(ids[:_PANEL_LIST_CAP])}  [dim]… +{len(ids) - _PANEL_LIST_CAP} more[/dim]"


def _format_candidate_groups(cand_ids: list, tiers: dict) -> list:
    """Render annotation-ready candidates grouped by recovery class, best class
    first, one line per non-empty class with a count and a capped id list."""
    by_tier: dict = defaultdict(list)
    for cid in cand_ids:
        by_tier[tiers.get(cid, "")].append(cid)

    out: list = []
    known = {t for t, _ in _CLASS_ORDER}
    for tier, label in _CLASS_ORDER:
        members = by_tier.get(tier)
        if members:
            out.append(f"  [green]{label:<17}[/green] [bold]({len(members)})[/bold]  "
                       f"{_cap_list(members)}")
    # Any candidate whose tier is absent/unexpected (defensive — should not happen).
    others = [cid for t, ids in by_tier.items() if t not in known for cid in ids]
    if others:
        out.append(f"  [yellow]{'Unclassified':<17}[/yellow] [bold]({len(others)})[/bold]  "
                   f"{_cap_list(sorted(others))}")
    return out


def _print_completion_panel(
    sample_id:  str,
    ann_phages: Path,
    drafts_dir: Path,
    rpt_dir:    Path,
    stats:      dict,
    active_warnings: list[str],
) -> None:
    def _f(key) -> str:
        v = str(stats.get(key, "0"))
        return v if v else "0"

    candidates = list(ann_phages.glob("*.fasta"))

    lines = [
        "[bold]Quality summary[/bold]",
        f"  [cyan]Input contigs     :[/cyan] {_f('n_input')}",
        f"  [cyan]Candidates        :[/cyan] [bold green]{_f('n_candidates')}[/bold green]"
        f"  [dim](complete={_f('n_complete')}  HQ={_f('n_hq')}  "
        f"MQ={_f('n_mq')}  large-ND={_f('n_large_nd')}  bin={_f('n_bin')})[/dim]",
        f"  [cyan]Drafts            :[/cyan] {_f('n_draft')}",
        f"  [cyan]Dereplicated      :[/cyan] {_f('n_dereplicated')}",
        f"  [cyan]Discarded         :[/cyan] {_f('n_discarded')}",
    ]

    if candidates:
        tiers = _read_candidate_tiers(rpt_dir / "rename_map.tsv")
        cand_ids = sorted(fa.stem for fa in candidates)
        lines += ["", f"[bold]Annotation-ready candidates ({len(cand_ids)})[/bold]"]
        lines += _format_candidate_groups(cand_ids, tiers)

    lines += [
        "",
        "[bold]Output directories[/bold]",
        f"  annotation_ready/ : {ann_phages}",
        f"  drafts/           : {drafts_dir}",
        f"  rename_map.tsv    : {rpt_dir / 'rename_map.tsv'}",
    ]

    if active_warnings:
        lines += ["", "[bold yellow]Warnings[/bold yellow]"]
        lines += [f"  [yellow]⚠ {w}[/yellow]" for w in active_warnings]

    console.print(Panel(
        "\n".join(lines),
        title=f"[bold cyan]Quality complete — {sample_id}[/bold cyan]",
        border_style="cyan", padding=(0, 2),
    ))

# ── Read recruitment + coverage ──────────────────────────────────────────────

def _write_combined_reference(candidates: list, out_path: Path) -> dict:
    """Write a combined reference FASTA for read-recruitment coverage.

    Every contig gets a UNIQUE sequence name and the returned dict maps each
    name back to its candidate id (``fa.stem``). Single-contig candidates keep
    the bare candidate id (the common case); a multi-contig candidate (e.g. a
    bin-rescue bin) would otherwise emit several records with the *same* name,
    producing duplicate ``@SQ`` entries that make samtools abort the whole
    mapping pipeline — so its contigs get a ``__c{n}`` suffix. Per-candidate
    depth is later aggregated across all of a candidate's contigs via this map.
    """
    seqname_to_cand: dict = {}
    with open(out_path, "w") as out:
        for fa in candidates:
            cand_id = Path(fa).stem
            records: list = []            # one entry per contig (sequence only)
            seq_parts: list = []
            with open(fa) as f:
                for line in f:
                    if line.startswith(">"):
                        if seq_parts:
                            records.append("".join(seq_parts))
                            seq_parts = []
                    else:
                        seq_parts.append(line.rstrip())
            if seq_parts:
                records.append("".join(seq_parts))

            multi = len(records) > 1
            for i, seq in enumerate(records, start=1):
                seq_name = f"{cand_id}__c{i}" if multi else cand_id
                seqname_to_cand[seq_name] = cand_id
                out.write(f">{seq_name}\n{seq}\n")
    return seqname_to_cand


# Metagenomic (Kraken2) samples contain hundreds of viral genomes at widely
# differing abundance, so full read recruitment is both expensive and a poor
# integrity signal (depth tracks abundance, CV is legitimately uneven). For those
# we map only a representative subsample and report breadth without raising the
# CV/breadth integrity warnings (which would be false positives). Purified
# isolate (bwa-mem2) samples keep the full validation.
_METAGENOME_COV_SAMPLE = 1_500_000   # read pairs sampled for metagenomic coverage


def _is_metagenomic(cfg, sample_id: str) -> bool:
    """True when host removal ran in Kraken2 (metagenomic) mode rather than
    bwa-mem2 (purified isolate) mode.

    Read from the authoritative ``host_removal_summary.tsv`` (``mode`` column)
    so Module 06 reuses exactly what host removal decided. Defaults to False
    (purified) when the record is absent, so coverage validation stays at full
    strength unless the sample is known to be metagenomic."""
    summary = cfg.reports("02_host_removal") / sample_id / "host_removal_summary.tsv"
    if not Path(summary).exists():
        return False
    try:
        with open(summary, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if (r.get("sample") or "").strip() == sample_id:
                    # Prefer the explicit resolved sample type (honours --mode);
                    # fall back to the host-removal engine for older summaries.
                    sm = (r.get("sample_mode") or "").strip().lower()
                    if sm in ("isolate", "metagenome"):
                        return sm == "metagenome"
                    return (r.get("mode") or "").strip() == "kraken2"
    except OSError:
        pass
    return False


def _subsample_pairs(r1: Path, r2: Path, out1: Path, out2: Path,
                     n_pairs: int, log_f: Path) -> None:
    """Subsample ``n_pairs`` read pairs with seqtk. The same seed on both mates
    keeps pairing intact; seqtk emits all reads when the file has fewer."""
    for src, dst in ((r1, out1), (r2, out2)):
        with open(dst, "w") as fh:
            subprocess.run(
                ["seqtk", "sample", "-s", "100", str(src), str(n_pairs)],
                stdout=fh, stderr=subprocess.DEVNULL, check=True, timeout=1800,
            )


def _read_recruitment_coverage(
    candidates:      list,
    sample_id:       str,
    cfg,
    rpt_dir:         Path,
    log_f:           Path,
    active_warnings: list[str],
    metagenomic:     bool = False,
) -> dict:
    """Map post-host-removal reads to annotation_ready candidates.

    Computes per-candidate:
      mean_depth : mean read depth across all positions
      breadth    : fraction of positions covered at ≥1x
      cv         : coefficient of variation of depth (std/mean)

    Roux et al. 2019 (eLife 8:e42923) — read recruitment is the primary
    validation of phage genome integrity.
    Nayfach et al. 2021 (Nat Biotechnol 39:578) — read mapping for circular
    contig confirmation.

    In *metagenomic* mode (host removal ran Kraken2, i.e. a virome rather than a
    purified isolate) only a ``_METAGENOME_COV_SAMPLE``-pair subsample is mapped
    and the CV/breadth *integrity warnings* are suppressed: depth reflects
    abundance and CV is legitimately uneven across a community, so those warnings
    would be false positives. The breadth/depth/CV metrics are still recorded for
    inspection. Purified isolate mode keeps the full read set and both warnings.

    Reads auto-discovered from results/02_host_removal/{sample_id}_R*.
    Silently skipped if reads not found.
    """
    if not candidates:
        return {}

    r1 = cfg.results("02_host_removal") / f"{sample_id}_R1.fastq.gz"
    r2 = cfg.results("02_host_removal") / f"{sample_id}_R2.fastq.gz"
    if not r1.exists() or not r2.exists():
        log_info(
            f"  [coverage] reads not found at {r1.parent} — "
            "coverage validation skipped"
        )
        return {}

    cov_dir = rpt_dir / "coverage"
    cov_dir.mkdir(parents=True, exist_ok=True)
    combined  = cov_dir / "combined_candidates.fasta"
    bam       = cov_dir / "reads_vs_candidates.bam"
    depth_tsv = cov_dir / "depth.tsv"
    threads   = cfg.threads

    # Metagenomic samples: map a representative subsample, not the full set.
    map_r1, map_r2 = r1, r2
    sub_files: list[Path] = []
    if metagenomic:
        sub_r1 = cov_dir / "subsample_R1.fastq"
        sub_r2 = cov_dir / "subsample_R2.fastq"
        try:
            _subsample_pairs(r1, r2, sub_r1, sub_r2, _METAGENOME_COV_SAMPLE, log_f)
            map_r1, map_r2 = sub_r1, sub_r2
            sub_files = [sub_r1, sub_r2]
            log_info(
                f"  [coverage] metagenomic mode — breadth on a "
                f"{_METAGENOME_COV_SAMPLE:,}-pair subsample "
                "(CV/integrity warnings suppressed)"
            )
        except Exception as e:
            log_warn(f"  [coverage] subsample failed: {e} — using full read set")

    # Combined reference with unique per-contig names (maps back to candidate).
    seqname_to_cand = _write_combined_reference(candidates, combined)

    try:
        run_silent(["bwa-mem2", "index", str(combined)], log_file=log_f)
        # -M: mark split reads as secondary (consistent with host_removal).
        # Default parameters used here (not permissive): coverage validation
        # measures genuine mapping of reads to their source genome.
        run_pipeline(
            f"bwa-mem2 mem -t {threads} -M {q(combined)} {q(map_r1)} {q(map_r2)} "
            f"| samtools view -@ {min(threads,8)} -bF 2304 -u "
            f"| samtools sort -@ {min(threads, 8)} -o {q(bam)}",
            log_file=log_f,
        )
        run_silent(["samtools", "index", str(bam)], log_file=log_f)
        # -Q 20: skip alignments with mapQ < 20 to avoid
        # spurious coverage from low-confidence multimappers.
        with open(depth_tsv, "w") as depth_fh:
            subprocess.run(
                ["samtools", "depth", "-a", "-Q", "20", str(bam)],
                stdout=depth_fh,
                stderr=subprocess.DEVNULL,
                check=True, timeout=600,
            )
    except Exception as e:
        log_warn(f"  [coverage] alignment failed: {e} — coverage validation skipped")
        return {}

    depths_by_cand: dict[str, list[int]] = defaultdict(list)
    with open(depth_tsv) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 3:
                continue
            try:
                depth = int(parts[2])
            except ValueError:
                continue
            # Map the (possibly suffixed) contig name back to its candidate so a
            # multi-contig candidate's depth is aggregated under one id.
            cand_id = seqname_to_cand.get(parts[0], parts[0])
            depths_by_cand[cand_id].append(depth)

    results: dict[str, dict] = {}
    for cand_id, depths in depths_by_cand.items():
        if not depths:
            continue
        n        = len(depths)
        mean_d   = sum(depths) / n
        breadth  = sum(1 for d in depths if d >= 1) / n
        variance = sum((d - mean_d) ** 2 for d in depths) / n
        cv       = math.sqrt(variance) / mean_d if mean_d > 0 else 0.0

        results[cand_id] = {
            "mean_depth": f"{mean_d:.1f}",
            "breadth":    f"{breadth:.4f}",
            "cv":         f"{cv:.3f}",
        }
        log_detail(
            f"  [coverage] {cand_id}: "
            f"depth={mean_d:.0f}x  breadth={breadth * 100:.1f}%  CV={cv:.2f}"
        )
        if metagenomic:
            # Metrics recorded, but depth/CV reflect community abundance, not
            # integrity, so the breadth/CV warnings would be false positives.
            continue
        if breadth < 0.95:
            msg = (
                f"{cand_id}: breadth={breadth * 100:.1f}% (<95%) — "
                "uncovered region(s). Possible assembly gap or chimera."
            )
            log_warn(f"  [coverage] {msg}")
            active_warnings.append(msg)
        elif cv > 1.5:
            msg = (
                f"{cand_id}: coverage CV={cv:.2f} (>1.5) — "
                "uneven depth. Possible concatemer or chimeric assembly."
            )
            log_warn(f"  [coverage] {msg}")
            active_warnings.append(msg)
        else:
            # Per-candidate "all OK" line is detail-only (VERBOSE): on a virome
            # with dozens of candidates it is pure noise; only the WARN branches
            # above (breadth/CV) surface at NORMAL.
            log_detail(f"  [coverage] {cand_id}: uniform coverage — genome integrity OK")

    # Subsampled FASTQs are transient scratch — drop them once depth is parsed.
    for sub in sub_files:
        sub.unlink(missing_ok=True)

    return results

def _annotate_rename_map_coverage(rename_map: Path, coverage: dict) -> None:
    """Add mean_depth, breadth, cv columns to existing rename_map.tsv."""
    if not rename_map.exists() or not coverage:
        return
    with open(rename_map) as f:
        lines = f.readlines()
    if not lines:
        return

    headers = lines[0].rstrip("\n").split("\t")
    if "mean_depth" not in headers:
        headers += ["mean_depth", "breadth", "cv"]
        lines[0] = "\t".join(headers) + "\n"

    out_lines = [lines[0]]
    for line in lines[1:]:
        parts = line.rstrip("\n").split("\t")
        row   = dict(zip(headers[:len(parts)], parts))
        cand  = row.get("candidate_id", "")
        cov   = coverage.get(cand, {})
        row["mean_depth"] = cov.get("mean_depth", "")
        row["breadth"]    = cov.get("breadth", "")
        row["cv"]         = cov.get("cv", "")
        out_lines.append("\t".join(row.get(h, "") for h in headers) + "\n")

    with open(rename_map, "w") as f:
        f.writelines(out_lines)

# ── TSV summary ───────────────────────────────────────────────────────────────

_TSV_HEADERS = [
    "sample", "n_input", "n_candidates",
    "n_complete", "n_hq", "n_mq", "n_large_nd", "n_bin",
    "n_draft", "n_dereplicated", "n_discarded",
]

def _save_tsv(row: dict, path: Path) -> None:
    rows: dict[str, dict] = {}
    if path.exists():
        with open(path) as f:
            old_h = f.readline().rstrip("\n").split("\t")
            for line in f:
                cols = line.rstrip("\n").split("\t")
                if cols and cols[0]:
                    rows[cols[0]] = dict(zip(old_h, cols))
    rows[row["sample"]] = {h: str(row.get(h, "")) for h in _TSV_HEADERS}
    with open(path, "w") as f:
        f.write("\t".join(_TSV_HEADERS) + "\n")
        for r in rows.values():
            f.write("\t".join(r.get(h, "") for h in _TSV_HEADERS) + "\n")
