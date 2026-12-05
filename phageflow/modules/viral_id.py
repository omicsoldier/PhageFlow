"""PhageFlow Module 05 — Viral contig identification (geNomad [+ VirSorter2]).

Goal: classify assembled contigs as viral, prokaryotic, or plasmid.
No assumption is made about the composition of the input at this stage.
Contigs from Module 03 may include viral, bacterial, and chimeric sequences.

Consensus identification (optional)
  geNomad defines the viral set. When ``virsorter2.enabled`` is set and the
  ``virsorter`` tool + database are available, each call is cross-checked
  against VirSorter2 (Guo et al. 2021, Microbiome 9:37) — an orthogonal
  random-forest classifier — and assigned a ``viral_confidence``:
    high   = geNomad main-tier AND VirSorter2 agree
    medium = geNomad main-tier alone, OR geNomad rescued + VirSorter2 agree
    low    = geNomad rescued-tier with no VirSorter2 support
  Agreement between independent algorithmic families is the standard way to
  cut the false positives that dominate viral identification. VirSorter2 is a
  confirming vote only — it never adds or removes contigs from the set, so the
  step is fully optional and auto-skipped when absent (geNomad-only → the
  confidence is reported as ``genomad_only``).

Tool: geNomad end-to-end (Camargo et al. 2023, Nat Biotechnol 41:1783)
  geNomad combines a neural network sequence classifier with a marker
  gene database (hallmarks) to assign virus scores to contigs.
  Score range: 0.0 (prokaryotic) → 1.0 (viral).
  Precision at score ≥ 0.7: ~97%% (Camargo et al. 2023, Suppl Fig 2).

Score calibration
  enable_score_calibration: true — adjusts raw scores based on sample
    composition to reduce false positives/negatives.
  composition: auto — geNomad selects calibration based on detected
    sample composition. Preferred for inputs of unknown composition.
    Use composition=virome only when the sample is confirmed >70%% viral;
    virome calibration inflates scores on mixed samples (false positives).
    Use composition=metagenome for complex environmental metagenomes.
    Camargo et al. 2023 (Nat Biotechnol 41:1783).

Sensitivity
  sensitivity: 4.2 — maximum MMseqs2 sensitivity for hallmark detection.
    Lower values miss hallmark genes in divergent viral sequences.
    Steinegger & Soding 2017 (Nat Methods 14:1101) — MMseqs2.

Taxonomy
  lenient_taxonomy: true — enables classification beyond the ICTV
    species boundary using sequence similarity. Critical for novel
    phage lineages without close ICTV representatives.
    Without lenient taxonomy, ~40%% of environmental viral sequences
    receive no family-level classification.
    Camargo et al. 2023 (Nat Biotechnol 41:1783).

Rescue tier
  Borderline contigs (rescue_min_score ≤ score < min_score) are retained
  if their length exceeds rescue_min_length_bp. Rationale:
    - Novel lineages without close geNomad DB references score 0.4-0.6
      regardless of true viral origin.
    - Length ≥ 3,000 bp significantly reduces false-positive rate at
      borderline scores (Roux et al. 2019 MIUViG, Nat Biotechnol 37:505).
    - Microviridae (~3-6 kb) and Inoviridae (~6-9 kb) complete genomes
      fall in this size range and may score below 0.7 due to divergence.

Provirus detection
  disable_find_proviruses: true by default. Provirus detection on
  post-host-removal contigs produces primarily false positives from
  residual bacterial sequences. Enable only when specifically targeting
  lysogenic phage characterisation from metagenomic data.

Prodigal genetic code
  geNomad predicts the genetic code per contig. CrAss-like phages recode a
  stop codon — code 15 reassigns TAG->Gln, code 4 reassigns TGA->Trp — so
  under the default code 11 their proteins truncate. The predicted code is
  propagated to metadata_tsv and used by Pharokka (--genetic_code N) in
  annotate.py. Yutin et al. 2021 (Nat Commun 12:1044); code 15 experimentally
  validated by Peters et al. 2022 (bioRxiv 2022.01.06.475225).
"""

from __future__ import annotations
import csv
from collections import Counter
from pathlib import Path

from rich.panel import Panel
from rich.progress import (
    Progress, SpinnerColumn, TextColumn,
    BarColumn, MofNCompleteColumn, TimeElapsedColumn,
)

from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_ok, log_warn, log_error, console,
)
from phageflow.utils.tools import check_tool, count_fasta, require_tools, run_silent, mkdirs

STEP  = "05_viral_id"
TOOLS = ["genomad"]

# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:       Config,
    sample_id: str,
    contigs:   Path,
    force:     bool = False,
) -> tuple[Path, Path]:
    """Classify viral contigs with geNomad for a single sample.

    Parameters
    ----------
    contigs : NR contigs FASTA from assembly step

    Returns
    -------
    (virus_fna, metadata_tsv)
        virus_fna    : path to filtered viral FASTA
        metadata_tsv : path to per-contig metadata (topology, genetic_code, score)
    """
    contigs = Path(contigs)
    out_dir  = cfg.results(STEP)
    rpt_dir  = cfg.reports(STEP) / sample_id
    genomad_dir = rpt_dir / "genomad"   # geNomad writes here
    log_f    = rpt_dir / f"{sample_id}_viral_id.log"
    mkdirs(out_dir, rpt_dir, genomad_dir)

    virus_fna    = out_dir / f"{sample_id}_virus.fna"
    metadata_tsv = out_dir / f"{sample_id}_metadata.tsv"

    log_step(f"Module 05 — viral identification  [{sample_id}]")
    log_info(f"  Contigs : {contigs}")

    if virus_fna.exists() and virus_fna.stat().st_size > 0 and not force:
        log_info("  Already classified — skipping  (--force to re-run)")
        return virus_fna, metadata_tsv

    db = cfg.databases.genomad
    if not db or not Path(db).exists():
        log_error(
            "  geNomad database not found. "
            "Set databases.genomad in config.yaml or run: "
            "genomad download-database databases/"
        )
        raise FileNotFoundError(f"geNomad database not found: {db}")
    # Defensive: `genomad download-database X` creates X/genomad_db/ (nested).
    # If the configured path lacks version.txt but a nested genomad_db/ has it,
    # resolve to the nested directory so older configs keep working.
    db = Path(db)
    if not (db / "version.txt").exists() and (db / "genomad_db" / "version.txt").exists():
        db = db / "genomad_db"
        log_info(f"  geNomad DB resolved to nested path: {db}")

    require_tools(*TOOLS)
    active_warnings: list[str] = []

    # Single pass over the assembly FASTA; reused by _process_results below.
    n_input = count_fasta(contigs)
    log_info(f"  Input   : {n_input:,} sequences")

    vs2_enabled = bool(getattr(cfg, "virsorter2", None) and cfg.virsorter2.enabled)
    n_steps = 3 if vs2_enabled else 2

    with Progress(
        SpinnerColumn(spinner_name="dots2"),
        TextColumn("[bold cyan]{task.description:<60}"),
        BarColumn(bar_width=20, complete_style="cyan", finished_style="green"),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
        console=console,
        transient=True,
    ) as progress:
        task = progress.add_task("Initializing...", total=n_steps)

        # ── Step 1: geNomad classification ────────────────────────────────────
        progress.update(task, description=f"[1/{n_steps}] geNomad  — end-to-end classification")
        _run_genomad(contigs, genomad_dir, Path(db), cfg, log_f, force)
        progress.advance(task)

        # ── Step 2 (optional): VirSorter2 orthogonal identification ────────────
        vs2_hits: dict | None = None
        if vs2_enabled:
            progress.update(task, description=f"[2/{n_steps}] VirSorter2 — orthogonal classification")
            vs2_hits = _run_and_parse_virsorter2(
                contigs, rpt_dir, cfg, log_f, force, active_warnings,
            )
            progress.advance(task)

        # ── Final step: Parse + filter + consensus + write outputs ─────────────
        progress.update(task, description=f"[{n_steps}/{n_steps}] Parsing + consensus — topology · code · taxonomy")
        stats = _process_results(
            contigs, genomad_dir, virus_fna, metadata_tsv,
            cfg, sample_id, active_warnings, n_total=n_input,
            vs2_hits=vs2_hits,
        )
        progress.advance(task)

    _save_tsv({**stats, "sample": sample_id}, rpt_dir / "viral_id_summary.tsv")
    _print_completion_panel(sample_id, virus_fna, metadata_tsv,
                            rpt_dir, stats, active_warnings)
    log_step(f"Module 05 completed ✓  [{sample_id}]")
    return virus_fna, metadata_tsv

# ── geNomad runner ────────────────────────────────────────────────────────────

def _run_genomad(
    contigs:     Path,
    genomad_dir: Path,
    db:          Path,
    cfg:         Config,
    log_f:       Path,
    force:       bool,
) -> None:
    """Run geNomad end-to-end on contigs.

    geNomad creates a subdirectory named after the input file stem inside
    genomad_dir. The virus_summary.tsv and virus_genes.tsv produced there
    are the primary outputs.
    """
    stem = contigs.stem
    expected_summary = genomad_dir / stem / f"{stem}_virus_summary.tsv"

    if expected_summary.exists() and not force:
        log_info("  [geNomad] output already exists — skipping")
        return

    cmd = [
        "genomad", "end-to-end",
        str(contigs),
        str(genomad_dir),
        str(db),
        "--threads", str(cfg.threads),
        "--quiet",
        "--cleanup",                   # remove large annotate/ intermediate dir
        "--sensitivity", str(cfg.genomad.sensitivity),
        # geNomad drops everything below --min-score from virus_summary.tsv.
        # Use the lower rescue threshold here; _parse_virus_summary() applies
        # the main/rescued tiers afterwards. Otherwise the rescue tier could
        # never contain any contig.
        "--min-score", str(min(cfg.genomad.min_score, cfg.genomad.rescue_min_score)),
        "--min-virus-hallmarks", str(cfg.genomad.min_hallmarks),
    ]

    if cfg.genomad.enable_score_calibration:
        cmd += ["--enable-score-calibration",
                "--composition", cfg.genomad.composition]
    if cfg.genomad.lenient_taxonomy:
        cmd.append("--lenient-taxonomy")
    if cfg.genomad.disable_find_proviruses:
        cmd.append("--disable-find-proviruses")
    if cfg.genomad.splits > 0:
        cmd += ["--splits", str(cfg.genomad.splits)]

    log_info(
        f"  [geNomad] calibration={cfg.genomad.enable_score_calibration} "
        f"composition={cfg.genomad.composition} "
        f"lenient-tax={cfg.genomad.lenient_taxonomy} "
        f"sensitivity={cfg.genomad.sensitivity}"
    )
    run_silent(cmd, log_file=log_f)
    log_ok("  [geNomad] classification complete")

# ── VirSorter2 (orthogonal identifier for consensus) ──────────────────────────

def _run_and_parse_virsorter2(
    contigs:         Path,
    rpt_dir:         Path,
    cfg:             Config,
    log_f:           Path,
    force:           bool,
    active_warnings: list[str],
) -> dict | None:
    """Run VirSorter2 as a second, independent viral identifier.

    VirSorter2 (Guo et al. 2021, Microbiome 9:37) uses random-forest classifiers
    over an orthogonal feature set to geNomad's marker + neural-network approach.
    Agreement between the two raises confidence in a viral call and reduces
    false positives (the dominant error mode in viral identification).

    Returns ``{base_contig_id: {"score": float, "group": str}}`` for the contigs
    VirSorter2 calls viral, or ``None`` when the step is skipped (tool or
    database missing, or the tool failed). Never fatal — geNomad alone still
    defines the viral set.
    """
    vs = cfg.virsorter2
    if not check_tool("virsorter"):
        msg = ("VirSorter2 (virsorter) not installed — consensus skipped "
               "(conda install -c bioconda virsorter=2)")
        log_warn(f"  [VirSorter2] {msg}")
        active_warnings.append(msg)
        return None
    if not vs.db or not Path(vs.db).exists():
        msg = "VirSorter2 database not set (virsorter2.db) — consensus skipped"
        log_warn(f"  [VirSorter2] {msg}")
        active_warnings.append(msg)
        return None

    vs2_dir   = rpt_dir / "virsorter2"
    score_tsv = vs2_dir / "final-viral-score.tsv"
    if score_tsv.exists() and not force:
        log_info("  [VirSorter2] output already exists — reusing")
        return _parse_virsorter2_scores(score_tsv)

    mkdirs(vs2_dir)
    cmd = [
        "virsorter", "run",
        "-w", str(vs2_dir),
        "-i", str(contigs),
        "--db-dir", str(vs.db),
        "--min-score", str(vs.min_score),
        "--include-groups", vs.groups,
        "-j", str(cfg.threads),
        "--keep-original-seq",
        "all",
    ]
    log_info(
        f"  [VirSorter2] groups={vs.groups} min-score={vs.min_score}"
    )
    try:
        run_silent(cmd, log_file=log_f)
    except Exception as e:  # noqa: BLE001 - never fatal
        msg = f"VirSorter2 failed ({e}) — consensus skipped (geNomad only)"
        log_warn(f"  [VirSorter2] {msg}")
        active_warnings.append(msg)
        return None

    if not score_tsv.exists():
        msg = "VirSorter2 produced no score table — consensus skipped"
        log_warn(f"  [VirSorter2] {msg}")
        active_warnings.append(msg)
        return None

    hits = _parse_virsorter2_scores(score_tsv)
    log_ok(f"  [VirSorter2] {len(hits):,} viral contig(s) called "
           f"(min-score {vs.min_score})")
    return hits


def _parse_virsorter2_scores(path: Path) -> dict:
    """Parse VirSorter2 ``final-viral-score.tsv`` → {base_contig: {score, group}}.

    VirSorter2 appends ``||full`` / ``||<n>_partial`` to each seqname; the base
    contig id (which matches geNomad's seq_name) is the part before ``||``. A
    contig can appear as several fragments — keep the highest ``max_score``.
    """
    best: dict = {}
    if not path.exists():
        return best
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            seq = (row.get("seqname") or "").strip()
            if not seq:
                continue
            base = seq.split("||", 1)[0]
            try:
                score = float(row.get("max_score", 0) or 0)
            except (ValueError, TypeError):
                score = 0.0
            group = (row.get("max_score_group") or "").strip()
            prev = best.get(base)
            if prev is None or score > prev["score"]:
                best[base] = {"score": score, "group": group}
    return best


def _parent_contig(seq: str) -> str:
    """Return the parent contig id of a geNomad seq_name.

    When provirus detection is enabled, geNomad names integrated proviruses
    ``<contig>|provirus_<start>_<end>``; VirSorter2 scores the whole parent
    contig, so its base id is the part before ``|provirus``. Whole-contig
    viruses have no such suffix and are returned unchanged.
    """
    return seq.split("|provirus", 1)[0]


def _apply_consensus(viral_hits: dict, vs2_hits: dict | None) -> dict:
    """Annotate each geNomad viral hit with VirSorter2 agreement + a confidence.

    Confidence tiers (geNomad defines the set; VirSorter2 is a confirming vote):
      high         : geNomad main-tier AND VirSorter2 also calls it
      medium       : geNomad main-tier alone, OR geNomad rescued + VS2 confirms
      low          : geNomad rescued-tier and VS2 does not confirm
      genomad_only : VirSorter2 not run (no consensus available)

    A geNomad provirus is matched to its parent contig's VirSorter2 score, since
    VS2 scores whole contigs rather than excised proviruses.

    Returns a count per tier plus ``vs2_confirmed`` (hits VS2 agreed on).
    """
    counts = {"high": 0, "medium": 0, "low": 0, "genomad_only": 0, "vs2_confirmed": 0}
    vs2_enabled = vs2_hits is not None
    for seq, info in viral_hits.items():
        vs2 = (vs2_hits.get(seq) or vs2_hits.get(_parent_contig(seq))) \
            if vs2_enabled else None
        called = vs2 is not None
        info["vs2_called"] = ("yes" if called else "no") if vs2_enabled else "NA"
        info["vs2_score"]  = f"{vs2['score']:.3f}" if called else ""
        info["vs2_group"]  = vs2["group"] if called else ""

        if not vs2_enabled:
            conf = "genomad_only"
        elif info["status"] == "main" and called:
            conf = "high"
        elif info["status"] == "main" or (info["status"] == "rescued" and called):
            conf = "medium"
        else:   # rescued and not VS2-confirmed
            conf = "low"

        info["viral_confidence"] = conf
        counts[conf] = counts.get(conf, 0) + 1
        if called:
            counts["vs2_confirmed"] += 1
    return counts

def _process_results(
    contigs:      Path,
    genomad_dir:  Path,
    virus_fna:    Path,
    metadata_tsv: Path,
    cfg:          Config,
    sample_id:    str,
    active_warnings: list[str],
    n_total:      int | None = None,
    vs2_hits:     dict | None = None,
) -> dict:
    """Parse geNomad outputs, filter, extract FASTAs, write metadata TSV.

    When ``vs2_hits`` is provided (VirSorter2 ran), each viral call is annotated
    with a VirSorter2 agreement flag and a ``viral_confidence`` tier.
    """

    # Locate geNomad output files
    virus_summary_f, virus_genes_f = _find_genomad_outputs(genomad_dir)

    # Parse virus_summary.tsv — scores, topology, taxonomy, genetic_code
    viral_hits = _parse_virus_summary(
        virus_summary_f,
        cfg.genomad.min_score,
        cfg.genomad.rescue_min_score,
        cfg.genomad.rescue_min_length_bp,
    )

    if not viral_hits:
        msg = "No viral contigs identified by geNomad."
        log_warn(f"  {msg}")
        active_warnings.append(msg)
        virus_fna.write_text("")
        metadata_tsv.write_text("")
        return {"n_total": "0", "n_main": "0", "n_rescued": "0",
                "n_viral": "0", "top_family": "N/A", "has_crasslike": "False"}

    # Fallback: get genetic_code from _virus_genes.tsv for any contigs
    # where virus_summary didn't report it (geNomad <1.8 may omit the column)
    codes_from_genes = _parse_genetic_codes_from_genes(
        virus_genes_f, set(viral_hits.keys())
    )
    for seq, info in viral_hits.items():
        if info.get("genetic_code", 0) == 0 and seq in codes_from_genes:
            info["genetic_code"] = codes_from_genes[seq]

    # Consensus with VirSorter2 (annotates each hit with vs2_* + viral_confidence)
    consensus = _apply_consensus(viral_hits, vs2_hits)
    n_vs2_only = 0
    if vs2_hits is not None:
        # A VS2 contig is "geNomad-called" if it is a viral hit directly or is
        # the parent contig of a geNomad provirus (which VS2 scores whole).
        genomad_contigs = {_parent_contig(s) for s in viral_hits}
        n_vs2_only = sum(1 for s in vs2_hits if s not in genomad_contigs)
        log_ok(
            f"  [consensus] high={consensus['high']}  medium={consensus['medium']}  "
            f"low={consensus['low']}  (VS2-confirmed={consensus['vs2_confirmed']})"
        )
        if n_vs2_only:
            msg = (f"{n_vs2_only} contig(s) called by VirSorter2 but not geNomad "
                   "— not added to the viral set (no geNomad metadata); review the "
                   "VirSorter2 table if recall is critical")
            log_info(f"  [consensus] {msg}")
            active_warnings.append(msg)

    # Count tiers
    n_main    = sum(1 for v in viral_hits.values() if v["status"] == "main")
    n_rescued = sum(1 for v in viral_hits.values() if v["status"] == "rescued")
    if n_total is None:
        n_total = count_fasta(contigs)

    log_ok(
        f"  [filter] {len(viral_hits):,} viral contigs "
        f"({n_main} main ≥{cfg.genomad.min_score}  "
        f"{n_rescued} rescued)"
    )

    if n_rescued:
        log_info(
            f"  [rescue] {n_rescued} borderline contigs retained "
            f"(score {cfg.genomad.rescue_min_score}–{cfg.genomad.min_score}, "
            f"length ≥{cfg.genomad.rescue_min_length_bp:,} bp)"
        )

    # Extract viral FASTAs from contigs
    n_written = _extract_viral_fastas(contigs, set(viral_hits.keys()), virus_fna)
    log_ok(f"  [extract] {n_written:,} sequences written to {virus_fna.name}")

    # Taxonomy summary
    families  = _collect_families(viral_hits)
    top_family = families[0][0] if families else "Unknown"
    has_crasslike = any(
        int(v.get("genetic_code", 11)) == 15 for v in viral_hits.values()
    )
    if has_crasslike:
        log_info(
            "  [taxonomy] alternative genetic code 15 detected (TAG->Gln; "
            "CrAss-like) — propagated per-contig to Pharokka --genetic_code"
        )

    # Propagate topology summary to log
    topologies = Counter(v["topology"] for v in viral_hits.values())
    topo_str = "  ".join(f"{t}={n}" for t, n in topologies.most_common())
    log_info(f"  [topology] {topo_str}")

    # Write metadata TSV (critical link to quality.py and annotate.py)
    _write_metadata(viral_hits, metadata_tsv)
    log_ok(f"  [metadata] written → {metadata_tsv.name}")

    naming_levels   = _collect_naming_levels(viral_hits)
    top_naming      = naming_levels[0][0] if naming_levels else "Phage"
    n_known_family  = sum(1 for v in viral_hits.values() if v["family"] != "Unknown")

    return {
        "n_input_contigs": str(n_total),
        "n_viral":         str(len(viral_hits)),
        "n_main":          str(n_main),
        "n_rescued":       str(n_rescued),
        "top_family":      top_family,
        "top_naming_level": top_naming,
        "n_known_family":  str(n_known_family),
        "has_crasslike":   str(has_crasslike),
        "topologies":      topo_str,
        "virsorter2":      "on" if vs2_hits is not None else "off",
        "n_conf_high":     str(consensus["high"]),
        "n_conf_medium":   str(consensus["medium"]),
        "n_conf_low":      str(consensus["low"]),
        "n_vs2_confirmed": str(consensus["vs2_confirmed"]),
        "n_vs2_only":      str(n_vs2_only),
    }

# ── geNomad output discovery ──────────────────────────────────────────────────

def _find_genomad_outputs(genomad_dir: Path) -> tuple[Path, Path]:
    """Locate virus_summary and virus_genes TSVs inside geNomad output dir.

    geNomad creates a subdirectory named after the input file stem.
    We use glob to avoid hardcoding the stem.
    """
    summaries = sorted(genomad_dir.rglob("*_virus_summary.tsv"))
    if not summaries:
        raise FileNotFoundError(
            f"geNomad virus_summary.tsv not found in {genomad_dir}. "
            "Check geNomad log for errors."
        )
    virus_summary_f = summaries[0]
    genomad_out     = virus_summary_f.parent
    stem            = virus_summary_f.stem.replace("_virus_summary", "")
    virus_genes_f   = genomad_out / f"{stem}_virus_genes.tsv"
    return virus_summary_f, virus_genes_f

# ── Parsing ───────────────────────────────────────────────────────────────────

def _parse_virus_summary(
    path:                Path,
    min_score:           float,
    rescue_min_score:    float,
    rescue_min_length_bp: int,
) -> dict:
    """Parse geNomad virus_summary.tsv.

    Returns {seq_name: {score, topology, genetic_code, n_hallmarks,
                        taxonomy, family, finest, status, length}}

    Filtering logic
    ---------------
    main     : score ≥ min_score (0.7 by default, ~97% precision)
    rescued  : rescue_min_score ≤ score < min_score AND length ≥ rescue_min_length_bp
               Novel lineages without close DB relatives score 0.4–0.6.
               Rescue prevents losing genuine phages not in geNomad DB.
               Reference: Camargo et al. 2023, Nat Biotechnol 41:1783.
    discarded: everything else
    """
    if not path.exists():
        raise FileNotFoundError(f"virus_summary.tsv not found: {path}")

    hits: dict = {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            seq_name = row.get("seq_name", "").strip()
            if not seq_name:
                continue

            try:
                score  = float(row.get("virus_score", 0) or 0)
                length = int(row.get("length", 0) or 0)
            except (ValueError, TypeError):
                continue

            # Determine tier
            if score >= min_score:
                status = "main"
            elif score >= rescue_min_score and length >= rescue_min_length_bp:
                status = "rescued"
            else:
                continue   # below threshold — discard

            topology     = (row.get("topology")     or "NA").strip()
            n_hallmarks  = int(row.get("n_hallmarks", 0) or 0)
            taxonomy_str = (row.get("taxonomy")     or "").strip()
            tax          = _parse_taxonomy(taxonomy_str)

            # genetic_code: may be in virus_summary (geNomad ≥1.8) or absent
            try:
                gc = int(row.get("genetic_code", 11) or 11)
            except (ValueError, TypeError):
                gc = 11

            hits[seq_name] = {
                "score":        score,
                "length":       length,
                "topology":     topology,
                "n_hallmarks":  n_hallmarks,
                "genetic_code": gc,
                "taxonomy":     taxonomy_str,
                "family":       tax["family"],
                "finest":       tax["finest"],
                "naming_level": tax["naming_level"],
                "status":       status,
            }
    return hits

def _parse_genetic_codes_from_genes(path: Path, viral_seqs: set) -> dict:
    """Parse _virus_genes.tsv for genetic_code per contig (mode across genes).

    Fallback for geNomad versions that don't report genetic_code in
    virus_summary.tsv. All genes of a given contig use the same genetic
    code in geNomad, so the mode = the true value.
    """
    if not path.exists():
        return {}
    codes: dict[str, list] = {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            # virus_genes.tsv identifies genes as "<contig>_<n>" in the "gene"
            # column. Contig names may themselves contain "|" or "_"
            # (e.g. "SPAdes|NODE_1_length_..."), so strip only the gene index.
            gene = (row.get("gene") or row.get("seq_name") or "").strip()
            contig = gene.rsplit("_", 1)[0] if "_" in gene else gene
            if contig not in viral_seqs:
                continue
            try:
                gc = int(row.get("genetic_code", 11) or 11)
            except (ValueError, TypeError):
                gc = 11
            codes.setdefault(contig, []).append(gc)
    return {
        contig: Counter(vals).most_common(1)[0][0]
        for contig, vals in codes.items()
    }

def _parse_taxonomy(taxonomy_str: str) -> dict:
    """Extract family and finest level from geNomad semicolon-separated lineage.

    geNomad taxonomy format (with --lenient-taxonomy):
        Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;
        Caudovirales;Drexlerviridae;Lambdavirus

    ICTV rank suffixes (used to avoid mis-classifying higher ranks as family):
        Realm   : -viria        e.g. Duplodnaviria
        Kingdom : -virae        e.g. Heunggongvirae
        Phylum  : -viricota     e.g. Uroviricota
        Class   : -viricetes    e.g. Caudoviricetes
        Order   : -virales      e.g. Caudovirales
        Family  : -viridae      e.g. Drexlerviridae  ← only this level
        Genus   : -virus        e.g. Lambdavirus

    Family: ONLY levels ending in 'viridae' (not -viria, -viricota, etc.)
            → 'Unknown' when classification does not reach family rank

    Finest: last non-empty level (genus/species with --lenient-taxonomy)
            → used as naming_level fallback in quality.py when family is Unknown

    naming_level: family if known, else finest non-Viruses level, else 'Phage'
                  → used by Module 06 to group contigs for co-binning and
                    recorded as metadata; it no longer forms the candidate_id,
                    which is the stable, taxonomy-free {sample}_candidate_{NNN}.
    """
    if not taxonomy_str:
        return {"family": "Unknown", "finest": "Unknown", "naming_level": "Phage"}

    levels = [l.strip() for l in taxonomy_str.split(";") if l.strip()]

    # Family: strictly -viridae suffix (ICTV standard)
    family = "Unknown"
    for level in reversed(levels):
        if level.endswith("viridae"):
            family = level
            break

    finest = levels[-1] if levels else "Unknown"

    # naming_level: best available rank for candidate naming
    # Priority: family > finest (if not a root/realm) > 'Phage'
    if family != "Unknown":
        naming_level = family
    elif finest not in ("Unknown", "Viruses", ""):
        naming_level = finest
    else:
        naming_level = "Phage"

    return {"family": family, "finest": finest, "naming_level": naming_level}

# ── FASTA extraction ──────────────────────────────────────────────────────────

def _extract_viral_fastas(
    contigs: Path, viral_seqs: set, output: Path
) -> int:
    """Extract viral contigs from assembly FASTA by sequence ID.

    geNomad's seq_name matches the first whitespace-delimited token of the
    FASTA header (i.e. the sequence ID, not the full description line).
    """
    n = 0
    write = False
    with open(contigs) as f_in, open(output, "w") as f_out:
        for line in f_in:
            if line.startswith(">"):
                header_id = line[1:].split()[0].strip()
                write = header_id in viral_seqs
                if write:
                    n += 1
            if write:
                f_out.write(line)
    return n

# ── Metadata TSV ──────────────────────────────────────────────────────────────

_META_HEADERS = [
    "seq_name", "length", "virus_score", "n_hallmarks",
    "topology", "genetic_code", "family", "finest", "naming_level", "taxonomy", "status",
    "viral_confidence", "vs2_called", "vs2_score", "vs2_group",
]

def _write_metadata(hits: dict, path: Path) -> None:
    """Write per-contig metadata TSV.

    This file is the critical data link between viral_id → quality → annotate:
      topology     → rename_map.tsv topology column
      genetic_code → Pharokka --genetic_code
      family       → geNomad family metadata (manifest display_name)
      finest       → co-binning granularity (--lenient-taxonomy)
    """
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=_META_HEADERS, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for seq, info in sorted(hits.items(), key=lambda x: -x[1]["score"]):
            writer.writerow({
                "seq_name":    seq,
                "length":      info["length"],
                "virus_score": f"{info['score']:.4f}",
                "n_hallmarks": info["n_hallmarks"],
                "topology":    info["topology"],
                "genetic_code": info["genetic_code"],
                "family":      info["family"],
                "finest":      info["finest"],
                "naming_level": info.get("naming_level", info["family"] if info["family"] != "Unknown" else "Phage"),
                "taxonomy":    info["taxonomy"],
                "status":      info["status"],
                "viral_confidence": info.get("viral_confidence", "genomad_only"),
                "vs2_called":  info.get("vs2_called", "NA"),
                "vs2_score":   info.get("vs2_score", ""),
                "vs2_group":   info.get("vs2_group", ""),
            })

# ── Helpers ───────────────────────────────────────────────────────────────────

def _collect_families(hits: dict) -> list[tuple[str, int]]:
    """Return sorted list of (family, count) by frequency."""
    return Counter(v["family"] for v in hits.values()).most_common()

def _collect_naming_levels(hits: dict) -> list[tuple[str, int]]:
    """Return sorted list of (naming_level, count) by frequency.

    naming_level is the best available rank for candidate naming:
    family if known, finest otherwise, 'Phage' if unclassified.
    """
    return Counter(v.get("naming_level", "Phage") for v in hits.values()).most_common()

# ── Completion panel ──────────────────────────────────────────────────────────

def _print_completion_panel(
    sample_id:    str,
    virus_fna:    Path,
    metadata_tsv: Path,
    rpt_dir:      Path,
    stats:        dict,
    active_warnings: list[str],
) -> None:
    def _f(val) -> str:
        return "[dim]N/A[/dim]" if str(val) in ("", "None", "N/A") else str(val)

    n_input  = _f(stats.get("n_input_contigs", "N/A"))
    n_viral  = stats.get("n_viral",   "0")
    n_main   = stats.get("n_main",    "0")
    n_resc   = stats.get("n_rescued", "0")
    family   = _f(stats.get("top_family", "N/A"))
    topos    = _f(stats.get("topologies", "N/A"))
    crasslike = stats.get("has_crasslike", "False") == "True"

    try:
        pct = f"{int(n_viral) / int(n_input) * 100:.1f}%"
    except (ValueError, ZeroDivisionError):
        pct = "N/A"

    # Collect naming_level info for display
    top_naming = _f(stats.get("top_naming_level", family))
    family_known = stats.get("n_known_family", "0") != "0"

    lines = [
        "[bold]Viral contigs[/bold]",
        f"  [cyan]Input contigs  :[/cyan] {n_input}",
        f"  [cyan]Viral retained :[/cyan] [bold green]{n_viral}[/bold green] "
        f"({pct})  [dim]main={n_main}  rescued={n_resc}[/dim]",
        f"  [cyan]Top family     :[/cyan] {family}"
        + ("" if family_known else "  [dim](family unresolved — using finest level for naming)[/dim]"),
        f"  [cyan]Naming level   :[/cyan] {top_naming}",
        f"  [cyan]Topology       :[/cyan] {topos}",
    ]
    if stats.get("virsorter2") == "on":
        lines.append(
            "  [cyan]Consensus      :[/cyan] "
            f"[bold green]high={stats.get('n_conf_high', '0')}[/bold green]  "
            f"medium={stats.get('n_conf_medium', '0')}  "
            f"[dim]low={stats.get('n_conf_low', '0')}[/dim]  "
            f"[dim](geNomad+VirSorter2; VS2-only not in set={stats.get('n_vs2_only', '0')})[/dim]"
        )
    if crasslike:
        lines.append(
            "  [yellow]⚡ CrAss-like detected[/yellow]  "
            "[dim]genetic_code=15 → Pharokka --genetic_code 15[/dim]"
        )
    lines += [
        "",
        "[bold]Output files[/bold]",
        f"  Viral FASTA : {virus_fna}",
        f"  Metadata    : {metadata_tsv}",
        f"  Summary     : {rpt_dir / 'viral_id_summary.tsv'}",
    ]
    if active_warnings:
        lines += ["", "[bold yellow]Warnings[/bold yellow]"]
        lines += [f"  [yellow]⚠ {w}[/yellow]" for w in active_warnings]

    console.print(Panel(
        "\n".join(lines),
        title=f"[bold cyan]Viral ID complete — {sample_id}[/bold cyan]",
        border_style="cyan", padding=(0, 2), width=120,
    ))

# ── TSV summary ───────────────────────────────────────────────────────────────

_TSV_HEADERS = [
    "sample", "n_input_contigs", "n_viral", "n_main", "n_rescued",
    "top_family", "top_naming_level", "n_known_family", "has_crasslike", "topologies",
    "virsorter2", "n_conf_high", "n_conf_medium", "n_conf_low",
    "n_vs2_confirmed", "n_vs2_only",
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
