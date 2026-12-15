"""PhageFlow Module 02 — Host read removal.

Goal: remove host-derived reads from paired-end Illumina reads, retaining
reads of non-host origin for downstream assembly. No assumption is made
about the composition of the non-host fraction at this stage.

Two modes are available:

bwa-mem2 (RECOMMENDED)
  Maps reads against one or more host reference genome(s).
  Reads that do NOT map are retained as candidate non-host reads.
  Singletons (one mate maps, one does not) are retained separately
  for use as --s1 input to SPAdes, which is critical for recovering
  terminal repeats (DTR/ITR) of circular viral genomes.

  Alignment uses permissive parameters (-A 1 -B 2 -O 2,2) to maximise
  sensitivity for divergent host strains. Using default BWA parameters
  risks retaining divergent host reads as false non-host signal.
  Schmieder & Edwards 2011 (Bioinformatics 27:863) — DeconSeq;
  Li 2013 (arXiv:1303.3997) — BWA-MEM parameter rationale.

  Level A post-check: subsamples 50,000 reads and screens with Kraken2
  to detect residual bacterial contamination. Diagnostic only — no reads
  are removed. Warns if bacterial fraction exceeds contamination_warn_pct.

Kraken2 (alternative)
  Taxonomic classification against a k-mer database.
  Unclassified reads + viral-classified reads are retained.
  Appropriate when no host genome is available.

  Parameters (configurable via host_removal.kraken2_confidence /
  kraken2_min_hit_groups): default --confidence 0.1 --minimum-hit-groups 2.
  Confidence trades host depletion against phage retention. A very strict
  value (e.g. 0.5) spares divergent viral reads with partial k-mer matches to
  bacteria but, on RefSeq-poor communities such as soil, classifies almost
  nothing — leaving host in. 0.1 is the usual host-depletion setting: it
  removes real host while sparing reads with only incidental matches. Raise it
  to protect phage reads at the cost of leaving host; lower to 0.0 for
  aggressive depletion.
    Wood et al. 2019 (Genome Biol 20:257) — Kraken2.
    Pinto et al. 2024 (Nat Biotechnol 42:651-662; DOI
      10.1038/s41587-023-01799-4) — Phanta, a phage-inclusive Kraken2 profiler,
      uses confidence 0.1 by default (bhattlab/phanta config.yaml), the same
      value adopted here.
    Nephele WGSA2 (NIAID) — community shotgun-metagenomics platform that
      offers Kraken2-based host decontamination at a low confidence threshold.

  Optional Level B post-filter: bwa-mem2 alignment against bacterial
  species detected at >postfilter_min_pct by Kraken2. Recovers singletons
  lost by Kraken2 paired-end classification of terminal repeat reads.

Singleton recovery rationale
  In paired-end sequencing of circular genomes with DTR/ITR, read pairs
  that span the terminal repeat junction may have one mate map to host
  and one mate fail to map (or map to the virus). Retaining singletons
  ensures these reads contribute to assembly of genome termini.
  Bankevich et al. 2012 (J Comput Biol 19:455) — SPAdes.
"""
from __future__ import annotations
import subprocess
import shutil
from pathlib import Path
from typing import List, Optional

from rich.panel import Panel
from rich.progress import (
    Progress, SpinnerColumn, TextColumn,
    BarColumn, MofNCompleteColumn, TimeElapsedColumn,
)

from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_ok, log_warn, log_error, console,
)
from phageflow.utils.tools import (
    require_tools, run_silent, run_pipeline, q, human_size, mkdirs,
    safe_extract_zip,
)
from phageflow.modules.read_composition import write_composition

STEP          = "02_host_removal"
TOOLS_BWA     = ["bwa-mem2", "samtools"]
TOOLS_K2      = ["kraken2", "seqtk"]
FASTA_EXTS    = {".fasta", ".fa", ".fna", ".fas"}
TAXID_VIRUSES = 10239

# Non-host retention thresholds
# These are agnostic to sample composition — the non-host fraction
# may be viral, plasmid, or other non-host sequence.
_NONHOST_GOOD     = 50.0   # green: >50% retained
_NONHOST_WARN     = 20.0   # yellow: <20% may indicate reference mismatch
_NONHOST_CRITICAL =  5.0   # red: <5% almost certainly a reference error

# Kraken2: warn if >80% unclassified (DB may lack the host genome)
_K2_UNCLASS_WARN  = 0.80
_MIN_READS       = 50_000
_SAMTOOLS_MIN_VERSION = (1, 15)
_LEVEL_A_SUBSAMPLE    = 50_000

def run(
    cfg:             Config,
    sample_id:       str,
    r1:              Path,
    r2:              Path,
    force:           bool                = False,
    host_file:       Optional[Path]      = None,
    accessions:      Optional[List[str]] = None,
    accessions_file: Optional[Path]      = None,
    kraken_db:       Optional[Path]      = None,
    sample_mode:     str                 = "auto",
) -> tuple:
    r1 = Path(r1); r2 = Path(r2)
    out_dir  = cfg.results(STEP)
    rpt_dir  = cfg.reports(STEP) / sample_id
    host_dir = rpt_dir / "host_genomes"
    tmp_dir  = out_dir / "tmp" / sample_id

    use_bwa = bool(host_file or accessions or accessions_file)
    if use_bwa:
        mkdirs(out_dir, rpt_dir, host_dir, tmp_dir)
    else:
        mkdirs(out_dir, rpt_dir, tmp_dir)

    r1_out        = out_dir / f"{sample_id}_R1.fastq.gz"
    r2_out        = out_dir / f"{sample_id}_R2.fastq.gz"
    singleton_out = out_dir / f"{sample_id}_singletons.fastq.gz"
    log_f         = cfg.log_file(sample_id, "host_removal")

    log_step(f"Module 02 — host removal  [{sample_id}]")
    log_info(f"  {sample_id}  ·  R1: {human_size(r1)}  ·  R2: {human_size(r2)}")

    if r1_out.exists() and r1_out.stat().st_size > 0 and not force:
        log_info("  Already processed — skipping  (--force to re-run)")
        return r1_out, r2_out, singleton_out

    active_warnings: list[str] = []
    always = list(cfg.host_removal.always_include_accessions or [])

    if use_bwa:
        require_tools(*TOOLS_BWA)
        _check_samtools_version()
        combined = host_dir / "combined_hosts.fasta"
        if accessions:
            _host_label = ", ".join(accessions)
        elif host_file:
            _host_label = Path(host_file).name
        else:
            _host_label = f"accessions file {Path(accessions_file).name}"
        log_info(f"  mode: bwa-mem2  ·  host: {_host_label}")
        n_steps = 3
    else:
        require_tools(*TOOLS_K2)
        db = kraken_db or cfg.databases.kraken2
        if not db or not Path(db).exists():
            log_error(
                "  No host reference provided and no Kraken2 database found.\n"
                "  Provide at least one of:\n"
                "    --accessions GCF_XXXXXXXX.X\n"
                "    --host-file /path/to/host.fasta\n"
                "    --kraken-db /path/to/k2_db\n"
                "  Or set databases.kraken2 in config.yaml"
            )
            # Raise (not sys.exit) so `phageflow run` can continue with the
            # next sample and record the failure.
            raise FileNotFoundError(
                f"No host reference and no Kraken2 database found (kraken2 db: {db})"
            )
        log_info(f"  mode: Kraken2  ·  db: {Path(str(db)).name}")
        if cfg.host_removal.kraken2_postfilter:
            log_info("  Kraken2 postfilter: bwa-mem2 active (recovers DTR/ITR singletons)")
        n_steps = 3 if cfg.host_removal.kraken2_postfilter else 2

    stats: dict = {}
    composition = None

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

        if use_bwa:
            progress.update(task, description="[1/3] bwa-mem2 — reference + index")
            idx = Path(str(combined) + ".bwt.2bit.64")
            if idx.exists() and not force:
                log_info("  [bwa-mem2] index cached — skipping  (--force to refresh)")
            else:
                fastas = _resolve_fastas(host_file, accessions, accessions_file,
                                         host_dir, rpt_dir, always)
                if not fastas:
                    log_error("  No host FASTAs resolved.")
                    raise FileNotFoundError("No host reference FASTAs found.")
                _build_index(fastas, combined, rpt_dir, force)
                _cleanup_ncbi_download(host_dir)
            progress.advance(task)
            log_ok("  [1/3] bwa-mem2 — index ready")

            progress.update(task, description="[2/3] bwa-mem2 — streaming alignment")
            stats = _run_bwa_pipeline(
                sample_id, r1, r2, combined, r1_out, r2_out, singleton_out,
                tmp_dir, log_f, cfg.threads,
            )
            progress.advance(task)
            log_ok("  [2/3] bwa-mem2 — complete")

            progress.update(task, description="[3/3] Level A  — contamination check")
            _level_a_check(r1_out, r2_out, rpt_dir, sample_id, cfg, active_warnings)
            progress.advance(task)
            log_ok("  [3/3] Level A  — complete")

        else:
            progress.update(task, description="[1/2] Kraken2  — classifying reads")
            report, k2_out = _classify_kraken2(
                sample_id, r1, r2, Path(db), tmp_dir, rpt_dir, log_f, cfg.threads,
                confidence=cfg.host_removal.kraken2_confidence,
                min_hit_groups=cfg.host_removal.kraken2_min_hit_groups,
            )
            progress.advance(task)
            log_ok("  [1/2] Kraken2  — complete")

            # Surface the full read-level taxonomic profile Kraken2 already
            # produced (read-only, never fatal): persists a composition table
            # and records the viral read fraction as a pre-assembly QC metric.
            composition = write_composition(report, rpt_dir, sample_id)

            if cfg.host_removal.kraken2_postfilter:
                r1_k2 = tmp_dir / f"{sample_id}_k2_R1.fastq.gz"
                r2_k2 = tmp_dir / f"{sample_id}_k2_R2.fastq.gz"
                progress.update(task, description="[2/3] seqtk    — extracting Kraken2 non-host reads")
                stats_k2 = _extract_phage_kraken2(
                    sample_id, r1, r2, r1_k2, r2_k2, report, k2_out, tmp_dir, log_f,
                )
                progress.advance(task)
                progress.update(task, description="[3/3] Level B  — bwa-mem2 post-filter + singletons")
                stats_bwa = _level_b_postfilter(
                    sample_id, r1_k2, r2_k2, r1_out, r2_out, singleton_out,
                    report, tmp_dir, host_dir, rpt_dir, log_f, cfg, force,
                )
                progress.advance(task)
                stats = {**stats_k2,
                         "reads_nonhost":     stats_bwa["reads_nonhost"],
                         "reads_singleton": stats_bwa["reads_singleton"],
                         "pct_nonhost":       stats_bwa["pct_nonhost"],
                         "pct_host":        stats_bwa["pct_host"],
                         "pct_singleton":   stats_bwa["pct_singleton"]}
            else:
                progress.update(task, description="[2/2] seqtk    — extracting non-host reads")
                stats = _extract_phage_kraken2(
                    sample_id, r1, r2, r1_out, r2_out, report, k2_out, tmp_dir, log_f,
                )
                progress.advance(task)
                log_ok("  [2/2] seqtk    — complete")

    shutil.rmtree(tmp_dir, ignore_errors=True)
    try:
        tmp_dir.parent.rmdir()
    except OSError:
        pass

    mode = "bwa-mem2" if use_bwa else "kraken2"
    # Resolved sample type (isolate vs metagenome). An explicit --mode wins;
    # otherwise infer it from the host-removal engine (bwa-mem2 ⇒ a purified
    # isolate with a known host; Kraken2 ⇒ an unknown-host metagenome). Recorded
    # so downstream modules (coverage validation, geNomad) treat the sample
    # consistently — e.g. a purified isolate with no host reference available can
    # still be run with --mode isolate and get full-strength coverage checks.
    sm = (sample_mode or "auto").lower()
    resolved_mode = sm if sm in ("isolate", "metagenome") else (
        "isolate" if use_bwa else "metagenome")
    stats["sample_mode"] = resolved_mode
    if composition is not None:
        stats["viral_read_fraction"] = f"{composition.viral_read_fraction:.4f}"
        stats["bacterial_read_pct"] = f"{composition.bacterial_pct:.2f}"
    _validate_output(r1_out, r2_out, singleton_out, stats, active_warnings)
    _save_tsv({**stats, "sample": sample_id, "mode": mode},
              rpt_dir / "host_removal_summary.tsv")
    _check_warnings(stats, mode, active_warnings)

    # Informational viral survey (read-only, never fatal): a second Kraken2 pass
    # with a viral-specific DB over the reads we just retained, to estimate how
    # much of the non-host fraction matches *known* viruses vs is unknown
    # (potential novel phage, recovered downstream by geNomad/CheckV).
    survey = None
    if cfg.host_removal.viral_survey:
        survey = _viral_survey(cfg, sample_id, r1_out, r2_out, rpt_dir, cfg.threads, log_f)
        if survey is not None:
            stats["viral_survey_total"]     = str(survey["total"])
            stats["viral_survey_known"]     = str(survey["classified"])
            stats["viral_survey_known_pct"] = f"{survey['pct_known']:.2f}"
            # Re-write the summary TSV so the headline survey metrics are captured.
            _save_tsv({**stats, "sample": sample_id, "mode": mode},
                      rpt_dir / "host_removal_summary.tsv")

    _print_completion_panel(sample_id, r1_out, r2_out, singleton_out,
                            rpt_dir, stats, mode, active_warnings)
    if survey is not None:
        _print_viral_survey_panel(sample_id, survey)
    return r1_out, r2_out, singleton_out

# ── samtools version check ────────────────────────────────────────────────────

def _check_samtools_version() -> None:
    try:
        r = subprocess.run(["samtools", "--version"],
                           capture_output=True, text=True, timeout=10)
        parts = r.stdout.strip().split("\n")[0].split()
        if len(parts) >= 2:
            ver_str = parts[1].split("-")[0]
            major, minor = (int(x) for x in ver_str.split(".")[:2])
            if (major, minor) < _SAMTOOLS_MIN_VERSION:
                log_warn(
                    f"  CRITICAL: samtools {ver_str} < 1.15. "
                    "Fix: mamba install -n phageflow 'samtools>=1.15'"
                )
    except Exception:
        log_warn("  Could not verify samtools version — ensure ≥1.15 is active.")

# ── Reference resolution ──────────────────────────────────────────────────────

def _resolve_fastas(
    host_file, accessions, accessions_file, host_dir, rpt_dir, always_include,
) -> List[Path]:
    fastas: List[Path] = []
    if host_file:
        p = Path(host_file)
        if p.is_dir():
            fastas = sorted(f for f in p.iterdir() if f.suffix.lower() in FASTA_EXTS)
            log_info(f"  Reference : folder  ({len(fastas)} FASTAs)")
        elif p.suffix.lower() in FASTA_EXTS:
            fastas = [p]
            log_info(f"  Reference : {p.name}  ({human_size(p)})")
        else:
            fastas = [Path(line.strip()) for line in open(p)
                      if line.strip() and not line.startswith("#")
                      and Path(line.strip()).suffix.lower() in FASTA_EXTS
                      and Path(line.strip()).exists()]
            log_info(f"  Reference : FASTA list  ({len(fastas)} files)")

    user_accs: List[str] = []
    if accessions:
        user_accs = accessions
    elif accessions_file and Path(accessions_file).exists():
        user_accs = [l.strip() for l in open(accessions_file)
                     if l.strip() and not l.startswith("#")]

    all_accs = list(dict.fromkeys(user_accs + always_include))
    if all_accs:
        log_info(f"  Accessions: {len(user_accs)} user + {len(always_include)} config "
                 f"= {len(all_accs)} total")
        fastas += _download_accessions(all_accs, host_dir, rpt_dir)
    return fastas

def _download_accessions(accs: List[str], host_dir: Path, rpt_dir: Path) -> List[Path]:
    require_tools("datasets")
    dl_dir   = host_dir / "ncbi_dataset"
    zip_out  = host_dir / "ncbi_download.zip"
    acc_file = host_dir / "accessions.txt"
    acc_file.write_text("\n".join(accs) + "\n")
    log_info(f"  Downloading : {', '.join(accs)}")
    try:
        run_silent(
            ["datasets", "download", "genome", "accession",
             "--inputfile", str(acc_file), "--include", "genome",
             "--filename", str(zip_out), "--no-progressbar"],
            log_file=rpt_dir / "ncbi_download.log",
        )
    except Exception as e:
        log_warn(f"  datasets warning: {e}")
    fastas: List[Path] = []
    if zip_out.exists():
        safe_extract_zip(zip_out, dl_dir)
        zip_out.unlink()
        fastas = sorted(dl_dir.rglob("*.fna"))
        log_ok(f"  datasets · downloaded {len(fastas)} genome(s)")
    return fastas

def _build_index(fastas: List[Path], combined: Path, rpt_dir: Path, force: bool) -> None:
    idx = Path(str(combined) + ".bwt.2bit.64")
    if idx.exists() and not force:
        log_info("  [bwa-mem2] index already exists — skipping")
        return
    log_info(f"  [bwa-mem2] building combined reference ({len(fastas)} genome(s))")
    with open(combined, "w") as out:
        for fna in fastas:
            n = 0
            with open(fna) as f:
                for line in f:
                    out.write(f">{fna.stem}_{line[1:]}" if line.startswith(">") else line)
                    n += line.startswith(">")
            log_info(f"    + {fna.name}  ({n} seq(s), {human_size(fna)})")
    run_silent(["bwa-mem2", "index", str(combined)], log_file=rpt_dir / "bwa_index.log")
    run_silent(["samtools", "faidx", str(combined)], log_file=rpt_dir / "bwa_index.log")
    log_ok("  [bwa-mem2] index ready")

def _cleanup_ncbi_download(host_dir: Path) -> None:
    """Remove raw NCBI download folder after combined FASTA is built."""
    ncbi_dir = host_dir / "ncbi_dataset"
    if ncbi_dir.exists():
        shutil.rmtree(ncbi_dir, ignore_errors=True)
        log_info("  [cleanup] ncbi_dataset/ removed — combined FASTA retained")

# ── bwa-mem2 streaming pipeline ───────────────────────────────────────────────

def _run_bwa_pipeline(
    sample_id, r1, r2, combined, r1_out, r2_out, singleton_out,
    tmp_dir, log_f, threads,
) -> dict:
    sort_prefix = tmp_dir / f"{sample_id}.sort"

    # Permissive alignment parameters for host removal sensitivity:
    # -A 1 -B 2 -O 2,2: lower mismatch/gap penalties capture divergent host strains
    # that default parameters would fail to map, preventing false non-host retention.
    # Schmieder & Edwards 2011 (Bioinformatics 27:863)
    cmd = (
        f"bwa-mem2 mem -t {threads} -A 1 -B 2 -O 2,2 -M {q(combined)} {q(r1)} {q(r2)} "
        f"| samtools view -@ {min(threads,8)} -bF 2304 -u "
        f"| samtools sort -@ {min(threads,8)} -n -u -T {q(sort_prefix)} - "
        f"| samtools fastq -@ {min(threads,4)} -N "
        f"  -f 4 -F 256 "
        f"  -1 {q(r1_out)} -2 {q(r2_out)} "
        f"  -s {q(singleton_out)} "
        f"  -0 /dev/null"
    )
    try:
        run_pipeline(cmd, log_file=log_f)
    except Exception:
        # Never leave truncated FASTQs behind: the next run would treat them
        # as finished outputs and skip the module.
        for p in (r1_out, r2_out, singleton_out):
            Path(p).unlink(missing_ok=True)
        raise

    n_in  = _count_reads_fastq(r1,           threads)
    n_out = _count_reads_fastq(r1_out,        threads)
    n_sin = _count_reads_fastq(singleton_out, threads)
    total = n_in * 2
    phage = n_out * 2 + n_sin
    host  = max(0, total - phage)

    pct_p = f"{phage / total * 100:.2f}%" if total else "N/A"
    pct_h = f"{host  / total * 100:.2f}%" if total else "N/A"
    pct_s = f"{n_sin / total * 100:.2f}%" if total else "N/A"

    if n_sin:
        log_ok(f"  [singletons] {n_sin:,} retained ({pct_s}) — pass to assembly --s1")

    return {
        "reads_in": str(total), "reads_nonhost": str(phage), "reads_singleton": str(n_sin),
        "pct_host": pct_h, "pct_nonhost": pct_p, "pct_singleton": pct_s,
    }

def _count_reads_fastq(path: Path, threads: int = 4) -> int:
    if not path.exists() or path.stat().st_size == 0:
        return 0
    try:
        decomp = f"pigz -dc -p {threads}" if shutil.which("pigz") else "gzip -dc"
        r = subprocess.run(["bash", "-o", "pipefail", "-c", f"{decomp} {q(path)} | wc -l"],
                           capture_output=True, text=True, timeout=600)
        return int(r.stdout.strip()) // 4
    except Exception:
        return 0

# ── Level A: post-extraction contamination check ──────────────────────────────

def _level_a_check(
    r1_phage, r2_phage, rpt_dir, sample_id, cfg, active_warnings,
) -> None:
    """Kraken2 contamination screen on a subsample of extracted non-host reads.

    Diagnostic only — no reads removed.
    Only runs when databases.kraken2 is configured.
    """
    k2_db = cfg.databases.kraken2
    if not k2_db or not k2_db.exists():
        log_info("  [Level A] Kraken2 DB not configured — contamination check skipped")
        return
    if not r1_phage.exists() or r1_phage.stat().st_size == 0:
        return

    warn_pct = cfg.host_removal.contamination_warn_pct
    sub_r1   = rpt_dir / f"{sample_id}_la_sub_R1.fq"
    sub_r2   = rpt_dir / f"{sample_id}_la_sub_R2.fq"
    k2_rep   = rpt_dir / f"{sample_id}_levelA_contamination.report"

    for src, dst in [(r1_phage, sub_r1), (r2_phage, sub_r2)]:
        try:
            subprocess.run(
                ["bash", "-c", f"seqtk sample -s42 {q(src)} {_LEVEL_A_SUBSAMPLE} > {q(dst)}"],
                capture_output=True, timeout=120,
            )
        except Exception:
            pass

    if not sub_r1.exists() or sub_r1.stat().st_size == 0:
        for p in (sub_r1, sub_r2): p.unlink(missing_ok=True)
        return

    try:
        subprocess.run(
            ["kraken2", "--db", str(k2_db), "--report", str(k2_rep),
             "--output", "/dev/null", "--paired",
             "--confidence", "0.3", "--minimum-hit-groups", "2",
             "--threads", str(min(cfg.threads, 8)),
             str(sub_r1), str(sub_r2)],
            capture_output=True, timeout=300,
        )
    except Exception as e:
        log_info(f"  [Level A] Kraken2 check failed: {e}")
    finally:
        for p in (sub_r1, sub_r2): p.unlink(missing_ok=True)

    if not k2_rep.exists():
        return

    bacteria_pct = 0.0
    top_contaminants: list[tuple[str, float]] = []
    in_bacteria = False
    bact_depth  = 0

    with open(k2_rep) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 6:
                continue
            try:
                pct      = float(parts[0])
                name_raw = parts[5]
                depth    = len(name_raw) - len(name_raw.lstrip())
                name     = name_raw.strip()
            except (ValueError, IndexError):
                continue
            rank = parts[3].strip()
            if name == "Bacteria":
                bacteria_pct = pct; in_bacteria = True; bact_depth = depth
                continue
            if in_bacteria:
                if depth <= bact_depth:
                    in_bacteria = False
                elif pct >= warn_pct and rank == "G":
                    top_contaminants.append((name, pct))

    if bacteria_pct > warn_pct:
        top_str = (" · ".join(f"{n} ({p:.1f}%)" for n, p in
                   sorted(top_contaminants, key=lambda x: -x[1])[:3])
                   or "none at genus level")
        msg = (
            f"Level A: {bacteria_pct:.1f}% bacterial in non-host reads "
            f"(threshold {warn_pct}%). Top: {top_str}. "
            "Consider re-running with --accessions including the contaminant."
        )
        log_warn(f"  {msg}")
        active_warnings.append(msg)
    else:
        log_ok(f"  [Level A] {bacteria_pct:.1f}% bacterial (threshold: {warn_pct}%) — OK")

# ── Level B: adaptive post-filter ────────────────────────────────────────────

def _level_b_postfilter(
    sample_id, r1_k2, r2_k2, r1_out, r2_out, singleton_out,
    k2_report, tmp_dir, host_dir, rpt_dir, log_f, cfg, force,
) -> dict:
    """bwa-mem2 post-filter after Kraken2 extraction (opt-in via kraken2_postfilter)."""
    min_pct = cfg.host_removal.postfilter_min_pct
    taxids  = _parse_contaminants_from_report(k2_report, min_pct)

    if not taxids:
        log_info(f"  [Level B] No bacterial species > {min_pct}% — using Kraken2 output directly")
        for src, dst in [(r1_k2, r1_out), (r2_k2, r2_out)]:
            if src.exists(): src.rename(dst)
        singleton_out.write_bytes(b"")
        n = _count_reads_fastq(r1_out, cfg.threads)
        return {"reads_nonhost": str(n * 2), "reads_singleton": "0",
                "pct_nonhost": "N/A", "pct_host": "0.00%", "pct_singleton": "0.00%"}

    pf_dir = host_dir / "postfilter"
    mkdirs(pf_dir)
    fastas = _download_by_taxids(taxids, pf_dir, rpt_dir)
    if not fastas:
        log_warn("  [Level B] No genomes downloaded — skipping bwa-mem2 post-filter")
        for src, dst in [(r1_k2, r1_out), (r2_k2, r2_out)]:
            if src.exists(): src.rename(dst)
        return {"reads_nonhost": str(_count_reads_fastq(r1_out, cfg.threads) * 2),
                "reads_singleton": "0", "pct_nonhost": "N/A",
                "pct_host": "N/A", "pct_singleton": "N/A"}

    combined_pf = pf_dir / "combined_postfilter.fasta"
    _build_index(fastas, combined_pf, rpt_dir, force)
    _cleanup_ncbi_download(pf_dir)
    log_info(f"  [Level B] bwa-mem2 post-filter vs {len(fastas)} genome(s) "
             f"({len(taxids)} bacterial taxon(s) > {min_pct}%)")

    stats = _run_bwa_pipeline(
        f"{sample_id}_pf", r1_k2, r2_k2, combined_pf,
        r1_out, r2_out, singleton_out, tmp_dir, log_f, cfg.threads,
    )
    for p in (r1_k2, r2_k2): p.unlink(missing_ok=True)

    n_sin = _count_reads_fastq(singleton_out, cfg.threads)
    if n_sin:
        log_ok(f"  [Level B] {n_sin:,} DTR/ITR singletons recovered from Kraken2 loss")
    return stats

def _parse_contaminants_from_report(report: Path, min_pct: float) -> list[int]:
    taxids: list[int] = []
    if not report.exists(): return taxids
    in_bacteria = False; bact_depth = 0
    with open(report) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 6: continue
            try:
                pct = float(parts[0]); taxid = int(parts[4].strip())
                rank = parts[3].strip()
                name_raw = parts[5]; depth = len(name_raw) - len(name_raw.lstrip())
                name = name_raw.strip()
            except (ValueError, IndexError): continue
            if name == "Bacteria":
                in_bacteria = True; bact_depth = depth; continue
            if in_bacteria:
                if depth <= bact_depth: break
                # Species rank only: `datasets download genome taxon <id>
                # --reference` on a genus/phylum taxid pulls many genomes.
                if rank == "S" and pct >= min_pct:
                    taxids.append(taxid)
    return taxids

def _download_by_taxids(taxids: list[int], dest_dir: Path, rpt_dir: Path) -> List[Path]:
    require_tools("datasets")
    fastas: List[Path] = []
    for taxid in taxids:
        zip_out = dest_dir / f"taxid_{taxid}.zip"
        dl_dir  = dest_dir / f"taxid_{taxid}"
        try:
            run_silent(
                ["datasets", "download", "genome", "taxon", str(taxid),
                 "--reference", "--include", "genome",
                 "--filename", str(zip_out), "--no-progressbar"],
                log_file=rpt_dir / "ncbi_download.log", check=False,
            )
            if zip_out.exists():
                safe_extract_zip(zip_out, dl_dir)
                zip_out.unlink()
                found = sorted(dl_dir.rglob("*.fna"))
                if found:
                    fastas.extend(found)
                    log_info(f"  [Level B] taxid {taxid}: {found[0].name}")
                else:
                    log_warn(f"  [Level B] taxid {taxid}: no genome in download")
        except Exception as e:
            log_warn(f"  [Level B] taxid {taxid}: {e}")
    return fastas

# ── Kraken2 pipeline ──────────────────────────────────────────────────────────

def _classify_kraken2(sample_id, r1, r2, db, tmp_dir, rpt_dir, log_f, threads,
                      confidence: float = 0.1, min_hit_groups: int = 2) -> tuple:
    report = rpt_dir / f"{sample_id}_k2.report"
    k2_out = tmp_dir  / f"{sample_id}_k2.tsv"
    run_silent([
        "kraken2", "--db", str(db), "--report", str(report),
        "--output", str(k2_out),
        "--unclassified-out", str(tmp_dir / f"{sample_id}_unclassified#.fastq"),
        "--paired",
        "--confidence", str(confidence),
        "--minimum-hit-groups", str(min_hit_groups),
        "--threads", str(threads), str(r1), str(r2),
    ], log_file=log_f)
    return report, k2_out

def _count_kraken2_reads(report: Path) -> tuple[int, int, int]:
    """Parse a Kraken2 report → ``(n_total, n_unclassified, n_viral)`` read-pair
    counts.

    ``n_total`` is ``unclassified + root-clade classified``. Deriving it this way
    (rather than only from the ``root`` row) keeps it correct when nothing is
    classified: a 100 %-unclassified sample has no ``root`` row, so the old
    ``root``-only logic left ``n_total = 0`` and the completion panel showed a
    misleading ``0 → N  non-host=N/A host=N/A``. With this, that sample reports
    ``N → N  non-host=100% host=0%`` — all read pairs retained as non-host, which
    the existing unclassified-fraction warning explains.
    """
    n_unclass = n_root = n_viral = 0
    if report.exists():
        with open(report) as f:
            for line in f:
                p = line.strip().split("\t")
                if len(p) < 6:
                    continue
                try:
                    count = int(p[1])
                except ValueError:
                    continue
                name = p[5].strip()
                if name == "unclassified":
                    n_unclass = count
                elif name == "root":
                    n_root = count
                elif name == "Viruses":
                    n_viral = count
    return n_unclass + n_root, n_unclass, n_viral


def _extract_phage_kraken2(sample_id, r1, r2, r1_out, r2_out,
                            report, k2_out, tmp_dir, log_f) -> dict:
    un_r1 = tmp_dir / f"{sample_id}_unclassified_1.fastq"
    un_r2 = tmp_dir / f"{sample_id}_unclassified_2.fastq"
    viral_ids = tmp_dir / f"{sample_id}_viral_ids.txt"

    viral_taxids  = _parse_viral_taxids(report)
    n_viral_reads = _extract_viral_ids(k2_out, viral_taxids, viral_ids)
    log_info(f"  Kraken2 : {len(viral_taxids)} viral taxid(s) | {n_viral_reads:,} viral reads")
    _merge_reads(un_r1, un_r2, r1, r2, r1_out, r2_out, viral_ids, n_viral_reads, log_f)

    n_total, n_unclass, n_viral = _count_kraken2_reads(report)

    for p in (k2_out, viral_ids, un_r1, un_r2):
        if p and Path(p).exists(): Path(p).unlink()

    n_kept = n_unclass + n_viral
    return {
        "reads_in": str(n_total), "reads_nonhost": str(n_kept), "reads_singleton": "0",
        "pct_host":  f"{(n_total - n_kept) / n_total * 100:.2f}%" if n_total else "N/A",
        "pct_nonhost": f"{n_kept / n_total * 100:.2f}%" if n_total else "N/A",
        "pct_singleton": "N/A", "k2_unclass": str(n_unclass), "k2_viral": str(n_viral),
    }

def _parse_viral_taxids(report: Path) -> set:
    taxids: set = set()
    if not report.exists(): return taxids
    in_viral = False; viral_depth: Optional[int] = None
    with open(report) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6: continue
            try:
                taxid = int(p[4].strip()); name_raw = p[5]
                depth = len(name_raw) - len(name_raw.lstrip()); name = name_raw.strip()
            except (ValueError, IndexError): continue
            if name == "Viruses" or taxid == TAXID_VIRUSES:
                in_viral = True; viral_depth = depth; taxids.add(taxid); continue
            if in_viral:
                if depth > viral_depth: taxids.add(taxid)
                else: in_viral = False; viral_depth = None
    return taxids

def _extract_viral_ids(k2_out: Path, viral_taxids: set, out_file: Path) -> int:
    n = 0
    if not k2_out.exists() or not viral_taxids: return n
    viral_taxids_str = {str(t) for t in viral_taxids}
    with (open(k2_out, "r", buffering=1 << 20) as f_in,
          open(out_file, "w", buffering=1 << 20) as f_out):
        for line in f_in:
            if not line.startswith("C\t"): continue
            parts = line.split("\t")
            if len(parts) >= 3 and parts[2].strip() in viral_taxids_str:
                f_out.write(parts[1] + "\n"); n += 1
    return n

def _merge_reads(un_r1, un_r2, src_r1, src_r2, r1_out, r2_out,
                 viral_ids, n_viral, log_f) -> None:
    has_pigz = bool(shutil.which("pigz"))
    zip_c    = "pigz -c" if has_pigz else "gzip -c"
    zip_pipe = "pigz"    if has_pigz else "gzip"
    has_viral = viral_ids.exists() and n_viral > 0
    cmds: list[str] = []
    for un, src, out in [(un_r1, src_r1, r1_out), (un_r2, src_r2, r2_out)]:
        if un.exists() and has_viral:
            cmds.append(
                f"{{ {zip_c} {q(un)} && seqtk subseq {q(src)} {q(viral_ids)} | {zip_pipe}; }} > {q(out)}"
            )
        elif un.exists():
            cmds.append(f"{zip_c} {q(un)} > {q(out)}")
        elif has_viral:
            cmds.append(f"seqtk subseq {q(src)} {q(viral_ids)} | {zip_pipe} > {q(out)}")
    if cmds:
        # Run R1/R2 in parallel and fail if either job fails.
        script = " ".join(f"( {c} ) & p{i}=$!;" for i, c in enumerate(cmds))
        script += " " + " && ".join(f"wait $p{i}" for i in range(len(cmds)))
        run_pipeline(script, log_file=log_f)

# ── Viral survey (informational second Kraken2 pass) ───────────────────────────

_VIRAL_SURVEY_TOP        = 8     # top species shown in the panel / TSV
_VIRAL_SURVEY_CONFIDENCE = 0.1   # lenient: a sensitivity-oriented survey, not a filter


def _viral_survey(cfg, sample_id, r1_out, r2_out, rpt_dir, threads, log_f):
    """Classify the retained (non-host) reads against a viral-specific Kraken2 DB.

    Purely informational: it never filters, drops or rewrites reads. Returns a
    summary dict ``{total, classified, unclassified, pct_known, top, db}`` (``top``
    = list of ``(name, pct, clade_reads)`` species tuples), or ``None`` when the
    survey cannot run (viral DB not configured, kraken2 unavailable, empty input).
    Any failure degrades to ``None`` with an info line — it is never fatal.
    """
    db = cfg.databases.kraken2_viral
    if not db or not Path(db).exists():
        log_info("  [viral-survey] skipped — no viral Kraken2 DB configured "
                 "(databases.kraken2_viral). Run: phageflow download-databases "
                 "--kraken2-viral")
        return None
    if not shutil.which("kraken2"):
        log_info("  [viral-survey] skipped — kraken2 not available")
        return None
    for p in (r1_out, r2_out):
        if not Path(p).exists() or Path(p).stat().st_size == 0:
            log_info("  [viral-survey] skipped — no retained reads to survey")
            return None

    report = rpt_dir / f"{sample_id}_viral_survey.report"
    try:
        run_silent([
            "kraken2", "--db", str(db), "--report", str(report),
            "--output", "/dev/null", "--gzip-compressed", "--paired",
            "--confidence", str(_VIRAL_SURVEY_CONFIDENCE),
            "--threads", str(threads), str(r1_out), str(r2_out),
        ], log_file=log_f)
    except Exception as e:  # noqa: BLE001 — informational step, never fatal
        log_warn(f"  [viral-survey] skipped — kraken2 failed: {e}")
        return None

    survey = _parse_viral_survey_report(report)
    if survey is None:
        log_info("  [viral-survey] skipped — empty or unreadable report")
        return None
    survey["db"] = Path(str(db)).name
    _write_viral_survey_tsv(rpt_dir / f"{sample_id}_viral_survey.tsv", survey)
    return survey


def _parse_viral_survey_report(report: Path):
    """Parse a viral-DB Kraken2 report → survey summary dict (or ``None``).

    In a viral-only DB every classified read is a known virus, so
    ``classified`` = the ``root`` clade count and ``unclassified`` = the
    ``unclassified`` row. Species-rank rows feed the ``top`` list.
    """
    if not report.exists():
        return None
    n_unclass = n_root = 0
    species: list[tuple[str, float, int]] = []
    with open(report) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            try:
                pct   = float(p[0])
                clade = int(p[1])
                rank  = p[3].strip()
            except ValueError:
                continue
            name = p[5].strip()
            if name == "unclassified":
                n_unclass = clade
            elif name == "root":
                n_root = clade
            elif rank == "S" and clade > 0:
                species.append((name, pct, clade))
    total = n_unclass + n_root
    if total == 0:
        return None
    species.sort(key=lambda t: t[2], reverse=True)
    return {
        "total":        total,
        "classified":   n_root,
        "unclassified": n_unclass,
        "pct_known":    n_root / total * 100.0,
        "top":          species[:_VIRAL_SURVEY_TOP],
    }


def _write_viral_survey_tsv(path: Path, survey: dict) -> None:
    with open(path, "w") as f:
        f.write("# Viral survey (informational): reads retained after host "
                "removal, classified against a viral-specific Kraken2 DB "
                f"({survey.get('db', '?')}).\n")
        f.write("# A low known-viral fraction is expected — novel phages do not "
                "match reference viruses and are recovered downstream by "
                "geNomad/CheckV.\n")
        f.write("metric\tvalue\tpct\n")
        f.write(f"total_pairs\t{survey['total']}\t100.00\n")
        f.write(f"known_viral\t{survey['classified']}\t{survey['pct_known']:.2f}\n")
        unk_pct = survey['unclassified'] / survey['total'] * 100.0
        f.write(f"unknown\t{survey['unclassified']}\t{unk_pct:.2f}\n")
        f.write("\n")
        f.write("rank\tspecies\tclade_pairs\tpct\n")
        for name, pct, clade in survey["top"]:
            f.write(f"S\t{name}\t{clade}\t{pct:.2f}\n")


def _print_viral_survey_panel(sample_id, survey: dict) -> None:
    pct = survey["pct_known"]
    colour = "green" if pct >= 10 else ("yellow" if pct >= 1 else "dim")
    lines = [
        "[bold]Known-virus content of retained reads[/bold]  [dim](informational)[/dim]",
        f"  [cyan]Pairs surveyed :[/cyan] {survey['total']:,}",
        f"  [cyan]Known viral    :[/cyan] [{colour}]{survey['classified']:,} "
        f"({pct:.2f}%)[/{colour}]",
        f"  [cyan]Unknown        :[/cyan] {survey['unclassified']:,} "
        f"({100 - pct:.2f}%)  [dim]→ potential novel phage (geNomad/CheckV)[/dim]",
    ]
    if survey["top"]:
        lines.append("")
        lines.append("[bold]Top known viral species[/bold]")
        for name, tpct, clade in survey["top"]:
            lines.append(f"  [dim]{tpct:5.2f}%[/dim]  {name}  [dim]({clade:,} pairs)[/dim]")
    lines += [
        "",
        "[dim]A low known-viral % is normal for novel-phage libraries; it does "
        "not mean few phages.[/dim]",
    ]
    console.print(Panel("\n".join(lines),
                        title=f"[bold magenta]Viral survey — {sample_id}[/bold magenta]",
                        border_style="magenta", padding=(0, 2)))


# ── Validation & warnings ─────────────────────────────────────────────────────

def _validate_output(r1_out, r2_out, singleton_out, stats, active_warnings) -> None:
    for label, path in [("R1", r1_out), ("R2", r2_out)]:
        if not path.exists() or path.stat().st_size == 0:
            msg = f"{label} output missing or empty: {path}"
            log_warn(f"  [validate] {msg}"); active_warnings.append(msg)
    try:
        n = int(stats.get("reads_nonhost", 0))
        if n < _MIN_READS:
            msg = (f"Only {n:,} non-host reads retained — < {_MIN_READS:,} "
                   "may be insufficient for assembly of large viral genomes (>100 kb at 50×).")
            log_warn(f"  [validate] {msg}"); active_warnings.append(msg)
        else:
            log_ok(f"  [validate] {n:,} non-host reads retained — OK")
    except (ValueError, TypeError): pass

def _check_warnings(stats, mode, active_warnings) -> None:
    try:
        ph = float(stats.get("pct_nonhost", "0").rstrip("%"))
        if ph < _NONHOST_CRITICAL:
            msg = (
                f"CRITICAL: only {stats.get('pct_nonhost')} of reads passed host removal "
                f"(threshold {_NONHOST_CRITICAL}%). Possible reference genome mismatch "
                "or near-complete host contamination. Verify --accessions or --host-file."
            )
            log_warn(f"  {msg}"); active_warnings.append(msg)
        elif ph < _NONHOST_WARN:
            msg = (
                f"Low non-host fraction: {stats.get('pct_nonhost')} "
                f"(threshold {_NONHOST_WARN}%). "
                "Check that the host reference matches the propagation strain."
            )
            log_warn(f"  {msg}"); active_warnings.append(msg)
    except (ValueError, AttributeError): pass
    if mode == "kraken2":
        try:
            n_t = int(stats.get("reads_in", 0)); n_u = int(stats.get("k2_unclass", 0))
            if n_t and n_u / n_t > _K2_UNCLASS_WARN:
                msg = (
                    f"> {_K2_UNCLASS_WARN * 100:.0f}% reads unclassified by Kraken2 — "
                    "host genome may not be in the database. "
                    "Consider bwa-mem2 mode with --accessions for accurate host removal."
                )
                log_warn(f"  [Kraken2] {msg}"); active_warnings.append(msg)
        except (ValueError, TypeError): pass

# ── Completion panel ──────────────────────────────────────────────────────────

def _print_completion_panel(
    sample_id, r1_out, r2_out, singleton_out, rpt_dir, stats, mode, active_warnings,
) -> None:
    def _c(val, good, warn):
        try:
            v = float(str(val).rstrip("%"))
            if v >= good: return f"[bold green]{val}[/bold green]"
            if v >= warn: return f"[bold yellow]{val}[/bold yellow]"
            return f"[bold red]{val}[/bold red]"
        except (ValueError, TypeError): return str(val)

    def _f(val):
        s = str(val)
        if s in ("N/A", "", "None"):
            return "[dim]N/A[/dim]"
        try:
            return f"{int(s):,}"
        except ValueError:
            return s

    n_in  = _f(stats.get("reads_in",        "N/A"))
    n_out = _f(stats.get("reads_nonhost",      "N/A"))
    n_sin = _f(stats.get("reads_singleton",  "0"))
    ph    = stats.get("pct_nonhost", "N/A")
    ho    = stats.get("pct_host",  "N/A")
    unit  = "read pairs" if mode == "kraken2" else "reads"

    lines = [
        "[bold]Key metrics[/bold]",
        f"  [cyan]{unit.capitalize():12s}:[/cyan] {n_in} → {n_out}"
        f"  non-host={_c(ph, _NONHOST_GOOD, _NONHOST_WARN)}  host={_f(ho)}",
        f"  [cyan]Singletons  :[/cyan] {n_sin} retained  [dim](pass to assembly --s1)[/dim]",
        f"  [cyan]Mode        :[/cyan] {mode}",
    ]
    if mode == "kraken2":
        lines.append(f"  [dim]Kraken2: unclassified={_f(stats.get('k2_unclass','N/A'))}"
                     f"  viral={_f(stats.get('k2_viral','N/A'))}[/dim]")
    lines += [
        "", "[bold]Output files[/bold]",
        f"  Non-host R1 : {r1_out}",
        f"  Non-host R2 : {r2_out}",
        f"  Singletons : {singleton_out}",
        f"  Summary    : {rpt_dir / 'host_removal_summary.tsv'}",
    ]
    if active_warnings:
        lines += ["", "[bold yellow]Warnings[/bold yellow]"]
        lines += [f"  [yellow]⚠ {w}[/yellow]" for w in active_warnings]

    console.print(Panel("\n".join(lines),
                        title=f"[bold cyan]Host removal complete — {sample_id}[/bold cyan]",
                        border_style="cyan", padding=(0, 2)))

# ── TSV summary ───────────────────────────────────────────────────────────────

_TSV_HEADERS = [
    "sample", "mode", "sample_mode", "reads_in", "reads_nonhost", "reads_singleton",
    "pct_host", "pct_nonhost", "pct_singleton", "k2_unclass", "k2_viral",
    "viral_survey_total", "viral_survey_known", "viral_survey_known_pct",
]

def _save_tsv(row: dict, path: Path) -> None:
    rows: dict[str, dict] = {}
    if path.exists():
        with open(path) as f:
            old_hdrs = f.readline().rstrip("\n").split("\t")
            for line in f:
                cols = line.rstrip("\n").split("\t")
                if cols and cols[0]: rows[cols[0]] = dict(zip(old_hdrs, cols))
    rows[row["sample"]] = {h: str(row.get(h, "")) for h in _TSV_HEADERS}
    with open(path, "w") as f:
        f.write("\t".join(_TSV_HEADERS) + "\n")
        for r in rows.values():
            f.write("\t".join(r.get(h, "") for h in _TSV_HEADERS) + "\n")
