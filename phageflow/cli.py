"""PhageFlow command-line interface."""

from __future__ import annotations
import importlib
import multiprocessing
import re
import subprocess
import sys
from pathlib import Path
from typing import Optional

import click

from phageflow import __version__
from phageflow.utils.config import load_config, _default_threads
from phageflow.utils.logger import (
    log_info, log_ok, log_warn, log_error, log_step,
)

CONTEXT_SETTINGS = dict(help_option_names=["-h", "--help"])

_AUTO_THREADS = _default_threads()

# ---------------------------------------------------------------------------
# Sample-ID inference
# ---------------------------------------------------------------------------

# Suffixes stripped from R1 filenames to produce a clean sample ID.
# Applied in order; first match wins.
# Suffixes to strip when inferring sample_id from assembly/viral FASTA filenames.
# Order matters: longer/more-specific patterns first.
_FASTA_STEM_PATTERNS = [
    r"_contigs\.fasta$",   # assembly output:  SRR22410879_contigs.fasta
    r"_contigs\.fa$",
    r"_virus\.fna$",       # viral_id output:  SRR22410879_contigs.fasta_virus.fna
    r"_virus\.fasta$",
    r"_contigs\.fasta_virus\.fna$",  # full suffix
    r"\.fasta$",
    r"\.fna$",
    r"\.fa$",
]

_R1_PATTERNS = [
    r"[._\-]R1_001$",   # Illumina NextSeq:  sample_R1_001.fastq.gz
    r"[._\-]R1$",       # Standard:          sample_R1.fastq.gz
    r"[._\-]1_001$",    # Alternative:       sample_1_001.fastq.gz
    r"[._\-]1$",        # Short form:        sample_1.fastq.gz
    r"_read1$",         # Verbose:           sample_read1.fastq.gz
]

# FASTQ extensions to strip before applying R1 patterns.
_FASTQ_EXTS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")


def _infer_sample_id(r1: str | Path) -> str:
    """Derive a sample ID from the R1 filename.

    Examples
    --------
    sampleA_R1_001.fastq.gz  →  sampleA
    sampleA_R1.fastq.gz      →  sampleA
    sampleA_1.fastq.gz       →  sampleA
    sampleA_1.fq.gz          →  sampleA

    Falls back to the full filename stem (minus extension) if no pattern
    matches — never crashes.
    """
    name = Path(r1).name.lower()
    stem = Path(r1).name

    # Strip FASTQ extension (case-insensitive)
    for ext in _FASTQ_EXTS:
        if name.endswith(ext):
            stem = stem[: -len(ext)]
            break

    # Strip R1 suffix
    for pattern in _R1_PATTERNS:
        new = re.sub(pattern, "", stem, flags=re.IGNORECASE)
        if new != stem:
            return new.strip("._-") or stem

    # No pattern matched — return stem as-is
    return stem


def _infer_sample_id_from_fasta(fasta: str | Path) -> str:
    """Derive a sample ID from a FASTA filename (contigs or virus).

    Examples
    --------
    SRR22410879_contigs.fasta           →  SRR22410879
    SRR22410879_contigs.fasta_virus.fna →  SRR22410879
    SRR22410879_virus.fna               →  SRR22410879
    uce01_contigs.fasta_virus.fna       →  uce01
    sample_contigs.fa                   →  sample

    Applies patterns iteratively to handle compound suffixes like
    _contigs.fasta_virus.fna (geNomad output naming convention).
    """
    name = Path(fasta).name
    # Apply patterns iteratively until no more matches
    changed = True
    while changed:
        changed = False
        for pattern in _FASTA_STEM_PATTERNS:
            new_name = re.sub(pattern, "", name, flags=re.IGNORECASE)
            if new_name != name:
                name = new_name.strip("._-") or name
                changed = True
                break
    return name or Path(fasta).stem


def _find_read_pairs(raw_dir: Path) -> list[tuple[Path, Path]]:
    """Scan *raw_dir* for paired FASTQ files.

    Matching strategy (in priority order):
      1. Files containing ``_R1`` / ``_R2`` (Illumina standard)
      2. Files ending in ``_1`` / ``_2`` (alternative convention)

    Returns a sorted list of ``(r1, r2)`` tuples.  Warns about R1 files
    without a matching R2 but never crashes.
    """
    pairs: list[tuple[Path, Path]] = []

    # Collect all FASTQ files
    fastqs = sorted(
        f for f in raw_dir.iterdir()
        if f.is_file() and any(
            f.name.lower().endswith(ext) for ext in _FASTQ_EXTS
        )
    )

    for f in fastqs:
        r2_name = _r2_name_for(f.name)
        if r2_name is None:
            continue  # not an R1 file
        r2 = raw_dir / r2_name
        if r2.exists():
            pairs.append((f, r2))
        else:
            log_warn(f"  R1 found but no matching R2: {f.name}")

    return pairs


# R1 mate tokens, most specific first.  Each must be delimited on the left by
# a separator and on the right by a separator or the FASTQ extension, so that
# accessions such as ``SRR1234`` or sample names like ``lib10`` never match.
_R1_TOKEN_PATTERNS = [
    (r"([._\-])R1([._\-])", r"\g<1>R2\g<2>"),
    (r"([._\-])r1([._\-])", r"\g<1>r2\g<2>"),
    (r"([._\-])read1([._\-])", r"\g<1>read2\g<2>"),
    (r"([._\-])1([._\-])", r"\g<1>2\g<2>"),
]


def _r2_name_for(r1_name: str) -> Optional[str]:
    """Return the expected R2 filename for an R1 filename, or None.

    Only the *last* mate token before the extension is replaced, so names
    like ``SRR1234_R1.fastq.gz`` → ``SRR1234_R2.fastq.gz`` (the ``R1`` inside
    the accession is left untouched) and ``S1_L001_R1_001.fastq.gz`` →
    ``S1_L001_R2_001.fastq.gz``.
    """
    lower = r1_name.lower()
    ext = next((e for e in _FASTQ_EXTS if lower.endswith(e)), None)
    if ext is None:
        return None
    stem = r1_name[: -len(ext)]
    # Append a sentinel separator so tokens at the end of the stem match.
    probe = stem + "."
    if re.search(r"[._\-](R2|r2|read2)[._\-]", probe):
        return None  # an R2 file
    for pattern, repl in _R1_TOKEN_PATTERNS:
        matches = list(re.finditer(pattern, probe))
        if matches:
            m = matches[-1]
            new = probe[: m.start()] + m.expand(repl) + probe[m.end():]
            return new[:-1] + r1_name[len(stem):]
    return None


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _load(
    config:      str,
    workdir:     Optional[str] = None,
    output_dir:  Optional[str] = None,
    reports_dir: Optional[str] = None,
    threads:     Optional[int] = None,
    project:     Optional[str] = None,
) -> object:
    """Load config.yaml and apply CLI overrides."""

    if output_dir is None:
        if project:
            # A project created with `phageflow init` already has
            # results/ and reports/ sub-directories — use them.
            output_dir = str(Path(project))
        else:
            log_error("--output-dir is required (or use --project). Provide -o /path/to/output")
            sys.exit(1)

    if project:
        p = Path(project)
        config  = str(p / "config" / "config.yaml")
        workdir = str(p)
    cfg_path = Path(config)
    _using_bundled = False
    if not cfg_path.exists():
        # Config resolution hierarchy: CLI > project > user > bundled
        from phageflow.utils.config import _find_user_config
        user_cfg = _find_user_config()
        if user_cfg is not None:
            cfg_path = user_cfg
            log_info(f"  Using user config: {user_cfg}")
        else:
            from importlib.resources import files as _res_files
            _default = Path(str(_res_files("phageflow.config").joinpath("default_config.yaml")))
            if _default.exists():
                cfg_path = _default
                _using_bundled = True
            else:
                log_error(f"Config file not found: {cfg_path}")
                sys.exit(1)

    if workdir:
        wd = Path(workdir)
    elif project:
        wd = Path(project)
    elif _using_bundled or cfg_path == _user_cfg_path():
        wd = Path(".").resolve()
    else:
        wd = cfg_path.parent.parent
    cfg = load_config(cfg_path, workdir=wd, is_bundled=_using_bundled)

    if output_dir:
        base = Path(output_dir)
        # Robustness: if the user points --output-dir straight at a layout
        # sub-folder (``.../work``, ``.../results`` or ``.../reports``), treat
        # its parent as the base so we never double-nest (``work/work``).
        if base.name in ("work", "results", "reports"):
            base = base.parent
        cfg.set_output_dir(base / "work")
        if not reports_dir:
            cfg.set_reports_dir(base / "reports")

    if reports_dir:
        cfg.set_reports_dir(Path(reports_dir))

    if threads:
        cfg.threads = threads

    _log_threads(cfg)
    return cfg


def _user_cfg_path() -> Path:
    return Path.home() / ".config" / "phageflow" / "config.yaml"


def _log_threads(cfg) -> None:
    total = multiprocessing.cpu_count()
    if cfg.threads == _AUTO_THREADS:
        log_info(
            f"  Threads : {cfg.threads}/{total} logical CPUs "
            f"(auto 90% — override with -t N)"
        )
    else:
        log_info(f"  Threads : {cfg.threads}/{total} logical CPUs (manual override)")


# ---------------------------------------------------------------------------
# Shared option decorators
# ---------------------------------------------------------------------------

def common_options(f):
    """Options shared by every pipeline command."""
    f = click.option(
        "--project", default=None, type=click.Path(),
        help="Project directory (from phageflow init). Overrides --config and --workdir.",
    )(f)
    f = click.option(
        "-c", "--config",
        default="config/config.yaml", show_default=True,
        help="Path to config.yaml.",
    )(f)
    f = click.option(
        "-w", "--workdir", default=None,
        help="Pipeline working directory (must contain config/ and databases/).",
    )(f)
    f = click.option(
        "-o", "--output-dir", "output_dir",
        default=None,
        type=click.Path(),
        help=(
            "Base output directory.  work/, reports/ and final/ are created inside it.  "
            "Required unless --project is given (then defaults to the project dir)."
        ),
    )(f)
    f = click.option(
        "--reports-dir", default=None, type=click.Path(),
        help="Override the reports directory independently of -o.",
    )(f)
    f = click.option(
        "-t", "--threads", default=None, type=int,
        help=(
            f"CPU threads  [default: auto {_AUTO_THREADS} = 90% of "
            f"{multiprocessing.cpu_count()} logical CPUs]."
        ),
    )(f)
    f = click.option(
        "--force", is_flag=True, default=False,
        help="Force re-run even if outputs already exist.",
    )(f)
    return f


def reads_options(f):
    """R1 / R2 / optional sample-id for modules that process paired reads."""
    f = click.option(
        "--sample-id", default=None,
        help=(
            "Sample identifier used for all output filenames.  "
            "Inferred from --r1 filename when omitted "
            "(e.g. sampleA_R1.fastq.gz → sampleA)."
        ),
    )(f)
    f = click.option(
        "--r1", "r1_path", required=True, type=click.Path(exists=True),
        help="R1 reads (FASTQ or FASTQ.gz).",
    )(f)
    f = click.option(
        "--r2", "r2_path", required=True, type=click.Path(exists=True),
        help="R2 reads (FASTQ or FASTQ.gz).",
    )(f)
    return f


def _resolve_sample_id(sample_id: Optional[str], r1_path: str) -> str:
    """Return *sample_id* if given, otherwise infer it from *r1_path*."""
    if sample_id:
        return sample_id
    inferred = _infer_sample_id(r1_path)
    log_info(f"  sample-id : {inferred}  (inferred from {Path(r1_path).name})")
    return inferred


# ---------------------------------------------------------------------------
# CLI group
# ---------------------------------------------------------------------------

@click.group(context_settings=CONTEXT_SETTINGS)
@click.version_option(__version__, "-v", "--version", prog_name="PhageFlow")
@click.option("-q", "--quiet", is_flag=True, default=False,
              help="Quiet console: only warnings and errors.")
@click.option("--verbose", is_flag=True, default=False,
              help="Verbose console: include per-item detail lines.")
def cli(quiet, verbose):
    """
    PhageFlow — bacteriophage genomics pipeline.

    \b
    Run modules in order for each sample:
      qc              Quality control and trimming (fastp + FastQC + MultiQC)
      host-removal    Remove host reads (bwa-mem2 or Kraken2)
      assembly        De novo assembly (SPAdes + MEGAHIT + cd-hit-est)
      coverage        Per-contig coverage profiling (CoverM)
      viral-id        Viral identification (geNomad)
      quality         Genome quality and selection (CheckV)
      annotate        Functional annotation (Pharokka)
      resistance      AMR / virulence / anti-CRISPR / defense screening
      lifestyle       Lytic vs temperate prediction (PhaStyle + integrase)
      taxonomy        ICTV genus/species classification (taxmyPHAGE)
      counterdefense  Anti-defense arsenal prediction (dbAPIS)
      rbp             Receptor-binding proteins & depolymerases
      therapeutic     Genome synthesis — recovery class + feature report
      compare         Inter-candidate comparative genomics (cocktail design)

    \b
    Or run everything at once:
      run             Execute all modules for samples in a directory

    \b
      config              Copy default config.yaml template
      init                Initialise a new project directory
      status              Show per-sample / per-module progress
      provenance          Record tool + database versions (reproducibility)
      download-databases  Download reference databases
    """
    from phageflow.utils.logger import set_verbosity, VERBOSITY_QUIET, \
        VERBOSITY_VERBOSE, VERBOSITY_NORMAL
    if quiet:
        set_verbosity(VERBOSITY_QUIET)
    elif verbose:
        set_verbosity(VERBOSITY_VERBOSE)
    else:
        set_verbosity(VERBOSITY_NORMAL)


# ---------------------------------------------------------------------------
# qc
# ---------------------------------------------------------------------------

@cli.command("qc")
@common_options
@reads_options
def cmd_qc(config, workdir, output_dir, reports_dir, threads, force, project,
           sample_id, r1_path, r2_path):
    """Quality control and trimming for a single sample.

    \b
    --sample-id is optional — derived from the R1 filename when omitted.

    \b
    Example (explicit):
      phageflow qc --r1 raw/sampleA_R1.fastq.gz --r2 raw/sampleA_R2.fastq.gz

    Example (explicit sample-id):
      phageflow qc --sample-id sampleA \\
        --r1 raw/sampleA_R1.fastq.gz --r2 raw/sampleA_R2.fastq.gz
    """
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    sid = _resolve_sample_id(sample_id, r1_path)
    from phageflow.modules.qc import run
    run(cfg, sample_id=sid, r1=Path(r1_path), r2=Path(r2_path), force=force)


# ---------------------------------------------------------------------------
# host-removal
# ---------------------------------------------------------------------------

@cli.command("host-removal")
@common_options
@reads_options
@click.option(
    "--host-file", default=None, type=click.Path(),
    help="Local host reference: FASTA file, folder of FASTAs, or text file of paths.",
)
@click.option(
    "--accessions", default=None,
    help="Comma-separated NCBI accessions to download (GCF/GCA).",
)
@click.option(
    "--accessions-file", default=None, type=click.Path(),
    help="Text file with one GCF/GCA accession per line.",
)
@click.option(
    "--kraken-db", default=None, type=click.Path(),
    help="Kraken2 database (used when no reference is provided).",
)
def cmd_host_removal(config, workdir, output_dir, reports_dir, threads, force, project,
                     sample_id, r1_path, r2_path,
                     host_file, accessions, accessions_file, kraken_db):
    """Remove host reads for a single sample.

    \b
    --sample-id is optional — derived from the R1 filename when omitted.

    \b
    Example:
      phageflow host-removal \\
        --r1 results/01_qc/sampleA_R1.fastq.gz \\
        --r2 results/01_qc/sampleA_R2.fastq.gz \\
        --accessions GCF_000005845.2
    """
    cfg  = _load(config, workdir, output_dir, reports_dir, threads, project)
    sid  = _resolve_sample_id(sample_id, r1_path)
    accs = [a.strip() for a in accessions.split(",")] if accessions else None
    from phageflow.modules.host_removal import run
    run(
        cfg, sample_id=sid,
        r1=Path(r1_path), r2=Path(r2_path),
        force=force,
        host_file=Path(host_file)             if host_file          else None,
        accessions=accs,
        accessions_file=Path(accessions_file) if accessions_file    else None,
        kraken_db=Path(kraken_db)             if kraken_db          else None,
    )


# ---------------------------------------------------------------------------
# assembly
# ---------------------------------------------------------------------------

@cli.command("assembly")
@common_options
@reads_options
@click.option(
    "--s1", "s1_path", default=None, type=click.Path(),
    help="Singleton reads from host-removal step (improves DTR/ITR coverage).",
)
def cmd_assembly(config, workdir, output_dir, reports_dir, threads, force, project,
                 sample_id, r1_path, r2_path, s1_path):
    """De novo assembly for a single sample.

    \b
    --sample-id is optional — derived from the R1 filename when omitted.
    """
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    sid = _resolve_sample_id(sample_id, r1_path)
    from phageflow.modules.assembly import run
    run(cfg, sample_id=sid,
        r1=Path(r1_path), r2=Path(r2_path),
        s1=Path(s1_path) if s1_path else None,
        force=force)


# ---------------------------------------------------------------------------
# viral-id
# ---------------------------------------------------------------------------

@cli.command("viral-id")
@common_options
@click.option("--sample-id", default=None,
              help="Sample identifier (derived from --contigs filename when omitted).")
@click.option(
    "--contigs", required=True, type=click.Path(exists=True),
    help="NR contigs FASTA (output of assembly step).",
)
def cmd_viral_id(config, workdir, output_dir, reports_dir, threads, force, project,
                 sample_id, contigs):
    """Viral identification with geNomad."""
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    sid = sample_id or _infer_sample_id_from_fasta(contigs)
    if not sample_id:
        log_info(f"  sample-id : {sid}  (inferred from {Path(contigs).name})")
    from phageflow.modules.viral_id import run
    run(cfg, sample_id=sid, contigs=Path(contigs), force=force)


# ---------------------------------------------------------------------------
# coverage
# ---------------------------------------------------------------------------
@cli.command("coverage")
@common_options
@click.option("--sample-id", default=None,
              help="Sample identifier (derived from R1 filename when omitted).")
@click.option("--r1", "r1_path", required=True, type=click.Path(exists=True),
              help="R1 FASTQ (post-host-removal).")
@click.option("--r2", "r2_path", required=True, type=click.Path(exists=True),
              help="R2 FASTQ (post-host-removal).")
@click.option("--contigs", required=True, type=click.Path(exists=True),
              help="NR contigs FASTA (output of assembly step).")
def cmd_coverage(config, workdir, output_dir, reports_dir, threads, force, project,
                 sample_id, r1_path, r2_path, contigs):
    """Pre-assembly coverage profiling (CoverM)."""
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    sid = _resolve_sample_id(sample_id, r1_path)
    from phageflow.modules.coverage import run
    run(cfg, sample_id=sid, r1=Path(r1_path), r2=Path(r2_path),
        contigs=Path(contigs), force=force)
# ---------------------------------------------------------------------------
# rescue-signals
# ---------------------------------------------------------------------------
@cli.command("rescue-signals")
@common_options
@click.option("--sample-id", default=None,
              help="Sample identifier (derived from --contigs filename when omitted).")
@click.option("--contigs", default=None, type=click.Path(exists=True),
              help="Contigs FASTA (default: work/03_assembly/{sample}_contigs.fasta).")
@click.option("--gfa", default=None, type=click.Path(exists=True),
              help="SPAdes assembly_graph.gfa (default: the sample's SPAdes graph). "
                   "Absent → graph-topology signal skipped.")
@click.option("--coverage", "coverage_tsv", default=None, type=click.Path(exists=True),
              help="Module 04 CoverM TSV (default: the sample's coverage TSV). "
                   "Absent → coverage-uniformity signal skipped.")
@click.option("--bam", default=None, type=click.Path(exists=True),
              help="Sorted BAM of reads vs contigs (default: the sample's "
                   "persisted Module 04 BAM). Absent → read-level signals "
                   "(termini pileup, paired-end linkage) skipped.")
@click.option("--min-len", default=1, show_default=True, type=int,
              help="Skip contigs shorter than this (bp).")
def cmd_rescue_signals(config, workdir, output_dir, reports_dir, threads, force, project,
                       sample_id, contigs, gfa, coverage_tsv, bam, min_len):
    """Measure orthogonal genome-rescue signals (DTR/ITR, GC-skew, graph, CV, termini)."""
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    if not sample_id and not contigs:
        raise click.UsageError("Provide --sample-id (to resolve standard paths) or --contigs.")
    sid = sample_id or _infer_sample_id_from_fasta(contigs)
    if not sample_id:
        log_info(f"  sample-id : {sid}  (inferred from {Path(contigs).name})")
    from phageflow.modules.rescue_signals import run
    run(
        cfg, sample_id=sid,
        contigs=Path(contigs) if contigs else None,
        gfa=Path(gfa) if gfa else None,
        coverage=Path(coverage_tsv) if coverage_tsv else None,
        bam=Path(bam) if bam else None,
        min_len=min_len,
        force=force,
    )
# ---------------------------------------------------------------------------
# bench (rescue benchmark / calibration)
# ---------------------------------------------------------------------------
@cli.command("bench")
@common_options
@click.option("--mode", type=click.Choice(["auto", "assembly", "fragment"]),
              default="auto", show_default=True,
              help="Contig production: assembly (simulate reads + SPAdes), "
                   "fragment (deterministic, no tools), or auto by availability.")
@click.option("--coverages", default="5,30", show_default=True,
              help="Comma-separated fold coverages to simulate (assembly mode).")
@click.option("--seed", default=0, show_default=True, type=int,
              help="Base random seed for genome synthesis and read simulation.")
@click.option("--replicates", default=1, show_default=True, type=int,
              help="Independent runs over seeds base..base+N-1; pooled for a "
                   "larger, less overfit calibration set.")
@click.option("--complete-frac", default=0.95, show_default=True, type=float,
              help="A contig covering >= this fraction of its genome is 'complete'.")
@click.option("--figures/--no-figures", "figures", default=True, show_default=True,
              help="Render reliability / ROC / calibration PNGs from the report.")
def cmd_bench(config, workdir, output_dir, reports_dir, threads, force, project,
              mode, coverages, seed, replicates, complete_frac, figures):
    """Run the genome-rescue benchmark and write a calibration report."""
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    covs = tuple(float(c) for c in str(coverages).split(",") if c.strip())
    from phageflow.bench.harness import run_benchmark
    report = run_benchmark(
        cfg, coverages=covs, mode=mode, seed=seed, replicates=replicates,
        complete_frac=complete_frac)
    brier = f"{report['brier']:.4f}" if report["n"] else "n/a"
    auroc_v = f"{report['auroc']:.4f}" if report["n"] else "n/a"
    log_info(f"  mode={report['mode']}  simulator={report['simulator']}  "
             f"mapper={report.get('mapper', 'none')}  "
             f"genomes={report.get('n_genomes', '?')}  seeds={report.get('n_seeds', 1)}")
    log_info(f"  contigs={report['n']}  complete={report['n_positive']}  "
             f"Brier={brier}  AUROC={auroc_v}")
    log_info(f"  Report: {report['out_dir']}")
    if figures and report["n"]:
        try:
            from phageflow.bench.figures import render_figures
            figs = render_figures(report["out_dir"])
            log_info(f"  Figures: {len(figs)} written to {report['out_dir']}/figures")
        except Exception as e:  # noqa: BLE001 — figures are a non-fatal extra
            log_info(f"  Figures skipped ({type(e).__name__}: {e})")
# ---------------------------------------------------------------------------
# quality
# ---------------------------------------------------------------------------

@cli.command("quality")
@common_options
@click.option("--sample-id", default=None,
              help="Sample identifier (derived from --virus-fna filename when omitted).")
@click.option(
    "--virus-fna", required=True, type=click.Path(exists=True),
    help="Viral contigs FASTA (output of viral-id step).",
)
def cmd_quality(config, workdir, output_dir, reports_dir, threads, force, project,
                sample_id, virus_fna):
    """Genome quality assessment and selection with CheckV."""
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    sid = sample_id or _infer_sample_id_from_fasta(virus_fna)
    if not sample_id:
        log_info(f"  sample-id : {sid}  (inferred from {Path(virus_fna).name})")
    from phageflow.modules.quality import run
    run(cfg, sample_id=sid, virus_fna=Path(virus_fna), force=force)


# ---------------------------------------------------------------------------
# annotate
# ---------------------------------------------------------------------------

@cli.command("annotate")
@common_options
@click.option("--sample-id", default=None,
              help="Sample identifier (derived from --genome filename when omitted).")
@click.option(
    "--genome", required=True, type=click.Path(exists=True),
    help="Genome FASTA from quality step (annotation_ready/).",
)
def cmd_annotate(config, workdir, output_dir, reports_dir, threads, force, project,
                 sample_id, genome):
    """Functional annotation (Pharokka)."""
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    # genome path: results/06_quality/{sample_id}/annotation_ready/phages/{candidate}.fasta
    # Try to recover sample_id from path structure before falling back to stem.
    sid = sample_id or _sample_id_from_genome_path(genome)
    if not sample_id:
        log_info(f"  sample-id : {sid}  (inferred from path)")
    from phageflow.modules.annotate import run
    run(cfg, sample_id=sid, genome=Path(genome), force=force)


def _sample_id_from_genome_path(genome: str) -> str:
    """Walk up the genome path looking for the annotation_ready/phages structure."""
    p = Path(genome).resolve()
    parts = p.parts
    if "annotation_ready" in parts:
        # structure: .../{sample_id}/annotation_ready/phages/{candidate}.fasta
        idx = parts.index("annotation_ready")
        if idx > 0:
            return parts[idx - 1]
    return p.stem


def candidate_genome_options(f):
    """The ``--sample-id`` / ``--genome`` pair shared by every per-candidate command.

    Mirrors :func:`common_options`: a single source of truth so the five
    characterization commands (lifestyle, taxonomy, counterdefense, rbp,
    therapeutic) cannot drift apart in how they accept a candidate genome.
    """
    f = click.option(
        "--genome", required=True, type=click.Path(exists=True),
        help="Candidate genome FASTA (annotation_ready/phages/*.fasta).",
    )(f)
    f = click.option(
        "--sample-id", default=None,
        help="Sample identifier (derived from --genome path when omitted).",
    )(f)
    return f


def _dispatch_candidate(module_name, config, workdir, output_dir, reports_dir,
                        threads, project, sample_id, genome, force):
    """Shared body of the per-candidate commands: load config, resolve the
    sample id from the genome path, then call the module's ``run(cfg, sample_id,
    genome, force)``. *module_name* is a submodule of ``phageflow.modules``."""
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    sid = sample_id or _sample_id_from_genome_path(genome)
    if not sample_id:
        log_info(f"  sample-id : {sid}  (inferred from path)")
    mod = importlib.import_module(f"phageflow.modules.{module_name}")
    mod.run(cfg, sample_id=sid, genome=Path(genome), force=force)


# ---------------------------------------------------------------------------
# run  (master runner — directory-based, no samples.tsv)
# ---------------------------------------------------------------------------

@cli.command("run")
@common_options
@click.option(
    "--raw-dir", "raw_dir",
    default=None, type=click.Path(),
    help=(
        "Directory containing paired FASTQ files.  "
        "Pairs are auto-detected by *_R1* / *_R2* naming.  "
        "[default: <project>/raw/  or  raw/]"
    ),
)
@click.option(
    "--r1", "r1_list", multiple=True, type=click.Path(exists=True),
    help="R1 reads for a specific sample (repeat for multiple samples).",
)
@click.option(
    "--r2", "r2_list", multiple=True, type=click.Path(exists=True),
    help="R2 reads — must match --r1 in order.",
)
@click.option(
    "--host-file", default=None, type=click.Path(),
    help="Host reference FASTA / folder / path-list.",
)
@click.option(
    "--accessions", default=None,
    help="Comma-separated NCBI accessions for host download.",
)
@click.option(
    "--sample-id", "sample_id", default=None,
    help="Short, meaningful sample ID (e.g. uce01) used as the candidate "
         "prefix instead of the FASTQ-derived name. Single-sample runs only.",
)
@click.option(
    "--from-module",
    default=None,
    type=click.Choice(
        ["qc", "host-removal", "assembly", "coverage", "rescue", "viral-id",
         "quality", "annotate", "resistance", "lifestyle", "taxonomy",
         "counterdefense", "rbp", "compare", "host-prediction", "therapeutic"],
        case_sensitive=False,
    ),
    help="Resume pipeline from this module (skip earlier steps).",
)
@click.option(
    "--full/--compact", "full", default=False,
    help="--full prints a complete panel per candidate in modules 07–14 "
         "(the old behaviour). By default, when a sample has several candidates, "
         "output is compact: one line per candidate.",
)
@click.option(
    "--rescue/--no-rescue", "rescue", default=True,
    help="Run the genome-rescue signals step (DTR/ITR, GC-skew, assembly-graph "
         "circularity, coverage CV, packaging, PE linkage; calibrated noisy-OR "
         "confidence + fragment reconciliation) after coverage. On by default; "
         "use --no-rescue to skip it.",
)
@click.option(
    "--tiers", default=None,
    help="Annotate and run downstream (modules 07–14 + bundle) only on "
         "candidates of these Module 06 quality tiers. Comma-separated: "
         "complete, high-quality (hq), medium-quality (mq), large-nd (large), "
         "bin-rescue (bin) — e.g. --tiers complete,hq. Default: all tiers.",
)
@click.option(
    "--mode", "mode", type=click.Choice(["auto", "isolate", "metagenome"],
                                        case_sensitive=False),
    default="auto", show_default=True,
    help="Sample type. 'isolate' = purified single phage (full-strength "
         "coverage validation; geNomad auto). 'metagenome' = virome/complex "
         "sample (subsampled coverage, geNomad metagenome calibration). "
         "'auto' infers it from whether a host reference is given.",
)
@click.option(
    "--metaviral", "metaviral", is_flag=True, default=False,
    help="Add metaviralSPAdes (spades.py --metaviral, Antipov et al. 2020) as a "
         "third assembler. Its contigs join the SPAdes+MEGAHIT pool before dedup. "
         "Same SPAdes binary — no new dependency. Helps on fragmented viromes.",
)
def cmd_run(config, workdir, output_dir, reports_dir, threads, force, project,
            raw_dir, r1_list, r2_list, host_file, accessions, sample_id, from_module,
            full, rescue, tiers, mode, metaviral):
    """Run the full pipeline for all samples.

    \b
    Sample discovery (priority order):
      1. --r1 / --r2 pairs supplied directly
      2. --raw-dir DIR  (scans DIR for *_R1*.fastq.gz + matching R2)
      3. <project>/raw/ or raw/  (default when using --project or init)

    \b
    Examples:
      # Auto-detect samples from raw/ directory
      phageflow run --project /data/myproject --accessions GCF_000005845.2

      # Explicit pairs (no directory scan)
      phageflow run \\
        --r1 raw/s1_R1.fastq.gz --r2 raw/s1_R2.fastq.gz \\
        --r1 raw/s2_R1.fastq.gz --r2 raw/s2_R2.fastq.gz \\
        --host-file /path/to/host.fasta

      # Resume from quality step
      phageflow run --project /data/myproject --from-module quality
    """
    cfg  = _load(config, workdir, output_dir, reports_dir, threads, project)
    accs = [a.strip() for a in accessions.split(",")] if accessions else None

    # --metaviral enables the opt-in third assembler (config file value OR flag).
    if metaviral:
        cfg.assembly.metaviral = True
    if cfg.assembly.metaviral:
        log_info("  Assembly : metaviralSPAdes enabled (3rd assembler)")

    # ── Resolve pairs ─────────────────────────────────────────────────────────
    pairs: list[tuple[Path, Path]] = []

    if r1_list and r2_list:
        if len(r1_list) != len(r2_list):
            log_error("Number of --r1 and --r2 arguments must match.")
            sys.exit(1)
        pairs = [(Path(r1), Path(r2)) for r1, r2 in zip(r1_list, r2_list)]
        log_info(f"  Samples : {len(pairs)} pair(s) from explicit --r1/--r2 arguments")

    elif r1_list and not r2_list:
        log_error("--r1 provided without matching --r2.  Provide both.")
        sys.exit(1)

    else:
        # Auto-discover from a directory
        search_dirs: list[Path] = []
        if raw_dir:
            search_dirs = [Path(raw_dir)]
        elif project:
            search_dirs = [Path(project) / "raw"]
        else:
            # Try raw/ relative to workdir or cwd
            wd = Path(workdir) if workdir else Path(".")
            search_dirs = [wd / "raw", wd]

        for d in search_dirs:
            if d.is_dir():
                pairs = _find_read_pairs(d)
                if pairs:
                    log_info(f"  Samples : {len(pairs)} pair(s) discovered in {d}")
                    break
                log_info(f"  Scanned {d} — no FASTQ pairs found")

    if not pairs:
        log_error(
            "No sample pairs found.  Provide --r1/--r2, --raw-dir, "
            "or place FASTQ files in <project>/raw/."
        )
        sys.exit(1)

    # ── Custom sample ID (single-sample only) ─────────────────────────────────
    sample_ids = None
    if sample_id:
        if len(pairs) != 1:
            log_error(
                f"--sample-id sets one ID but {len(pairs)} sample(s) were found. "
                "Use it only for single-sample runs (one --raw-dir pair or one "
                "--r1/--r2)."
            )
            sys.exit(1)
        sample_ids = [sample_id]
        log_info(f"  Sample ID : {sample_id}  (candidates → {sample_id}_001, …)")

    # ── Run pipeline ──────────────────────────────────────────────────────────
    from phageflow.modules.runner import parse_tiers, run
    try:
        tier_set = parse_tiers(tiers)
    except ValueError as e:
        log_error(f"--tiers: {e}")
        sys.exit(1)
    if tier_set:
        log_info(f"  Tier filter : {', '.join(sorted(tier_set))} "
                 "(downstream modules + bundle)")
    results = run(
        cfg,
        pairs=pairs,
        force=force,
        host_file=Path(host_file) if host_file else None,
        accessions=accs,
        from_module=from_module,
        sample_ids=sample_ids,
        full=full,
        rescue=rescue,
        tiers=tier_set,
        mode=mode,
    )
    # Non-zero exit when any sample failed, so schedulers (SLURM, CI, make)
    # can detect partial failures.
    if any(v != "ok" for v in results.values()):
        sys.exit(1)

# ---------------------------------------------------------------------------
# config
# ---------------------------------------------------------------------------

@cli.command("config")
@click.option("-o", "--output", default="config/config.yaml", show_default=True)
def cmd_config(output):
    """Copy the default config.yaml template to OUTPUT."""
    import shutil
    from importlib.resources import files
    dst = Path(output)
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(
        str(files("phageflow.config").joinpath("default_config.yaml")),
        dst,
    )
    log_ok(f"Config written to {dst}")


# ---------------------------------------------------------------------------
# doctor — verify a clean install on any machine
# ---------------------------------------------------------------------------

# Per-module external tools. (module label, [(tool, required?)])
_DOCTOR_TOOLS: list[tuple[str, list[tuple[str, bool]]]] = [
    ("01 QC",            [("fastp", True), ("fastqc", False), ("multiqc", False)]),
    ("02 Host removal",  [("bwa-mem2", True), ("samtools", True), ("seqtk", True),
                          ("kraken2", False), ("datasets", True), ("pigz", False)]),
    ("03 Assembly",      [("spades.py", True), ("megahit", True), ("cd-hit-est", True)]),
    ("04 Coverage",      [("coverm", True), ("samtools", False)]),
    ("05 Viral ID",      [("genomad", True)]),
    ("06 Quality",       [("checkv", True), ("blastn", True), ("makeblastdb", True),
                          ("mash", False), ("minimap2", False)]),
    ("07 Annotation",    [("pharokka.py", True), ("dnaapler", False)]),
    ("10 Taxonomy",      [("taxmyphage", False)]),
    ("11 Counter-def.",  [("hmmsearch", False)]),
    ("15 Host pred.",    [("spacepharer", False)]),
]


def _doctor_config():
    """Resolve a Config using the install hierarchy, without needing a project.

    Order: --config/--project is handled by the caller; here we fall back to the
    user config (~/.config/phageflow/config.yaml) then the bundled default.
    Returns (cfg, source_label).
    """
    from phageflow.utils.config import _find_user_config
    from importlib.resources import files as _res_files

    user_cfg = _find_user_config()
    if user_cfg is not None:
        return load_config(user_cfg, workdir=Path(".").resolve()), str(user_cfg)
    default = Path(str(_res_files("phageflow.config").joinpath("default_config.yaml")))
    return (load_config(default, workdir=Path(".").resolve(), is_bundled=True),
            f"{default} (bundled defaults)")


@cli.command("doctor")
@click.option("-c", "--config", default=None, type=click.Path(),
              help="Config file to resolve database paths from.")
@click.option("--project", default=None, type=click.Path(),
              help="Project directory (uses PROJECT/config/config.yaml).")
def cmd_doctor(config, project):
    """Verify tools and databases are installed and reachable.

    \b
    Checks, for the resolved configuration:
      • every external tool the pipeline calls (grouped by module), and
      • every reference database path.

    Databases are resolved exactly as `phageflow run` resolves them
    (--config / --project > user config > $PHAGEFLOW_DB > bundled defaults),
    so `doctor` reports what a real run would see on THIS machine. Optional
    tools/databases that are absent are reported but do not fail the check.

    \b
    Exit status is non-zero if any REQUIRED tool is missing, so it can gate
    CI or a setup script:  phageflow doctor && phageflow run ...
    """
    from rich.table import Table
    from rich import box
    from phageflow.utils.logger import console
    from phageflow.utils.tools import check_tool, get_tool_version

    # Resolve config (database paths differ per machine).
    if project:
        cfg_path = Path(project) / "config" / "config.yaml"
        cfg = load_config(cfg_path, workdir=Path(project)); src = str(cfg_path)
    elif config:
        cfg_path = Path(config)
        cfg = load_config(cfg_path, workdir=cfg_path.parent.parent); src = str(cfg_path)
    else:
        cfg, src = _doctor_config()

    log_step("PhageFlow doctor")
    log_info(f"  Config source: {src}")

    # ── Tools ────────────────────────────────────────────────────────────────
    t_tbl = Table(title="External tools", box=box.SIMPLE, title_style="bold cyan")
    t_tbl.add_column("module", style="cyan")
    t_tbl.add_column("tool")
    t_tbl.add_column("status", justify="center")
    t_tbl.add_column("version", style="dim")

    missing_required: list[str] = []
    missing_optional: list[str] = []
    seen: set[str] = set()
    for module, tools in _DOCTOR_TOOLS:
        first = True
        for tool, required in tools:
            present = check_tool(tool)
            if not present:
                (missing_required if required else missing_optional).append(tool)
            if present and tool not in seen:
                ver = get_tool_version(tool.replace(".py", ""), "--version")
            else:
                ver = ""
            seen.add(tool)
            status = "[green]✓[/green]" if present else (
                "[red]✗ required[/red]" if required else "[yellow]– optional[/yellow]")
            t_tbl.add_row(module if first else "", tool, status, ver if present else "")
            first = False
    console.print(t_tbl)

    # ── PhaStyle pip extra (Module 09) ─────────────────────────────────────────
    try:
        import importlib.util as _ilu
        prokbert_ok = _ilu.find_spec("prokbert") is not None
    except Exception:
        prokbert_ok = False
    if prokbert_ok:
        log_ok("  Module 09 PhaStyle: prokbert importable")
    else:
        log_warn("  Module 09 PhaStyle: prokbert not installed (optional) — "
                 "pip install --no-deps prokbert==0.0.48 && pip install 'accelerate>=0.26.0'")

    # ── Databases ───────────────────────────────────────────────────────────
    d_tbl = Table(title="Databases", box=box.SIMPLE, title_style="bold cyan")
    d_tbl.add_column("database", style="cyan")
    d_tbl.add_column("required", justify="center")
    d_tbl.add_column("status", justify="center")
    d_tbl.add_column("path", style="dim", overflow="fold")

    db_entries = [
        ("CheckV (06)",        cfg.databases.checkv,        True),
        ("geNomad (05)",       cfg.databases.genomad,       True),
        ("Pharokka (07)",      cfg.databases.pharokka,      True),
        ("Kraken2 (02)",       cfg.databases.kraken2,       False),
        ("Kraken2 viral (02 survey)", cfg.databases.kraken2_viral, False),
        ("taxmyPHAGE (10)",    cfg.taxonomy.db,             False),
        ("dbAPIS (11)",        cfg.counterdefense.db,       False),
        ("PhageRBPdetect (12)", cfg.rbp.hmm_db,             False),
        ("PhaStyle (09)",      cfg.lifestyle.phastyle_path, False),
        ("SpacePHARER (15)",   cfg.databases.spacepharer,   False),
    ]
    missing_req_db: list[str] = []
    missing_opt_db: list[str] = []
    for name, path, required in db_entries:
        present = bool(path) and Path(path).exists()
        if not present:
            (missing_req_db if required else missing_opt_db).append(name)
        if present:
            status = "[green]✓[/green]"
        elif required:
            status = "[red]✗ missing[/red]"
        elif path:
            status = "[yellow]– missing[/yellow]"   # configured but path absent
        else:
            status = "[yellow]– not set[/yellow]"   # not configured at all
        d_tbl.add_row(name, "yes" if required else "no", status,
                      str(path) if path else "(unset)")
    console.print(d_tbl)

    # ── Summary ───────────────────────────────────────────────────────────────
    log_info("")
    if missing_required:
        log_error(f"  Missing REQUIRED tools: {', '.join(sorted(set(missing_required)))}")
        log_error("  Install them (see README » Installation) or activate the "
                  "phageflow conda environment.")
    if missing_req_db:
        log_warn(f"  Missing REQUIRED databases: {', '.join(missing_req_db)}")
        log_warn("  Run:  phageflow download-databases --all -o ~/phageflow_databases")
    if missing_optional or missing_opt_db:
        extras = sorted(set(missing_optional)) + missing_opt_db
        log_info(f"  Optional not found (fine to skip): {', '.join(extras)}")

    if not missing_required and not missing_req_db:
        log_ok("  All required tools and databases are present — ready to run.")
    if missing_required:
        sys.exit(1)


# ---------------------------------------------------------------------------
# resistance
# ---------------------------------------------------------------------------
@cli.command("resistance")
@common_options
@click.option("--sample-id", default=None,
              help="Sample identifier (derived from --genome path when omitted).")
@click.option(
    "--genome", default=None, type=click.Path(exists=True),
    help="Candidate genome FASTA (annotation_ready/phages/*.fasta); "
         "candidate ID is its stem. Preferred, like the other per-candidate modules.",
)
@click.option("--candidate-id", default=None,
              help="Candidate ID (stem of annotation_ready FASTA, e.g. SAMPLE_candidate_001). "
                   "Legacy alternative to --genome.")
def cmd_resistance(config, workdir, output_dir, reports_dir, threads, force, project,
                   sample_id, genome, candidate_id):
    """AMR, virulence, anti-CRISPR and defense element screening."""
    if bool(genome) == bool(candidate_id):
        log_error("Pass exactly one of --genome or --candidate-id.")
        sys.exit(1)
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    if genome:
        candidate_id = Path(genome).stem
        sid = sample_id or _sample_id_from_genome_path(genome)
        if not sample_id:
            log_info(f"  sample-id : {sid}  (inferred from path)")
        from phageflow.modules.resistance import run
        run(cfg, sample_id=sid, candidate_id=candidate_id, force=force)
        return
    sid = sample_id
    if not sid:
        # Annotation outputs live in results/07_annotation/{sample}/{candidate}/
        ann_root = cfg.results("07_annotation")
        hits = sorted(d.parent.name for d in ann_root.glob(f"*/{candidate_id}") if d.is_dir())
        if len(hits) == 1:
            sid = hits[0]
            log_info(f"  sample-id : {sid}  (found in {ann_root})")
        elif len(hits) > 1:
            log_error(
                f"Candidate {candidate_id} exists for several samples "
                f"({', '.join(hits)}). Pass --sample-id."
            )
            sys.exit(1)
        else:
            sid = candidate_id  # legacy layout: results/07_annotation/{candidate}/
    from phageflow.modules.resistance import run
    run(cfg, sample_id=sid, candidate_id=candidate_id, force=force)


# ---------------------------------------------------------------------------
# manifest
# ---------------------------------------------------------------------------
@cli.command("manifest")
@common_options
@click.option("--sample-id", default=None,
              help="Sample to build the manifest for (all samples when omitted).")
def cmd_manifest(config, workdir, output_dir, reports_dir, threads, force, project,
                 sample_id):
    """(Re)build reports/candidates_manifest.tsv from existing module reports.

    \b
    Handy when testing modules individually: run it any time after Module 06 to
    refresh the run-level manifest with whatever taxonomy / lifestyle /
    genome-synthesis results exist so far. Read-only over the module reports.
    """
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    from phageflow.modules.manifest import build as build_manifest

    phages_root = cfg.results("06_quality")
    if sample_id:
        samples = [sample_id]
    else:
        samples = sorted(
            p.name for p in phages_root.glob("*")
            if (p / "annotation_ready" / "phages").is_dir()
        )
    if not samples:
        log_warn(f"No annotation_ready candidates found under {phages_root}")
        return

    built = 0
    for sid in samples:
        cands = sorted(
            (phages_root / sid / "annotation_ready" / "phages").glob("*.fasta")
        )
        if not cands:
            log_warn(f"  [{sid}] no candidates — skipping")
            continue
        build_manifest(cfg, sample_id=sid, candidates=cands)
        built += 1
    if built:
        log_ok(f"Manifest → {cfg.reports_dir / 'candidates_manifest.tsv'}")


# ---------------------------------------------------------------------------
# lifestyle
# ---------------------------------------------------------------------------
@cli.command("lifestyle")
@common_options
@candidate_genome_options
def cmd_lifestyle(config, workdir, output_dir, reports_dir, threads, force, project,
                  sample_id, genome):
    """Predict lytic vs temperate lifestyle (PhaStyle + integrase)."""
    _dispatch_candidate("lifestyle", config, workdir, output_dir, reports_dir,
                        threads, project, sample_id, genome, force)


# ---------------------------------------------------------------------------
# taxonomy
# ---------------------------------------------------------------------------
@cli.command("taxonomy")
@common_options
@candidate_genome_options
def cmd_taxonomy(config, workdir, output_dir, reports_dir, threads, force, project,
                 sample_id, genome):
    """ICTV genus/species classification with taxmyPHAGE (dsDNA phages)."""
    _dispatch_candidate("taxonomy", config, workdir, output_dir, reports_dir,
                        threads, project, sample_id, genome, force)


# ---------------------------------------------------------------------------
# counterdefense
# ---------------------------------------------------------------------------
@cli.command("counterdefense")
@common_options
@candidate_genome_options
def cmd_counterdefense(config, workdir, output_dir, reports_dir, threads, force, project,
                       sample_id, genome):
    """Predict the anti-defense (counter-defense) arsenal with dbAPIS (HMMER).

    Screens the candidate's predicted proteins against the dbAPIS anti-prokaryotic
    immune-system families to report which host defenses the phage can counter.
    Requires hmmsearch and a configured dbAPIS database; auto-skips otherwise.
    """
    _dispatch_candidate("counterdefense", config, workdir, output_dir, reports_dir,
                        threads, project, sample_id, genome, force)


# ---------------------------------------------------------------------------
# rbp
# ---------------------------------------------------------------------------
@cli.command("rbp")
@common_options
@candidate_genome_options
def cmd_rbp(config, workdir, output_dir, reports_dir, threads, force, project,
            sample_id, genome):
    """Detect receptor-binding proteins and depolymerases (host range / anti-capsule).

    Classifies the candidate's annotated proteins (Pharokka PHROG
    annotation) into RBPs (tail fibres/spikes, baseplate) and depolymerases
    (capsule/biofilm-degrading enzymes). Run annotate first. An optional
    PhageRBPdetect-style HMM set (rbp.hmm_db) adds profile evidence.
    """
    _dispatch_candidate("rbp", config, workdir, output_dir, reports_dir,
                        threads, project, sample_id, genome, force)


# ---------------------------------------------------------------------------
# therapeutic
# ---------------------------------------------------------------------------
@cli.command("therapeutic")
@common_options
@candidate_genome_options
def cmd_therapeutic(config, workdir, output_dir, reports_dir, threads, force, project,
                    sample_id, genome):
    """Genome synthesis (recovery class + feature report).

    Reads the lifestyle, resistance, taxonomy aggregates and the candidate's
    CheckV completeness/topology and emits a bioinformatic genome-recovery class
    (complete / draft / partial / unknown) plus a descriptive feature summary
    (lifestyle, AMR/virulence/defense gene counts, depolymerases, taxonomy). Run
    the upstream modules first.
    """
    _dispatch_candidate("therapeutic", config, workdir, output_dir, reports_dir,
                        threads, project, sample_id, genome, force)


# ---------------------------------------------------------------------------
# bundle
# ---------------------------------------------------------------------------
@cli.command("bundle")
@common_options
@click.option("--sample-id", default=None,
              help="Sample identifier (derived from --genome path when omitted). "
                   "Required when --genome is not given.")
@click.option(
    "--genome", default=None, type=click.Path(exists=True),
    help="Limit the bundle to this one candidate FASTA; omit to bundle every "
         "annotation-ready candidate of the sample.",
)
@click.option("--copy/--link", "copy_files", default=False,
              help="--copy makes a self-contained, portable bundle (uses more "
                   "disk); --link (default) hard-links/symlinks with no extra disk.")
def cmd_bundle(config, workdir, output_dir, reports_dir, threads, force, project,
               sample_id, genome, copy_files):
    """Collect each candidate's final outputs into one folder per phage.

    Gathers the sequence, annotation (GBK/GFF/proteins), plots and per-candidate
    report summaries into ``final/{sample}/{display_name}__{candidate_id}/`` with
    a REPORT.md and candidate.json. Reads existing outputs only; missing modules
    are skipped. Run after the characterization modules (or a full ``run``).
    """
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    if genome:
        sid = sample_id or _sample_id_from_genome_path(genome)
        if not sample_id:
            log_info(f"  sample-id : {sid}  (inferred from path)")
        candidates = [Path(genome)]
    else:
        if not sample_id:
            log_error("Pass --sample-id (or --genome for a single candidate).")
            sys.exit(1)
        sid = sample_id
        candidates = None  # bundle module discovers annotation_ready candidates
    from phageflow.modules.bundle import run
    run(cfg, sample_id=sid, candidates=candidates, copy=copy_files, force=force)


# ---------------------------------------------------------------------------
# compare
# ---------------------------------------------------------------------------
@cli.command("compare")
@common_options
@click.option("--sample-id", default=None,
              help="Sample identifier (derived from --genomes-dir path when omitted).")
@click.option(
    "--genomes-dir", default=None, type=click.Path(exists=True, file_okay=False),
    help="Directory of candidate FASTAs (e.g. annotation_ready/phages/).",
)
@click.option(
    "--genome", "genome_paths", multiple=True, type=click.Path(exists=True),
    help="Candidate genome FASTA; repeat for several (alternative to --genomes-dir).",
)
def cmd_compare(config, workdir, output_dir, reports_dir, threads, force, project,
                sample_id, genomes_dir, genome_paths):
    """Inter-candidate comparative genomics (redundancy / cocktail design).

    Computes a VIRIDIC-style intergenomic-similarity matrix between a sample's
    candidate genomes and clusters them at the ICTV species/genus thresholds, so
    near-identical (redundant) candidates are separated from complementary ones.
    Provide the candidates with --genomes-dir or repeated --genome. Uses blastn
    (auto-skips if unavailable or fewer than two candidates).
    """
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    genomes: list[Path] = [Path(g) for g in genome_paths]
    if genomes_dir:
        genomes += sorted(Path(genomes_dir).glob("*.fasta"))
    if not genomes:
        raise click.UsageError("Provide --genomes-dir or at least one --genome.")
    sid = sample_id or _sample_id_from_genome_path(str(genomes[0]))
    if not sample_id:
        log_info(f"  sample-id : {sid}  (inferred from path)")
    from phageflow.modules.compare import run
    run(cfg, sample_id=sid, genomes=genomes, force=force)


@cli.command("host-prediction")
@common_options
@click.option("--sample-id", default=None,
              help="Sample identifier (derived from --genomes-dir path when omitted).")
@click.option(
    "--genomes-dir", default=None, type=click.Path(exists=True, file_okay=False),
    help="Directory of candidate FASTAs (e.g. annotation_ready/phages/).",
)
@click.option(
    "--genome", "genome_paths", multiple=True, type=click.Path(exists=True),
    help="Candidate genome FASTA; repeat for several (alternative to --genomes-dir).",
)
def cmd_host_prediction(config, workdir, output_dir, reports_dir, threads, force,
                        project, sample_id, genomes_dir, genome_paths):
    """CRISPR spacer-based host prediction (Module 15, SpacePHARER).

    Matches prokaryotic CRISPR spacers (the Dion et al. 2021 catalogue) against
    each candidate's ORFs to predict its host at a controlled FDR. Provide the
    candidates with --genomes-dir or repeated --genome. Auto-skips when
    spacepharer or the spacer DB (databases.spacepharer) is unavailable.
    """
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    genomes: list[Path] = [Path(g) for g in genome_paths]
    if genomes_dir:
        genomes += sorted(Path(genomes_dir).glob("*.fasta"))
    if not genomes:
        raise click.UsageError("Provide --genomes-dir or at least one --genome.")
    sid = sample_id or _sample_id_from_genome_path(str(genomes[0]))
    if not sample_id:
        log_info(f"  sample-id : {sid}  (inferred from path)")
    from phageflow.modules.host_prediction import run
    run(cfg, sample_id=sid, genomes=genomes, force=force)


# ---------------------------------------------------------------------------
# download-databases
# ---------------------------------------------------------------------------
_PHASTYLE_REPO  = "https://github.com/nbrg-ppcu/PhaStyle"
_PHASTYLE_MODEL = "neuralbioinfo/PhaStyle-mini"


def _install_phastyle(out: Path) -> dict:
    """Clone/update PhaStyle under *out* and snapshot its model locally.

    Returns the ``lifestyle`` config keys to write. The model is stored in a
    local directory so later runs are offline and pinned to this snapshot; if
    the snapshot cannot be taken, the Hugging Face id is kept and the model is
    fetched into the HF cache on first use instead.
    """
    import importlib.util

    repo_dir = out / "PhaStyle"
    if (repo_dir / ".git").exists():
        subprocess.run(["git", "-C", str(repo_dir), "pull", "--ff-only", "-q"], check=True)
    else:
        subprocess.run(["git", "clone", "-q", "--depth", "1", _PHASTYLE_REPO, str(repo_dir)],
                       check=True)
    if not (repo_dir / "bin" / "PhaStyle.py").is_file():
        raise FileNotFoundError(f"bin/PhaStyle.py missing in {repo_dir}")

    model = _PHASTYLE_MODEL
    try:
        from huggingface_hub import snapshot_download
        model_dir = out / "PhaStyle_model"
        snapshot_download(repo_id=_PHASTYLE_MODEL, local_dir=str(model_dir))
        if (model_dir / "config.json").exists():
            model = str(model_dir)
    except Exception as e:  # noqa: BLE001 — fall back to lazy HF download
        log_warn(f"  PhaStyle model snapshot failed ({e}); it will be fetched on first use.")

    if importlib.util.find_spec("prokbert") is None:
        log_warn("  prokbert is not installed — run: pip install --no-deps prokbert==0.0.48")
    if importlib.util.find_spec("accelerate") is None:
        log_warn("  accelerate is not installed — run: pip install 'accelerate>=0.26.0' "
                 "(PhaStyle's Trainer needs it; prokbert --no-deps does not pull it)")
    return {"phastyle_path": str(repo_dir), "phastyle_model": model}


# Pinned fallback: the newest Standard-16 build known at release time. Used only
# when the live S3 index cannot be read, so the download never hard-fails.
_KRAKEN2_S3_BASE = "https://genome-idx.s3.amazonaws.com/kraken/"
_KRAKEN2_STD16_FALLBACK = "k2_standard_16_GB_20261022.tar.gz"


def _latest_kraken2_standard16_url() -> tuple[str, str]:
    """Return ``(url, filename)`` for the newest Standard-16 Kraken2 database.

    The capped 16 GB Standard index (bacteria + archaea + viral + human +
    UniVec_Core) is chosen deliberately: Kraken2 loads the whole database into
    RAM, so the full ~80 GB Standard will not fit a typical workstation, while
    Standard-16 fits in ~16 GB and is sufficient for host-read removal.

    The build date is resolved from the public S3 bucket listing (keys look like
    ``kraken/k2_standard_16_GB_YYYYMMDD.tar.gz``) so a stale hard-coded date can
    never 404. Any failure falls back to the pinned build above. Date strings in
    ``YYYYMMDD`` sort chronologically, so ``max`` selects the newest.
    """
    import re
    import urllib.request

    try:
        url = "https://genome-idx.s3.amazonaws.com/?list-type=2&prefix=kraken/k2_standard_16_GB_"
        with urllib.request.urlopen(url, timeout=60) as resp:
            xml = resp.read().decode("utf-8", "replace")
        dates = re.findall(r"kraken/k2_standard_16_GB_(\d{8})\.tar\.gz", xml)
        name = f"k2_standard_16_GB_{max(dates)}.tar.gz" if dates else _KRAKEN2_STD16_FALLBACK
    except Exception:
        name = _KRAKEN2_STD16_FALLBACK
    return _KRAKEN2_S3_BASE + name, name


# Pinned fallback for the viral-specific index (RefSeq viral); resolved live the
# same way as Standard-16 so a stale date never 404s.
_KRAKEN2_VIRAL_FALLBACK = "k2_viral_20261022.tar.gz"


def _latest_kraken2_viral_url() -> tuple[str, str]:
    """Return ``(url, filename)`` for the newest viral-specific Kraken2 database.

    The viral index (``kraken/k2_viral_YYYYMMDD.tar.gz``) is small (~1 GB) and is
    used only for the informational post-host-removal viral survey, never for
    host removal itself. The build date is resolved from the public S3 listing,
    falling back to the pinned build above.
    """
    import re
    import urllib.request

    try:
        url = "https://genome-idx.s3.amazonaws.com/?list-type=2&prefix=kraken/k2_viral_"
        with urllib.request.urlopen(url, timeout=60) as resp:
            xml = resp.read().decode("utf-8", "replace")
        dates = re.findall(r"kraken/k2_viral_(\d{8})\.tar\.gz", xml)
        name = f"k2_viral_{max(dates)}.tar.gz" if dates else _KRAKEN2_VIRAL_FALLBACK
    except Exception:
        name = _KRAKEN2_VIRAL_FALLBACK
    return _KRAKEN2_S3_BASE + name, name


@cli.command("download-databases")
@click.option("-o", "--output-dir", required=True,
              help="Directory to download databases into.")
@click.option("--checkv",   is_flag=True, default=False, help="Download CheckV database.")
@click.option("--genomad",  is_flag=True, default=False, help="Download geNomad database.")
@click.option("--pharokka", is_flag=True, default=False, help="Download Pharokka database.")
@click.option("--kraken2",  is_flag=True, default=False,
              help="Download Kraken2 standard-16GB database (~16 GB).")
@click.option("--kraken2-viral", "kraken2_viral", is_flag=True, default=False,
              help="Download viral-specific Kraken2 DB (~1 GB) for the "
                   "informational post-host-removal viral survey.")
@click.option("--taxmyphage", is_flag=True, default=False,
              help="Download taxmyPHAGE ICTV database (Module 10).")
@click.option("--dbapis",   is_flag=True, default=False,
              help="Download dbAPIS anti-defense HMM profiles (Module 11).")
@click.option("--phagerbpdetect", is_flag=True, default=False,
              help="Download PhageRBPdetect RBP HMM profiles (Module 12).")
@click.option("--phastyle", is_flag=True, default=False,
              help="Clone PhaStyle and fetch its ProkBERT model (Module 09 lifestyle); "
                   "also needs `pip install --no-deps prokbert==0.0.48`.")
@click.option("--spacepharer", is_flag=True, default=False,
              help="Download the SpacePHARER CRISPR spacer catalogue for host "
                   "prediction (Module 15); needs the `spacepharer` tool.")
@click.option("--all",      "all_dbs", is_flag=True, default=False,
              help="Download all databases (recommended for first-time setup).")
def cmd_download_databases(output_dir, checkv, genomad, pharokka, kraken2,
                           kraken2_viral, taxmyphage, dbapis, phagerbpdetect,
                           phastyle, spacepharer, all_dbs):
    """Download PhageFlow databases and write config to ~/.config/phageflow/config.yaml.

    \b
    Example (first-time setup):
      phageflow download-databases --all -o ~/phageflow_databases

    \b
    Example (individual):
      phageflow download-databases --checkv --genomad -o ~/phageflow_databases

    \b
    Example (PhaStyle lifestyle model only):
      phageflow download-databases --phastyle -o ~/phageflow_databases

    \b
    --all covers the core DBs plus taxmyPHAGE (Module 10), dbAPIS (Module 11),
    PhageRBPdetect (Module 12), PhaStyle (Module 09) and the SpacePHARER spacer
    catalogue (Module 15). A PhaStyle or SpacePHARER failure is reported but does
    not abort the rest of the setup (those modules self-skip when unavailable).
    """
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    dbs_to_download = []
    if all_dbs or checkv:     dbs_to_download.append("checkv")
    if all_dbs or genomad:    dbs_to_download.append("genomad")
    if all_dbs or pharokka:   dbs_to_download.append("pharokka")
    if all_dbs or kraken2:    dbs_to_download.append("kraken2")
    if all_dbs or kraken2_viral: dbs_to_download.append("kraken2_viral")
    if all_dbs or taxmyphage: dbs_to_download.append("taxmyphage")
    if all_dbs or dbapis:     dbs_to_download.append("dbapis")
    if all_dbs or phagerbpdetect: dbs_to_download.append("phagerbpdetect")
    if all_dbs or phastyle:   dbs_to_download.append("phastyle")
    if all_dbs or spacepharer: dbs_to_download.append("spacepharer")

    if not dbs_to_download:
        log_warn("No databases selected. Use --all or specify individual databases.")
        return

    log_step(f"Downloading {len(dbs_to_download)} database(s) to {out}")

    db_paths = {}           # top-level ``databases:`` block
    section_paths = {}      # module-scoped sections (taxonomy / counterdefense / lifestyle)
    done:     list[str] = []
    failed:   list[tuple[str, str]] = []   # (database, reason)

    # Each database is downloaded inside its own guard so that one failure — a
    # dead mirror, a transient network error, a missing tool — never aborts a
    # multi-database `--all` run after tens of GB have already been fetched, and
    # never discards the paths of the databases that *did* download (the config
    # is written below from whatever succeeded). Re-running the same flag then
    # only retries what is missing.
    def _step(name: str, fn):
        try:
            fn()
            done.append(name)
        except Exception as e:  # noqa: BLE001 — collected and reported, never fatal
            log_warn(f"  {name} failed ({e}) — skipped; re-run `--{name}` to retry")
            failed.append((name, str(e)))

    def _dl_checkv():
        log_info("  CheckV database (~2 GB)")
        db_dir = out / "checkv_db"
        subprocess.run(["checkv", "download_database", str(db_dir)], check=True)
        subdirs = sorted(db_dir.glob("checkv-db-v*"))  # CheckV nests checkv-db-vX.X
        db_paths["checkv"] = str(subdirs[-1]) if subdirs else str(db_dir)
        log_ok(f"  CheckV → {db_paths['checkv']}")

    def _dl_genomad():
        log_info("  geNomad database (~7 GB)")
        db_dir = out / "genomad_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        subprocess.run(["genomad", "download-database", str(db_dir)], check=True)
        # `genomad download-database X` creates X/genomad_db/ (nested).
        nested = db_dir / "genomad_db"
        db_paths["genomad"] = str(nested if (nested / "version.txt").exists() else db_dir)
        log_ok(f"  geNomad → {db_paths['genomad']}")

    def _dl_pharokka():
        log_info("  Pharokka database (~2 GB)")
        db_dir = out / "pharokka_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        subprocess.run(["install_databases.py", "-o", str(db_dir)], check=True)
        db_paths["pharokka"] = str(db_dir)
        log_ok(f"  Pharokka → {db_paths['pharokka']}")

    def _dl_kraken2():
        import urllib.request
        log_info("  Kraken2 standard-16GB database (~16 GB)")
        db_dir = out / "k2_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        # Resolve the newest Standard-16 build from the public S3 index rather
        # than hard-coding a date (dates rotate and old pins eventually 404).
        k2_url, k2_name = _latest_kraken2_standard16_url()
        k2_tar = db_dir / k2_name
        log_info(f"  Downloading from {k2_url}")
        log_info("  This may take 20-40 minutes depending on connection speed...")

        def _progress(block_num, block_size, total_size):
            if total_size > 0:
                pct = min(100, block_num * block_size / total_size * 100)
                if block_num % 500 == 0:
                    log_info(f"    {pct:.1f}% ({block_num * block_size / 1e9:.1f} GB)")

        urllib.request.urlretrieve(k2_url, k2_tar, reporthook=_progress)
        log_info("  Extracting Kraken2 database...")
        import tarfile
        with tarfile.open(k2_tar) as tar:
            try:
                tar.extractall(db_dir, filter="data")  # PEP 706: block traversal
            except TypeError:  # Python < 3.10.12 without extraction filters
                tar.extractall(db_dir)
        k2_tar.unlink()
        db_paths["kraken2"] = str(db_dir)
        log_ok(f"  Kraken2 → {db_paths['kraken2']}")

    def _dl_kraken2_viral():
        import tarfile
        import urllib.request
        log_info("  Kraken2 viral database (~1 GB)")
        db_dir = out / "k2_viral_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        kv_url, kv_name = _latest_kraken2_viral_url()
        kv_tar = db_dir / kv_name
        log_info(f"  Downloading from {kv_url}")

        def _progress(block_num, block_size, total_size):
            if total_size > 0:
                pct = min(100, block_num * block_size / total_size * 100)
                if block_num % 500 == 0:
                    log_info(f"    {pct:.1f}% ({block_num * block_size / 1e9:.2f} GB)")

        urllib.request.urlretrieve(kv_url, kv_tar, reporthook=_progress)
        log_info("  Extracting viral Kraken2 database...")
        with tarfile.open(kv_tar) as tar:
            try:
                tar.extractall(db_dir, filter="data")  # PEP 706: block traversal
            except TypeError:  # Python < 3.10.12 without extraction filters
                tar.extractall(db_dir)
        kv_tar.unlink()
        # Validate the extracted index so a bad download fails here, not at run.
        if not (db_dir / "hash.k2d").exists():
            raise RuntimeError("extracted viral DB has no hash.k2d — download "
                               "may be corrupt or incomplete")
        db_paths["kraken2_viral"] = str(db_dir)
        log_ok(f"  Kraken2 viral → {db_paths['kraken2_viral']}")

    def _dl_taxmyphage():
        log_info("  taxmyPHAGE ICTV database (~2-6 GB)")
        db_dir = out / "taxmyphage_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        # `-db` makes taxmyPHAGE both install into and later read from this dir
        # (phageflow passes the same path to `taxmyphage run -db`).
        subprocess.run(["taxmyphage", "install", "-db", str(db_dir)], check=True)
        section_paths.setdefault("taxonomy", {})["db"] = str(db_dir)
        log_ok(f"  taxmyPHAGE → {db_dir}")

    def _dl_dbapis():
        import urllib.request

        from phageflow.utils.tools import safe_extract_zip
        log_info("  dbAPIS anti-defense HMM profiles (~30 MB)")
        db_dir = out / "dbapis"
        db_dir.mkdir(parents=True, exist_ok=True)
        # The HMMs are distributed on GitHub as a zip (dbAPIS.hmm.zip). The old
        # bcb.unl.edu/dbAPIS/downloads/dbAPIS.hmm location now serves an HTML
        # page, which silently became a 30 KB "dbAPIS.hmm" that hmmsearch then
        # rejected with "Format tag is '<!DOCTYPE'". The GitHub raw copy is
        # versioned and reliable; the content checks below reject a bad download
        # (HTML, truncated) up front instead of at Module 11 run time.
        base = "https://raw.githubusercontent.com/azureycy/dbAPIS/main/data_download"
        zip_url  = f"{base}/dbAPIS.hmm.zip"
        zip_path = db_dir / "dbAPIS.hmm.zip"
        log_info(f"  Downloading from {zip_url}")
        urllib.request.urlretrieve(zip_url, zip_path)
        with open(zip_path, "rb") as fh:          # ZIP magic, not an HTML page
            if fh.read(2) != b"PK":
                zip_path.unlink(missing_ok=True)
                raise RuntimeError(f"{zip_url} did not return a zip archive "
                                   "(the dbAPIS download location may have moved)")
        safe_extract_zip(zip_path, db_dir)
        zip_path.unlink(missing_ok=True)

        hmm_candidates = ([db_dir / "dbAPIS.hmm"] if (db_dir / "dbAPIS.hmm").exists()
                          else sorted(db_dir.rglob("*.hmm")))
        if not hmm_candidates:
            raise RuntimeError("no .hmm file found inside dbAPIS.hmm.zip")
        hmm_path = hmm_candidates[0]
        with open(hmm_path, "rb") as fh:          # HMMER3 files start with "HMMER"
            if not fh.read(5).startswith(b"HMMER"):
                raise RuntimeError(f"{hmm_path.name} is not an HMMER profile database")

        # Best-effort family → anti-defense-system metadata (richer Module 11
        # reporting); its absence only means hits are reported by family name.
        try:
            urllib.request.urlretrieve(f"{base}/family_member_infor.tsv",
                                       db_dir / "family_member_infor.tsv")
        except Exception:  # noqa: BLE001 — optional
            pass

        section_paths.setdefault("counterdefense", {})["db"] = str(hmm_path)
        log_ok(f"  dbAPIS → {hmm_path}")

    def _dl_phagerbpdetect():
        import urllib.request
        log_info("  PhageRBPdetect RBP HMM profiles (~12 MB)")
        db_dir = out / "phagerbpdetect"
        db_dir.mkdir(parents=True, exist_ok=True)
        # Boeckaerts et al. 2022 (Viruses 14:1329) distribute the RBP profile set
        # as a single HMMER3 file in the versioned GitHub repo. hmmsearch reads a
        # plain .hmm directly (no hmmpress needed); Module 12 uses hmmsearch,
        # which is already a dependency (Module 11 / dbAPIS), so no new tool or
        # environment is required.
        base = ("https://raw.githubusercontent.com/dimiboeckaerts/"
                "PhageRBPdetection/main/data")
        hmm_url  = f"{base}/RBPdetect_phageRBPs.hmm"
        hmm_path = db_dir / "RBPdetect_phageRBPs.hmm"
        log_info(f"  Downloading from {hmm_url}")
        urllib.request.urlretrieve(hmm_url, hmm_path)
        with open(hmm_path, "rb") as fh:          # HMMER3 files start with "HMMER"
            if not fh.read(5).startswith(b"HMMER"):
                hmm_path.unlink(missing_ok=True)
                raise RuntimeError(f"{hmm_url} did not return an HMMER profile "
                                   "database (the download location may have moved)")
        section_paths.setdefault("rbp", {})["hmm_db"] = str(hmm_path)
        log_ok(f"  PhageRBPdetect → {hmm_path}")

    def _dl_phastyle():
        log_info("  PhaStyle (ProkBERT lifestyle model, ~100 MB)")
        kv = _install_phastyle(out)
        section_paths.setdefault("lifestyle", {}).update(kv)
        log_ok(f"  PhaStyle → {kv['phastyle_path']}  (model: {kv['phastyle_model']})")

    def _dl_spacepharer():
        import shutil as _sh
        log_info("  SpacePHARER spacer catalogue (spacers_dion_et_al_2021, ~1-2 GB)")
        db_dir = out / "spacepharer_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        query = db_dir / "querySetDB"
        tmp   = db_dir / "tmp_download"
        tmp.mkdir(parents=True, exist_ok=True)
        # SpacePHARER distributes the Dion et al. 2021 spacer sets (with host
        # taxonomy — the CRISPROpenDB data) as a named downloadable DB. The tool
        # embeds the MMseqs2 search core, so no extra dependency is pulled in.
        subprocess.run(["spacepharer", "downloaddb", "spacers_dion_et_al_2021",
                        str(query), str(tmp)], check=True)
        _sh.rmtree(tmp, ignore_errors=True)
        if not query.exists():
            raise RuntimeError("spacepharer downloaddb produced no querySetDB — "
                               "is the `spacepharer` tool installed? "
                               "(conda install -c bioconda spacepharer)")
        db_paths["spacepharer"] = str(query)
        log_ok(f"  SpacePHARER → {query}")

    _dispatch = {
        "checkv": _dl_checkv, "genomad": _dl_genomad, "pharokka": _dl_pharokka,
        "kraken2": _dl_kraken2, "kraken2_viral": _dl_kraken2_viral,
        "taxmyphage": _dl_taxmyphage,
        "dbapis": _dl_dbapis, "phagerbpdetect": _dl_phagerbpdetect,
        "phastyle": _dl_phastyle, "spacepharer": _dl_spacepharer,
    }
    for i, name in enumerate(dbs_to_download, 1):
        log_info(f"  [{i}/{len(dbs_to_download)}] {name}")
        _step(name, _dispatch[name])

    # Write user config from whatever succeeded (merging with any existing one),
    # even on a partial run, so completed downloads are never left unreferenced.
    import yaml
    user_cfg_dir = Path.home() / ".config" / "phageflow"
    user_cfg_dir.mkdir(parents=True, exist_ok=True)
    user_cfg = user_cfg_dir / "config.yaml"

    existing = {}
    if user_cfg.exists():
        with open(user_cfg) as f:
            existing = yaml.safe_load(f) or {}

    if db_paths:
        existing.setdefault("databases", {})
        for db, path_str in db_paths.items():
            existing["databases"][db] = path_str
    # Module-scoped databases live under their own config sections.
    for section, kv in section_paths.items():
        existing.setdefault(section, {})
        for key, path_str in kv.items():
            existing[section][key] = path_str

    if db_paths or section_paths:
        with open(user_cfg, "w") as f:
            yaml.dump(existing, f, default_flow_style=False, sort_keys=False)
        log_ok(f"  Config written → {user_cfg}")

    # ── Summary ──────────────────────────────────────────────────────────────
    log_step("Database setup complete"
             if not failed else "Database setup finished with errors")
    if done:
        log_ok(f"  Installed: {', '.join(done)}")
    if failed:
        log_warn(f"  Failed ({len(failed)}): "
                 + "; ".join(f"{n} ({r})" for n, r in failed))
        log_warn("  Re-run the command with only the failed flag(s) to retry them.")
    if "phastyle" in dict(failed):
        log_info("  Module 09 will fall back to integrase evidence until PhaStyle "
                 "is set up.")
    log_info("  Run: phageflow run --r1 R1.fastq.gz --r2 R2.fastq.gz -o results/")

# ---------------------------------------------------------------------------
# init
# ---------------------------------------------------------------------------

@cli.command("init")
@click.argument("project_dir", type=click.Path())
@click.option("--force", is_flag=True, default=False,
              help="Re-initialize even if project already exists.")
def cmd_init(project_dir, force):
    """Initialize a PhageFlow project directory.

    \b
    Creates:
      PROJECT/
        config/config.yaml      ← copy of default config
        raw/                    ← place your FASTQ files here (auto-detected)
        results/                ← pipeline outputs
        reports/                ← logs, TSVs, HTML reports

    \b
    No samples manifest is needed — PhageFlow discovers FASTQ pairs in raw/.

    \b
    Next steps:
      1. Copy FASTQ files to PROJECT/raw/
      2. Edit PROJECT/config/config.yaml  (databases, threads, hosts …)
      3. phageflow run --project PROJECT --accessions GCF_XXXXXXXX.X
    """
    import shutil as _sh
    from importlib.resources import files as _files

    p = Path(project_dir)

    if (p / "config" / "config.yaml").exists() and not force:
        log_warn(
            f"  {p} already contains a config. "
            "Use --force to re-initialize."
        )
        return

    for sub in ("config", "raw", "work", "reports"):
        (p / sub).mkdir(parents=True, exist_ok=True)

    cfg_dst = p / "config" / "config.yaml"
    _sh.copy(
        str(_files("phageflow.config").joinpath("default_config.yaml")),
        cfg_dst,
    )

    (p / ".phageflow").write_text(f"project_dir: {p.resolve()}\n")

    log_ok(f"Project initialized at {p.resolve()}")
    log_info(f"  Config   : {cfg_dst}")
    log_info(f"  Raw reads: place FASTQ files in {p / 'raw'}/")
    log_info("")
    log_info("  Next steps:")
    log_info(f"    1. Copy FASTQ files to {p / 'raw'}/")
    log_info(f"    2. Edit {cfg_dst}")
    log_info(f"    3. phageflow run --project {p} --accessions GCF_XXXXXXXX.X")


# ---------------------------------------------------------------------------
# status
# ---------------------------------------------------------------------------

@cli.command("status")
@click.option("--project", default=None, type=click.Path(),
              help="Project directory (reads PROJECT/reports/).")
@click.option("-o", "--output-dir", "output_dir", default=None, type=click.Path(),
              help="Base output directory used with `phageflow run -o` (reads DIR/reports/).")
@click.option("--reports-dir", default=None, type=click.Path(),
              help="Explicit reports directory.")
@click.option("--sample-id", default=None)
def cmd_status(project, output_dir, reports_dir, sample_id):
    """Show pipeline status for all samples in a project."""
    from rich.console import Console
    from rich.table import Table
    from phageflow.utils import status as _status

    if reports_dir:
        reports_dir = Path(reports_dir)
    elif output_dir:
        reports_dir = Path(output_dir) / "reports"
    elif project:
        reports_dir = Path(project) / "reports"
    else:
        reports_dir = Path("reports")
    rows = _status.get_all(reports_dir)

    if not rows:
        log_info(f"No pipeline status found in {reports_dir}")
        return

    if sample_id:
        rows = [r for r in rows if r.get("sample_id") == sample_id]

    console = Console()
    table = Table(title="PhageFlow Pipeline Status", show_lines=True)
    table.add_column("Sample",   style="cyan",  min_width=12)
    table.add_column("Module",   style="white", min_width=14)
    table.add_column("Status",   style="bold",  min_width=10)
    table.add_column("Started",  style="dim",   min_width=17)
    table.add_column("Finished", style="dim",   min_width=17)
    table.add_column("Notes",    style="yellow")

    status_colors = {
        "completed": "[bold green]completed[/bold green]",
        "running":   "[bold cyan]running[/bold cyan]",
        "failed":    "[bold red]failed[/bold red]",
        "pending":   "[dim]pending[/dim]",
        "skipped":   "[dim]skipped[/dim]",
    }

    for row in rows:
        status_str = status_colors.get(row.get("status", ""), row.get("status", ""))
        table.add_row(
            row.get("sample_id", ""),
            row.get("module", ""),
            status_str,
            row.get("started_at", ""),
            row.get("finished_at", ""),
            row.get("notes", ""),
        )

    console.print(table)


# ---------------------------------------------------------------------------
# provenance
# ---------------------------------------------------------------------------

@cli.command("provenance")
@common_options
def cmd_provenance(config, workdir, output_dir, reports_dir, threads, force, project):
    """Record software + database versions to reports/provenance.tsv.

    Captures PhageFlow, Python and every external tool's version plus the
    reference-database paths and versions, for reproducible reporting. Run
    automatically at the start of `phageflow run`; this command regenerates
    it on demand (e.g. after updating a tool or database).
    """
    cfg = _load(config, workdir, output_dir, reports_dir, threads, project)
    from phageflow.utils import provenance as _prov
    out = _prov.write(cfg, cfg.reports_dir)
    log_ok(f"  Provenance written: {out}")
    for row in _prov.collect(cfg):
        log_info(f"  {row['category']:9s} {row['name']:20s} {row['value']}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    cli()
