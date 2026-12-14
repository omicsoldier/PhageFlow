"""PhageFlow Module 07 — Phage genome annotation (Pharokka).

Goal: functionally annotate annotation-ready viral genomes using Pharokka's
database-based gene calling and PHROG function assignment.

No assumption is made about the viral family at this stage — the pipeline
handles all phage families including those with non-standard genetic codes.

Pharokka (Bouras et al. 2023, Bioinformatics 39:btac776)
  Gene calling:
    Single-contig mode : PHANOTATE — phage-specific ab initio gene caller
      that models all reading frames simultaneously. Outperforms Prodigal
      on phage genomes with overlapping genes and non-canonical starts.
      McNair et al. 2019 (Bioinformatics 35:4537).
    Multi-contig mode  : prodigal-gv — handles alternative genetic codes
      (code 15 TAG->Gln and code 4 TGA->Trp, both seen in CrAss-like phages)
      automatically. Camargo et al. 2023 (Nat Biotechnol 41:1783).
  Function assignment:
    MMseqs2 vs PHROGs : Phage HMM + Reference database Orthologous Groups.
      Terzian et al. 2021 (Nucleic Acids Res 49:D92).
    PyHMMER vs PHROGs : HMM-based annotation for borderline hits.
      Larralde & Zeller 2023 (Bioinformatics 39:btad419).
  Reorientation:
    dnaapler (single-contig only): reorients circular genome to canonical
      start (large terminase subunit). Ensures consistent genome maps
      and GBK coordinates across samples.
      Bouras et al. 2023 — dnaapler documentation.
  Genetic code:
    Read from genome FASTA header [genetic_code=N] (set by viral_id, which
    propagates geNomad's per-contig prediction). Passed to Pharokka
    --coding_table. Critical for CrAss-like phages, which recode a stop codon:
    code 15 reassigns TAG->Gln and code 4 reassigns TGA->Trp — under the
    default code 11 those codons are read as stop and proteins are truncated.
    Yutin et al. 2021 (Nat Commun 12:1044); code 15 experimentally validated by
    Peters et al. 2022 (mSystems / bioRxiv 2022.01.06.475225).

Visualisation
  Single-contig (complete/circular genomes):
    pharokka_plotter.py — circular genome map (PNG, pyCirclize), colored by
    PHROG category. DPI=600 for publication quality.
  Multi-contig (fragmented/linear genomes):
    pyGenomeViz — linear multi-track figure, one track per contig, drawn
    to scale. Same PHROG color palette as the circular map for consistency.
    Shimoyama 2022 (bioRxiv 2022.11.24.517870).
"""

from __future__ import annotations
import csv
import re
import shutil
import threading
from pathlib import Path

from rich.panel import Panel
from rich.text import Text
from rich.progress import (
    SpinnerColumn, TextColumn,
    BarColumn, MofNCompleteColumn, TimeElapsedColumn,
)

from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_detail, log_ok, log_warn, log_error, console,
    is_compact, is_summary, log_completion, make_progress,
)
from phageflow.utils.tools import (
    require_tools, run_silent, human_size, mkdirs, fasta_stats,
)

STEP  = "07_annotation"
TOOLS = ["pharokka.py"]

# Candidates may be annotated concurrently (see runner `annotate.jobs`). The
# aggregate annotation_summary.tsv is read-modify-written per candidate, so that
# write is serialized to avoid lost rows; the per-candidate Pharokka/plot output
# dirs are disjoint and need no lock.
_SUMMARY_TSV_LOCK = threading.Lock()

# matplotlib's pyplot state machine (used by the pyGenomeViz linear plot) is not
# thread-safe, so concurrent candidates serialize their in-process plotting here.
# The single-contig circular plot runs as a subprocess and is unaffected.
_PLOT_LOCK = threading.Lock()

# ── Circular-plot parameters (single-contig only) ─────────────────────────────
_PLOT_DPI         = "600"
_PLOT_ANNOTATIONS = "1"
_PLOT_LABEL_SIZE  = "8"
_PLOT_INTERVAL    = "5000"

# ── Annotation category sets ──────────────────────────────────────────────────
_UNKNOWN_CATS = frozenset({
    "unknown function", "hypothetical protein", "", "na", "none",
    "unknown", "uncharacterized protein",
})

# ── PHROG color palette (consistent with the circular map) ────────────────────
# Source: PHROG category colours (Terzian et al. 2021).
_PHROG_COLORS: dict[str, str] = {
    "head and packaging":                              "#F0A500",
    "integration and excision":                        "#A020F0",
    "lysis":                                           "#FF4500",
    "moron, auxiliary metabolic and host takeover":    "#228B22",
    "other":                                           "#A9A9A9",
    "tail":                                            "#1E90FF",
    "transcription regulation":                        "#FF69B4",
    "dna, rna and nucleotide metabolism":              "#8B0000",
    "connector":                                       "#20B2AA",
    "unknown function":                                "#D3D3D3",
}

# ── Compact-aware per-candidate status lines ──────────────────────────────────
# In compact mode (several candidates) the per-candidate tool-status lines
# ([Pharokka] OK, circular map, PNG, CDS report, …) are demoted to detail-only
# (VERBOSE): each candidate then shows just its live progress bar and one summary
# line via log_completion. A single-candidate run keeps the full lines at NORMAL.

def _ok(msg: str) -> None:
    (log_detail if is_compact() else log_ok)(msg)


def _info(msg: str) -> None:
    (log_detail if is_compact() else log_info)(msg)


# ── Plot gating (speed: skip the single-threaded plot for lesser candidates) ────

# Recovery tiers that always keep their plot under "top"/"auto" plot modes.
_PLOT_TOP_TIERS = {"complete", "high-quality"}


def _candidate_tier(cfg: Config, sample_id: str, candidate_id: str) -> str:
    """Recovery tier of a candidate from Module 06's rename_map.tsv, or '' when
    unknown (e.g. annotate run standalone without a quality step)."""
    rename_map = cfg.reports("06_quality") / sample_id / "rename_map.tsv"
    if not rename_map.exists():
        return ""
    try:
        with open(rename_map, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if (r.get("candidate_id") or "").strip() == candidate_id:
                    return (r.get("tier") or "").strip()
    except OSError:
        pass
    return ""


def _should_plot(cfg: Config, sample_id: str, candidate_id: str) -> bool:
    """Decide whether to draw this candidate's genome plot.

    ``cfg.annotate.plots``: ``all`` always, ``none`` never, ``top`` only for
    complete/high-quality candidates, ``auto`` (default) = all on a small isolate
    run but top-only on a many-candidate/metagenomic run (``is_summary()``). An
    unknown tier always plots, so a standalone run never silently drops plots."""
    mode = getattr(cfg.annotate, "plots", "auto")
    if mode == "all":
        return True
    if mode == "none":
        return False
    if mode == "auto" and not is_summary():
        return True
    # "top", or "auto" on a many-candidate run → restrict to top-quality tiers.
    tier = _candidate_tier(cfg, sample_id, candidate_id)
    return tier == "" or tier in _PLOT_TOP_TIERS


# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:           Config,
    sample_id:     str,
    genome:        Path,
    force:         bool = False,
    *,
    threads:       int | None = None,
    live_progress: bool = True,
) -> Path:
    """Annotate a single phage candidate genome (Pharokka + plot).

    ``threads`` overrides ``cfg.threads`` for this candidate's Pharokka run (the
    parallel driver passes a per-job share so N concurrent candidates do not
    oversubscribe the CPU). ``live_progress=False`` suppresses the live progress
    widget so concurrent candidates do not fight over the single rich ``Live``
    slot — the per-candidate completion line still prints."""
    require_tools(*TOOLS)

    threads      = cfg.threads if threads is None else max(1, threads)
    genome       = Path(genome)
    candidate_id = genome.stem
    # Read genetic_code from FASTA header [genetic_code=N] written by quality.py.
    # Falls back to cfg.annotate.genetic_code (default 11) if not found.
    # Critical for CrAss-like phages (code 15 TAG->Gln, code 4 TGA->Trp).
    genetic_code = _parse_genetic_code_from_fasta(genome,
                   getattr(cfg.annotate, "genetic_code", 11))

    # Candidate IDs (e.g. {sample}_candidate_001) are numbered per sample, so
    # outputs must be scoped by sample to avoid collisions — and to avoid the
    # skip-if-exists logic reusing another sample's annotation.
    out_dir  = cfg.results(STEP) / sample_id
    rpt_base = cfg.reports(STEP)                           # aggregate TSVs live here
    rpt_dir  = rpt_base / sample_id / candidate_id         # per-candidate CDS report
    log_dir  = cfg.logs_dir(sample_id)                     # consolidated logs
    cdir     = out_dir / candidate_id
    mkdirs(cdir, rpt_base, rpt_dir, log_dir)

    if not is_compact():
        log_step(f"Module 07 — annotation [{candidate_id}]")

    if not genome.exists():
        log_error(f"  Genome not found: {genome}")
        raise FileNotFoundError(genome)

    s     = fasta_stats(genome)
    n_ctg = s["n"]
    mode  = "meta" if n_ctg > 1 else "single"

    do_plot = _should_plot(cfg, sample_id, candidate_id)
    if do_plot:
        plot_strategy = (
            "pharokka plot (circular)"
            if n_ctg == 1
            else f"pyGenomeViz linear ({n_ctg} tracks)"
        )
    else:
        plot_strategy = f"skipped (plots={getattr(cfg.annotate, 'plots', 'auto')})"

    # These per-candidate descriptive lines are hidden at NORMAL in compact mode
    # (several candidates) to keep the console clean — the detail still prints at
    # VERBOSE and lives in the per-candidate reports; a single candidate keeps them.
    _line = log_detail if is_compact() else log_info
    _line(
        f"  Genome   : {human_size(genome)} | {n_ctg} contig(s) | "
        f"largest={s['largest_bp']:,} bp | mode={mode}"
    )
    _line(f"  Genetic code : {genetic_code}")
    _line("  [1/2] Pharokka  : PHANOTATE/prodigal-gv + PHROGs MMseqs2 + PyHMMER")
    _line(f"  [2/2] Plot      : {plot_strategy} from Pharokka GBK")

    pharokka_dir = cdir / "pharokka"
    plots_dir    = cdir / "plots"
    mkdirs(pharokka_dir, plots_dir)

    gbk = pharokka_dir / f"{candidate_id}.gbk"

    tier1: dict = {}

    with make_progress(
        SpinnerColumn(spinner_name="dots2"),
        TextColumn("[bold cyan]{task.description:<60}"),
        BarColumn(bar_width=20, complete_style="cyan", finished_style="green"),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
        transient=True,
        enabled=live_progress,
    ) as progress:
        task = progress.add_task("Initializing...", total=2)

        # 1/2 — Pharokka
        progress.update(task, description="[1/2] Pharokka  — gene calling + PHROG")
        _run_pharokka(cfg, candidate_id, genome, pharokka_dir, gbk,
                      n_ctg, log_dir, force, threads=threads)
        tier1 = _parse_pharokka_per_cds(pharokka_dir, candidate_id)
        if tier1:
            _ok(
                f"  [Pharokka] {tier1['total_cds']} CDS | "
                f"annotated={tier1['annotated']} ({tier1['pct_annotated']}) | "
                f"hypothetical={tier1['hypothetical']} | "
                f"tRNA={tier1['n_trna']} tmRNA={tier1['n_tmrna']} "
                f"CRISPR={tier1['n_crispr']}"
            )
        progress.advance(task)

        # 2/2 — Plot (pharokka circular OR pyGenomeViz linear) — may be skipped
        # for lesser candidates on a many-candidate run (see _should_plot).
        progress.update(task, description=f"[2/2] plot      — {plot_strategy}")
        if do_plot:
            _run_plots(candidate_id, genome, gbk, pharokka_dir, plots_dir,
                       log_dir, n_ctg, force)
        progress.advance(task)

    # ── Build and save per-CDS annotation report ──────────────────────────────
    report_path = rpt_dir / f"{candidate_id}_delta_report.tsv"
    _save_delta_report(candidate_id, sample_id, tier1, report_path)

    # ── Aggregate summary TSV (shared across all candidates) ──────────────────
    # Serialized: concurrent candidates each read-modify-write this one file.
    with _SUMMARY_TSV_LOCK:
        _save_summary_tsv(
            candidate_id, sample_id, genome,
            tier1,
            rpt_base / "annotation_summary.tsv",
        )

    _total = tier1.get("total_cds", 0)
    _final = tier1.get("annotated", 0)
    compact_summary = (f"{_final}/{_total} CDS annotated"
                       if _total else "0 CDS (annotation failed — see log)")
    log_completion(
        candidate_id, compact_summary,
        lambda: _print_completion_panel(
            candidate_id, gbk, pharokka_dir, plots_dir, tier1, n_ctg),
        warn=(_total == 0),
    )

    return gbk

# ── Genetic code parser ──────────────────────────────────────────────────────

def _parse_genetic_code_from_fasta(genome: Path, default: int = 11) -> int:
    """Read genetic_code from FASTA header written by quality.py.

    quality.py writes headers like:
        >{sample}_candidate_001 [genetic_code=15] [topology=DTR] ...

    Returns the integer genetic code, or default (11) if not found.
    Genetic code 15: TAG=Gln (CrAss-like phages; Yutin et al. 2021).
    Genetic code 4:  TGA=Trp (CrAss-like phages and some mitochondria/Mycoplasma).
    Genetic code 11: standard bacterial/phage (default).
    """
    if not genome.exists():
        return default
    with open(genome) as f:
        for line in f:
            if line.startswith(">"):
                m = re.search(r"\[genetic_code=(\d+)\]", line)
                if m:
                    try:
                        return int(m.group(1))
                    except ValueError:
                        pass
                break
    return default


# ── GBK feature counter ──────────────────────────────────────────────────────────

def _count_noncds_features_gbk(gbk_path: Path) -> tuple[int, int, int]:
    """Count tRNA, tmRNA and CRISPR features from GBK file.

    Reads feature type lines (e.g. "     tRNA            ...") directly
    from the GBK flat file. More reliable than parsing cds_functions.tsv
    which may have wrong counts in some Pharokka versions.

    Returns (n_trna, n_tmrna, n_crispr)
    """
    if not gbk_path or not gbk_path.exists():
        return 0, 0, 0
    n_trna = n_tmrna = n_crispr = 0
    with open(gbk_path, errors="replace") as f:
        for line in f:
            stripped = line.strip()
            if stripped.startswith("tRNA ") or stripped == "tRNA":
                # Feature type line: "     tRNA            location"
                if line.startswith("     tRNA ") or line.startswith("     tRNA\t"):
                    n_trna += 1
            elif line.startswith("     tmRNA ") or line.startswith("     tmRNA\t"):
                n_tmrna += 1
            elif line.startswith("     repeat_region") and "CRISPR" in line:
                n_crispr += 1
    return n_trna, n_tmrna, n_crispr


# ── Step 1: Pharokka ──────────────────────────────────────────────────────────

def _run_pharokka(cfg, candidate_id, genome, pharokka_dir, gbk_out,
                  n_ctg, log_dir, force, *, threads=None):
    if gbk_out.exists() and gbk_out.stat().st_size > 0 and not force:
        _info("  [Pharokka] already exists — skipping  (--force to re-run)")
        return

    pharokka_db = cfg.databases.pharokka
    if not pharokka_db.exists():
        log_warn(f"  [Pharokka] database not found: {pharokka_db}")

    # genetic_code: read from genome FASTA header [genetic_code=N].
    # Default 11 (standard); CrAss-like use code 15 (TAG=Gln) or 4 (TGA=Trp).
    genetic_code = _parse_genetic_code_from_fasta(genome,
                   getattr(cfg.annotate, "genetic_code", 11))

    # --locustag is set equal to the contig id (candidate_id) so CDS ids follow
    # the canonical "{contig}_CDS_NNNN" convention and stay consistent with the
    # contig LOCUS/record.id across every downstream module (08/09/11/12) that
    # joins per-CDS tables on the locus tag. (In meta mode Pharokka ignores
    # --locustag and already uses "{contig}_CDS_NNNN".)
    base_cmd = [
        "pharokka.py",
        "-i",        str(genome),
        "-o",        str(pharokka_dir),
        "-d",        str(pharokka_db),
        "-p",        candidate_id,
        "--threads", str(cfg.threads if threads is None else threads),
        "--coding_table", str(genetic_code),
        "--locustag", candidate_id,
        "--force",
    ]
    log_file = log_dir / f"{candidate_id}_pharokka.log"

    if n_ctg > 1:
        # --meta: prodigal-gv gene caller; --meta_hmm for PyHMMER in meta mode
        # --dnaapler is NOT added: it only works with --single (single contig)
        # and would fail or be silently ignored in meta mode
        _info(
            f"  [Pharokka] mode=meta ({n_ctg} contigs) | "
            f"gene caller=prodigal-gv | MMseqs2 + PyHMMER (--meta_hmm)"
        )
        try:
            run_silent(base_cmd + ["-m", "--meta_hmm"], log_file=log_file)
            _ok("  [Pharokka] OK")
        except Exception as e:
            log_warn(f"  [Pharokka] warning: {e}")
        return

    # Single contig: --dnaapler reorients the genome to a canonical origin
    # (terminase large subunit). On genome fragments that lack that anchor,
    # `dnaapler phage` exits non-zero and aborts Pharokka entirely — producing
    # 0 CDS and cascading to empty Modules 09/11. Reorientation is purely
    # cosmetic, so we *probe* with it (check=False, so the expected non-zero
    # exit does not raise or print an alarming WARN — the detail is in the log)
    # and quietly fall back to a plain run when it is not applicable. This is a
    # routine, fully-handled condition for fragments, hence INFO not WARN.
    _info("  [Pharokka] mode=single | gene caller=PHANOTATE | MMseqs2 + PyHMMER")
    probe = run_silent(base_cmd + ["--dnaapler"], log_file=log_file, check=False)
    if getattr(probe, "returncode", 0) == 0:
        _ok("  [Pharokka] OK")
        return

    _info("  [Pharokka] reorientation (--dnaapler) not applicable "
          "(no terminase anchor — likely a fragment); annotating without it")
    result = run_silent(base_cmd, log_file=log_file, check=False)
    if getattr(result, "returncode", 0) == 0:
        _ok("  [Pharokka] OK (reorientation skipped)")
    else:
        log_warn(f"  [Pharokka] non-zero exit "
                 f"({getattr(result, 'returncode', '?')}) — see {log_file}")


# ── Step 2: Plot ──────────────────────────────────────────────────────────────

def _run_plots(
    candidate_id: str,
    genome:       Path,
    gbk:          Path,
    pharokka_dir: Path,
    plots_dir:    Path,
    log_dir:      Path,
    n_ctg:        int,
    force:        bool,
) -> None:
    """
    Route to the appropriate genome visualisation tool.

    Single-contig (n_ctg == 1):
        pharokka_plotter.py — circular map (PNG, pyCirclize) built from the
        Pharokka output directory.

    Multi-contig (n_ctg > 1):
        pyGenomeViz — single linear figure with one track per contig drawn
        to scale, colored by PHROG category (same palette as the circular map).
        Rationale: one figure with n tracks is more informative for fragmented
        assemblies than n separate circular maps.
        Reference: Shimoyama 2022, bioRxiv 2022.11.24.517870
    """
    existing = list(plots_dir.glob("*.png")) + list(plots_dir.glob("*.svg"))
    if existing and not force:
        _info(f"  [plot] already exists ({len(existing)} file(s)) — skipping")
        return

    if not gbk.exists():
        log_warn("  [plot] skipped — Pharokka GBK not found")
        return

    if n_ctg == 1:
        # Subprocess (pharokka_plotter.py) — safe to run concurrently.
        produced = _run_pharokka_plot_single(candidate_id, genome, pharokka_dir,
                                              plots_dir, log_dir)
        if not produced:
            # The circular plotter can fail on genomes with no plottable CDS;
            # render a linear figure from the same GBK so the candidate still
            # gets a plot. In-process matplotlib → serialize across candidates.
            with _PLOT_LOCK:
                _run_pygenomeviz_multi(candidate_id, gbk, plots_dir, log_dir, n_ctg)
    else:
        # In-process matplotlib — serialize across concurrent candidates.
        with _PLOT_LOCK:
            _run_pygenomeviz_multi(candidate_id, gbk, plots_dir, log_dir, n_ctg)


def _run_pharokka_plot_single(
    candidate_id: str,
    genome:       Path,
    pharokka_dir: Path,
    plots_dir:    Path,
    log_dir:      Path,
) -> None:
    """
    pharokka_plotter.py for single-contig complete/circular genomes.

    The plotter reads the Pharokka output from -o/-p and writes
    ``{plot_name}.png`` into that directory; the PNG is then moved into
    ``plots_dir``. Produces a single publication-quality circular map (PNG).

    Reference: Bouras et al. 2023, Bioinformatics 39:btac776 (pyCirclize).
    """
    _info(
        f"  [pharokka plot] single-contig circular map | "
        f"prefix: {candidate_id}"
    )
    cmd = [
        "pharokka_plotter.py",
        "-i",            str(genome),
        "-n",            candidate_id,
        "-o",            str(pharokka_dir),
        "-p",            candidate_id,
        "--dpi",         _PLOT_DPI,
        "--annotations", _PLOT_ANNOTATIONS,
        "--label_size",  _PLOT_LABEL_SIZE,
        "--interval",    _PLOT_INTERVAL,
        "-f",   # --force: overwrite existing output
    ]
    try:
        run_silent(cmd, log_file=log_dir / f"{candidate_id}_plot.log")
    except Exception as e:
        # pharokka_plotter.py crashes on genomes it cannot build a circular map
        # for — e.g. np.quantile over an empty gene-length list when the contig
        # has no plottable CDS (common for tiny Microviridae/CRESS). This is not
        # fatal: the caller falls back to the linear renderer, so log at detail.
        log_detail(f"  [pharokka plot] circular map unavailable "
                   f"({type(e).__name__}) — using linear fallback")
        return False
    # pharokka_plotter writes {plot_name}.png into the pharokka output dir;
    # move it next to the other plots so bundle.py finds it under plots/.
    src = pharokka_dir / f"{candidate_id}.png"
    if not src.exists():
        # Fall back to any new PNG the plotter produced in the output dir.
        pngs = sorted(pharokka_dir.glob("*.png"))
        src = pngs[0] if pngs else src
    if src.exists():
        dest = plots_dir / f"{candidate_id}.png"
        shutil.move(str(src), str(dest))
        _ok(f"  [pharokka plot] 1 PNG → {plots_dir}")
        return True
    log_detail("  [pharokka plot] no PNG produced — using linear fallback")
    return False


def _run_pygenomeviz_multi(
    candidate_id: str,
    gbk:         Path,
    plots_dir:   Path,
    log_dir:     Path,
    n_ctg:       int,
) -> None:
    """
    pyGenomeViz linear figure for multi-contig (fragmented) genomes.

    One horizontal track per contig, drawn to scale. CDS colored by PHROG
    category (/product) using the same palette as the circular map. tRNA and
    tmRNA marked with a distinct color. A shared legend is added at the bottom.

    Reference: Shimoyama 2022, bioRxiv 2022.11.24.517870
    """
    _info(
        f"  [pyGenomeViz] multi-contig linear map | {n_ctg} tracks | "
        f"input: {gbk.name}"
    )
    out_png = plots_dir / f"{candidate_id}_linear.png"
    out_svg = plots_dir / f"{candidate_id}_linear.svg"

    try:
        from Bio import SeqIO
        from pygenomeviz import GenomeViz
        import matplotlib.patches as mpatches
        import matplotlib.pyplot as plt

        records = list(SeqIO.parse(str(gbk), "genbank"))
        if not records:
            log_warn("  [pyGenomeViz] no records found in Pharokka GBK")
            return

        gv = GenomeViz(
            fig_width           = 16,
            fig_track_height    = 0.5,
            track_align_type    = "left",
            feature_track_ratio = 0.3,
        )

        for rec in records:
            track = gv.add_feature_track(
                name      = rec.id,
                segments  = len(rec.seq),
                labelsize = 8,
            )
            for feat in rec.features:
                if feat.type == "CDS":
                    product = feat.qualifiers.get(
                        "product", ["unknown function"]
                    )[0].lower()
                    color = next(
                        (v for k, v in _PHROG_COLORS.items() if k in product),
                        _PHROG_COLORS["unknown function"],
                    )
                    track.add_features(feat, color=color, linewidth=0.3)

                elif feat.type in ("tRNA", "tmRNA"):
                    track.add_features(
                        feat,
                        color     = "#000000",
                        linewidth = 0.8,
                    )

        # Build figure and add shared legend
        fig = gv.plotfig()
        legend_handles = [
            mpatches.Patch(color=color, label=cat.title())
            for cat, color in _PHROG_COLORS.items()
        ] + [
            mpatches.Patch(color="#000000", label="tRNA / tmRNA"),
        ]
        fig.legend(
            handles        = legend_handles,
            loc            = "lower center",
            ncol           = 3,
            fontsize       = 7,
            frameon        = False,
            bbox_to_anchor = (0.5, -0.02),
        )
        fig.savefig(str(out_png), dpi=int(_PLOT_DPI), bbox_inches="tight")
        fig.savefig(str(out_svg),                     bbox_inches="tight")
        plt.close(fig)
        _ok(f"  [pyGenomeViz] 2 file(s) → {plots_dir}  (PNG + SVG)")

    except Exception as e:
        log_warn(f"  [pyGenomeViz] warning: {e}")

# ── Per-CDS TSV parser ────────────────────────────────────────────────────────

def _parse_pharokka_per_cds(pharokka_dir: Path, candidate_id: str) -> dict:
    """
    Parse Pharokka per-CDS data from:
      {prefix}_cds_final_merged_output.tsv  — per-CDS MMseqs2/PyHMMER hits
      {prefix}_cds_functions.tsv            — per-category/feature counts

    The locus_tag column may be named 'locus_tag', 'gene', or 'ID'
    depending on the Pharokka version. All variants are tried in order.

    Reference: Bouras et al. 2023, Bioinformatics 39:btac776
    """
    merged_tsv  = pharokka_dir / f"{candidate_id}_cds_final_merged_output.tsv"

    # Candidate column names for the locus identifier (version-dependent)
    _LOCUS_COLS = ("gene", "locus_tag", "ID", "id", "seq_id")  # Pharokka uses "gene" column

    cds_rows: list[dict] = []
    locus_col: str = "locus_tag"   # default; will be resolved below

    if merged_tsv.exists():
        with open(merged_tsv, newline="") as f:
            reader  = csv.DictReader(f, delimiter="\t")
            headers = reader.fieldnames or []
            # Resolve actual locus column name from file headers
            locus_col = next(
                (c for c in _LOCUS_COLS if c in headers),
                _LOCUS_COLS[0],
            )
            cds_rows = list(reader)

    # Normalise all rows so downstream code can always use "locus_tag"
    if locus_col != "locus_tag":
        for row in cds_rows:
            row["locus_tag"] = row.get(locus_col, "")

    total     = len(cds_rows)
    annotated = sum(
        1 for r in cds_rows
        if r.get("annot", "").strip().lower() not in _UNKNOWN_CATS
        and r.get("annot", "").strip() != ""
    )
    hypo = total - annotated
    pct  = f"{annotated / total * 100:.1f}%" if total else "0.0%"

    # Count non-CDS features from GBK (more reliable than cds_functions.tsv)
    gbk_path = pharokka_dir / f"{candidate_id}.gbk"
    n_trna, n_tmrna, n_crispr = _count_noncds_features_gbk(gbk_path)

    return {
        "total_cds":     total,
        "annotated":     annotated,
        "hypothetical":  hypo,
        "pct_annotated": pct,
        "n_trna":        n_trna,
        "n_tmrna":       n_tmrna,
        "n_crispr":      n_crispr,
        "cds_rows":      cds_rows,
    }

def _save_delta_report(
    candidate_id: str,
    sample_id:    str,
    tier1:        dict,
    path:         Path,
) -> None:
    """
    Write a per-CDS annotation report from the Pharokka merged table.

    annotated:
        "yes" — Pharokka gave a non-hypothetical annotation
        "no"  — hypothetical / unknown function
    """
    rows: list[dict] = []
    for r in tier1.get("cds_rows", []):
        locus = r.get("locus_tag", "").strip()
        if not locus:
            continue
        annot = r.get("annot", "").strip()
        annotated = "yes" if (annot.lower() not in _UNKNOWN_CATS and annot != "") else "no"
        rows.append({
            "candidate_id": candidate_id,
            "locus_tag":    locus,
            "annot":        annot,
            "phrog":        r.get("phrog",    ""),
            "category":     r.get("category", ""),
            "vfdb_hit":     r.get("vfdb_hit", ""),
            "card_hit":     r.get("card_hit", ""),
            "annotated":    annotated,
        })

    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=_DELTA_HEADERS, delimiter="\t", extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)

    _ok(f"  [CDS report] → {path.name}")

# ── Rich display helpers ──────────────────────────────────────────────────────

def _print_completion_panel(
    candidate_id:  str,
    gbk:           Path,
    pharokka_dir:  Path,
    plots_dir:     Path,
    tier1:         dict,
    n_ctg:         int,
) -> None:
    total = tier1.get("total_cds",  0)
    p1    = tier1.get("annotated",  0)
    hypo  = max(0, total - p1)
    plots = list(plots_dir.glob("*.png")) + list(plots_dir.glob("*.svg"))

    plot_mode = "circular" if n_ctg == 1 else f"linear, {n_ctg} contigs"

    text = Text()
    text.append("Annotation (per-CDS TSV):\n", style="bold")
    text.append(
        f"  Pharokka         : {p1:>4}/{total} "
        f"({tier1.get('pct_annotated','?')}) | "
        f"tRNA={tier1.get('n_trna',0)} "
        f"tmRNA={tier1.get('n_tmrna',0)} "
        f"CRISPR={tier1.get('n_crispr',0)}\n",
        style="cyan",
    )
    text.append(
        f"  Still unknown    : {hypo:>4}/{total}\n\n",
        style="dim white",
    )
    text.append("GBK            : ", style="dim white")
    text.append(str(gbk) + "\n", style="white")

    text.append("GFF            : ", style="dim white")
    text.append(
        str(pharokka_dir / f"{candidate_id}.gff") + "\n",
        style="white",
    )
    text.append("Plots          : ", style="dim white")
    text.append(
        f"{plots_dir}  ({len(plots)} · {plot_mode})\n",
        style="white",
    )

    console.print(Panel(
        text,
        title=f"[bold cyan]Annotation complete — {candidate_id}[/bold cyan]",
        border_style="cyan",
        padding=(0, 2),
    ))

# ── Per-CDS report headers ─────────────────────────────────────────────────────

_DELTA_HEADERS = [
    "candidate_id", "locus_tag",
    "annot", "phrog", "category", "vfdb_hit", "card_hit",
    "annotated",
]

# ── Aggregate summary TSV ─────────────────────────────────────────────────────

_SUMMARY_HEADERS = [
    "candidate_id", "sample_id", "genome_bp",
    "total_cds",
    "n_trna", "n_tmrna", "n_crispr",
    "annotated", "pct_annotated", "hypothetical",
]

def _save_summary_tsv(
    candidate_id: str,
    sample_id:    str,
    genome:       Path,
    tier1:        dict,
    path:         Path,
) -> None:
    """Append or update the aggregate annotation_summary.tsv."""
    # Keyed by (sample_id, candidate_id): candidate numbering restarts per sample.
    rows: dict[tuple[str, str], dict] = {}
    if path.exists():
        with open(path) as f:
            old_hdrs = f.readline().rstrip("\n").split("\t")
            for line in f:
                cols = line.rstrip("\n").split("\t")
                if cols and cols[0]:
                    row = dict(zip(old_hdrs, cols))
                    rows[(row.get("sample_id", ""), row.get("candidate_id", cols[0]))] = row

    s     = fasta_stats(genome)
    total = tier1.get("total_cds",  0)
    p1    = tier1.get("annotated",  0)
    hypo  = max(0, total - p1)

    rows[(sample_id, candidate_id)] = {
        "candidate_id":       candidate_id,
        "sample_id":          sample_id,
        "genome_bp":          str(s.get("total_bp", 0)),
        "total_cds":          str(total),
        "n_trna":             str(tier1.get("n_trna",    0)),
        "n_tmrna":            str(tier1.get("n_tmrna",   0)),
        "n_crispr":           str(tier1.get("n_crispr",  0)),
        "annotated":          str(p1),
        "pct_annotated":      tier1.get("pct_annotated", ""),
        "hypothetical":       str(hypo),
    }

    with open(path, "w") as f:
        f.write("\t".join(_SUMMARY_HEADERS) + "\n")
        for row in rows.values():
            f.write(
                "\t".join(row.get(h, "") for h in _SUMMARY_HEADERS) + "\n"
            )
