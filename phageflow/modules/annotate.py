"""PhageFlow Module 07 — Phage genome annotation (Pharokka → Phold).

Goal: functionally annotate annotation-ready viral genomes using a
three-tier pipeline that combines database-based gene calling,
structure-informed protein function prediction, and synteny-based
prediction of the proteins left hypothetical by the first two tiers.

No assumption is made about the viral family at this stage — the pipeline
handles all phage families including those with non-standard genetic codes.

Tier 1: Pharokka (Bouras et al. 2023, Bioinformatics 39:btac776)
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
    --genetic_code. Critical for CrAss-like phages, which recode a stop codon:
    code 15 reassigns TAG->Gln and code 4 reassigns TGA->Trp — under the
    default code 11 those codons are read as stop and proteins are truncated.
    Yutin et al. 2021 (Nat Commun 12:1044); code 15 experimentally validated by
    Peters et al. 2022 (mSystems / bioRxiv 2022.01.06.475225).

Tier 2: Phold (Bouras et al. 2025, bioRxiv)
  Structure-informed annotation of hypothetical proteins using:
    ProstT5       : protein language model generating 3Di structural tokens
                    from amino acid sequence (no AlphaFold required).
                    Heinzinger et al. 2023 (Bioinformatics 39:btad436).
    Foldseek      : ultra-fast structure alignment against PHROGs-3D, CARD,
                    VFDB, DefenseFinder, and NetFlax databases.
                    van Kempen et al. 2024 (Nat Biotechnol 42:243).
    --hyps        : only re-annotates hypothetical proteins from Pharokka.
                    Conserves compute; does not overwrite confident Pharokka
                    annotations.
    --finetune    : phage-finetuned ProstT5 model improves 3Di token quality
                    for phage proteins vs the base model.
  annotation_confidence: high / medium / low — primary quality indicator.
  Delta logic: Phold upgrade = Pharokka hypothetical → non-hypothetical product.

Visualisation
  Single-contig (complete/circular genomes):
    phold plot — circular genome map (PNG + SVG), colored by PHROG category.
    DPI=600 for publication quality.
  Multi-contig (fragmented/linear genomes):
    pyGenomeViz — linear multi-track figure, one track per contig, drawn
    to scale. Same PHROG color palette as phold plot for consistency.
    Shimoyama 2022 (bioRxiv 2022.11.24.517870).
"""

from __future__ import annotations
import csv
import re
from pathlib import Path
from typing import Optional

from rich.panel import Panel
from rich.text import Text
from rich.progress import (
    Progress, SpinnerColumn, TextColumn,
    BarColumn, MofNCompleteColumn, TimeElapsedColumn,
)

from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_ok, log_warn, log_error, console,
    is_compact, log_completion,
)
from phageflow.utils.tools import (
    require_tools, run_silent, human_size, mkdirs, fasta_stats,
)

STEP  = "07_annotation"
TOOLS = ["pharokka.py", "phold"]

# ── Phold parameters ──────────────────────────────────────────────────────────
_PHOLD_SENSITIVITY = "9.5"   # default in phold; explicit for reproducibility
_PHOLD_EVALUE      = "1e-3"  # phold default
_PHOLD_CARD_EVALUE = "1e-3"  # phold default

# ── phold plot parameters (single-contig only) ────────────────────────────────
_PLOT_DPI         = "600"
_PLOT_ANNOTATIONS = "1"
_PLOT_LABEL_SIZE  = "8"
_PLOT_INTERVAL    = "5000"

# ── Annotation category sets ──────────────────────────────────────────────────
_UNKNOWN_CATS = frozenset({
    "unknown function", "hypothetical protein", "", "na", "none",
    "unknown", "uncharacterized protein",
})

# ── Phold confidence tiers ────────────────────────────────────────────────────
_PHOLD_HIGH_CONF   = "high"
_PHOLD_MEDIUM_CONF = "medium"
_PHOLD_LOW_CONF    = "low"

# ── PHROG color palette (consistent with phold plot) ─────────────────────────
# Source: phold colour scheme / PHROG category colours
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

# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:       Config,
    sample_id: str,
    genome:    Path,
    force:     bool = False,
) -> Path:
    """Annotate a single phage candidate genome (Pharokka → Phold + plot)."""
    require_tools(*TOOLS)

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
    rpt_dir  = rpt_base / sample_id / candidate_id         # per-candidate delta report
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

    use_gpu    = getattr(cfg.annotate, "phold_gpu",           True)
    gpu_tag    = "--foldseek_gpu" if use_gpu else "--cpu"

    plot_strategy = (
        "phold plot (circular)"
        if n_ctg == 1
        else f"pyGenomeViz linear ({n_ctg} tracks)"
    )

    log_info(
        f"  Genome   : {human_size(genome)} | {n_ctg} contig(s) | "
        f"largest={s['largest_bp']:,} bp | mode={mode}"
    )
    log_info(f"  Genetic code : {genetic_code}")
    log_info("  [1/3] Pharokka  : PHANOTATE/prodigal-gv + PHROGs MMseqs2 + PyHMMER")
    log_info(f"  [2/3] Phold     : ProstT5 + Foldseek --hyps {gpu_tag} (s={_PHOLD_SENSITIVITY})")
    log_info(f"  [3/3] Plot      : {plot_strategy} from Phold GBK")

    pharokka_dir = cdir / "pharokka"
    phold_dir    = cdir / "phold"
    plots_dir    = cdir / "plots"
    mkdirs(pharokka_dir, phold_dir, plots_dir)

    gbk_pharokka = pharokka_dir / f"{candidate_id}.gbk"
    gbk_phold    = phold_dir    / f"{candidate_id}.gbk"

    tier1: dict = {}
    tier2: dict = {}

    with Progress(
        SpinnerColumn(spinner_name="dots2"),
        TextColumn("[bold cyan]{task.description:<60}"),
        BarColumn(bar_width=20, complete_style="cyan", finished_style="green"),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
        console=console,
        transient=True,
    ) as progress:
        task = progress.add_task("Initializing...", total=3)

        # 1/3 — Pharokka
        progress.update(task, description="[1/3] Pharokka  — gene calling + PHROG")
        _run_pharokka(cfg, candidate_id, genome, pharokka_dir, gbk_pharokka,
                      n_ctg, log_dir, force)
        tier1 = _parse_pharokka_per_cds(pharokka_dir, candidate_id)
        if tier1:
            log_ok(
                f"  [Tier 1 Pharokka] {tier1['total_cds']} CDS | "
                f"annotated={tier1['annotated']} ({tier1['pct_annotated']}) | "
                f"hypothetical={tier1['hypothetical']} | "
                f"tRNA={tier1['n_trna']} tmRNA={tier1['n_tmrna']} "
                f"CRISPR={tier1['n_crispr']}"
            )
        progress.advance(task)

        # 2/3 — Phold
        progress.update(task, description="[2/3] Phold     — structure-based upgrade")
        _run_phold(cfg, candidate_id, gbk_pharokka, phold_dir, gbk_phold,
                   log_dir, force)
        tier2 = _parse_phold_per_cds(phold_dir, candidate_id, tier1)
        if tier2:
            cum = tier1.get("annotated", 0) + tier2["upgraded"]
            tot = tier1.get("total_cds", 0)
            pct = f"{cum / tot * 100:.1f}%" if tot else "?"
            log_ok(
                f"  [Tier 2 Phold] Δ+{tier2['upgraded']} upgraded | "
                f"high={tier2['high_conf']} medium={tier2['medium_conf']} "
                f"low={tier2['low_conf']} | cumulative {cum}/{tot} ({pct})"
            )
            _validate_noncds_in_phold(gbk_pharokka, gbk_phold, tier1)
        progress.advance(task)

        # 3/3 — Plot (phold circular OR pyGenomeViz linear)
        progress.update(task, description=f"[3/3] plot      — {plot_strategy}")
        _run_plots(candidate_id, gbk_phold, plots_dir, log_dir, n_ctg, force)
        progress.advance(task)

    # ── Build and save per-CDS delta report ───────────────────────────────────
    delta_path = rpt_dir / f"{candidate_id}_delta_report.tsv"
    _save_delta_report(
        candidate_id, sample_id,
        tier1, tier2,
        delta_path,
    )

    # ── Aggregate summary TSV (shared across all candidates) ──────────────────
    _save_summary_tsv(
        candidate_id, sample_id, genome,
        tier1, tier2,
        rpt_base / "annotation_summary.tsv",
    )

    _total = tier1.get("total_cds", 0)
    _final = tier1.get("annotated", 0) + tier2.get("upgraded", 0)
    compact_summary = (f"{_final}/{_total} CDS annotated"
                       if _total else "0 CDS (annotation failed — see log)")
    log_completion(
        candidate_id, compact_summary,
        lambda: _print_completion_panel(
            candidate_id, gbk_phold, pharokka_dir, plots_dir,
            tier1, tier2, n_ctg),
        warn=(_total == 0),
    )

    if not is_compact():
        log_step(f"Module 07 completed ✓  [{candidate_id}]")
        log_ok(f"  GBK (Phold)     : {gbk_phold}")
        log_ok(f"  Delta report    : {delta_path}")
        log_ok(
            f"  GFF             : "
            f"{pharokka_dir / (candidate_id + '.gff')}"
        )

    return gbk_phold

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
                if line.startswith("     tRNA ") or line.startswith("     tRNA	"):
                    n_trna += 1
            elif line.startswith("     tmRNA ") or line.startswith("     tmRNA	"):
                n_tmrna += 1
            elif line.startswith("     repeat_region") and "CRISPR" in line:
                n_crispr += 1
    return n_trna, n_tmrna, n_crispr


# ── Step 1: Pharokka ──────────────────────────────────────────────────────────

def _run_pharokka(cfg, candidate_id, genome, pharokka_dir, gbk_out,
                  n_ctg, log_dir, force):
    if gbk_out.exists() and gbk_out.stat().st_size > 0 and not force:
        log_info("  [Pharokka] already exists — skipping  (--force to re-run)")
        return

    pharokka_db = cfg.databases.pharokka
    if not pharokka_db.exists():
        log_warn(f"  [Pharokka] database not found: {pharokka_db}")

    # genetic_code: read from genome FASTA header [genetic_code=N].
    # Passed via caller (run()) as parameter.
    # Default 11 (standard); CrAss-like use code 15 (TAG=Gln) or 4 (TGA=Trp).
    genetic_code = _parse_genetic_code_from_fasta(genome,
                   getattr(cfg.annotate, "genetic_code", 11))

    # --locustag MUST equal the contig id (candidate_id).
    #
    # Pharokka uses --locustag verbatim as the CDS id prefix, producing CDS ids
    # of the form "{locustag}_CDS_NNNN", and leaves the contig LOCUS/record.id
    # as the input FASTA header (== candidate_id). Phold then reads the contig
    # from record.id and the CDS id from the GFF "ID" qualifier and joins them
    # as "{contig}:{cds_id}". If the locustag diverges from the contig id (an
    # earlier version uppercased + stripped separators + truncated to 8 chars,
    # e.g. "uce01_001" → "UCE0100"), Phold's internal 3Di/foldseek path mangles
    # the contig name (observed: "uce01_001" → "e01_001", dropping exactly
    # len(contig) − len(locustag) = 2 leading chars), which crashes topfunction
    # with a KeyError. Keeping locustag == candidate_id yields the canonical
    # "{contig}:{contig}_CDS_NNNN" convention Phold is built around and removes
    # the divergence entirely. (In meta mode, below, Pharokka ignores --locustag
    # and already uses "{contig}_CDS_NNNN", so multi-contig drafts are unaffected.)
    base_cmd = [
        "pharokka.py",
        "-i",        str(genome),
        "-o",        str(pharokka_dir),
        "-d",        str(pharokka_db),
        "-p",        candidate_id,
        "--threads", str(cfg.threads),
        "--coding_table", str(genetic_code),
        "--locustag", candidate_id,
        "--force",
    ]
    log_file = log_dir / f"{candidate_id}_pharokka.log"

    if n_ctg > 1:
        # --meta: prodigal-gv gene caller; --meta_hmm for PyHMMER in meta mode
        # --dnaapler is NOT added: it only works with --single (single contig)
        # and would fail or be silently ignored in meta mode
        log_info(
            f"  [Pharokka] mode=meta ({n_ctg} contigs) | "
            f"gene caller=prodigal-gv | MMseqs2 + PyHMMER (--meta_hmm)"
        )
        try:
            run_silent(base_cmd + ["-m", "--meta_hmm"], log_file=log_file)
            log_ok("  [Pharokka] OK")
        except Exception as e:
            log_warn(f"  [Pharokka] warning: {e}")
        return

    # Single contig: --dnaapler reorients the genome to a canonical origin
    # (terminase large subunit). On genome fragments that lack that anchor,
    # `dnaapler phage` exits non-zero and aborts Pharokka entirely — producing
    # 0 CDS and cascading to empty Modules 09/11. Reorientation is cosmetic, so
    # retry once without it rather than lose the whole annotation for a fragment.
    log_info("  [Pharokka] mode=single | gene caller=PHANOTATE | MMseqs2 + PyHMMER")
    try:
        run_silent(base_cmd + ["--dnaapler"], log_file=log_file)
        log_ok("  [Pharokka] OK")
        return
    except Exception as e:
        log_warn(f"  [Pharokka] reorientation (--dnaapler) failed ({e}) — "
                 "retrying without it (likely a genome fragment with no terminase)")

    try:
        run_silent(base_cmd, log_file=log_file)
        log_ok("  [Pharokka] OK (reorientation skipped)")
    except Exception as e:
        log_warn(f"  [Pharokka] warning: {e}")

# ── Step 2: Phold ─────────────────────────────────────────────────────────────

def _idx_to_letters(i: int, width: int = 4) -> str:
    """Encode a 0-based index as a fixed-width lowercase-letter string
    (0 -> 'aaaa', 1 -> 'aaab', ...). Letters only, so the result can never be
    mistaken for an accession-like identifier."""
    s = ""
    for _ in range(width):
        s = chr(ord("a") + (i % 26)) + s
        i //= 26
    return s


def _contig_alias_map(real_ids: list) -> dict:
    """Map each real contig id to a Foldseek-safe alias 'pfctg<letters>'.

    Phold forms a per-CDS Foldseek query id as '{contig}:{cds}'. Foldseek
    mangles that id when the contig name looks accession-like (letters + digits
    + underscores, e.g. 'uce01_001'), dropping leading characters
    ('uce01_001' -> 'e01_001') and crashing Phold's topfunction with a KeyError.
    A plain lowercase-letter token with no digits or separators is safe. Aliases
    are unique, so restoring the real id in Phold's outputs is an unambiguous
    textual substitution."""
    return {rid: "pfctg" + _idx_to_letters(i) for i, rid in enumerate(real_ids)}


def _gpu_available() -> bool:
    """True when an NVIDIA GPU is actually usable on this machine.

    Checks torch CUDA first (Phold's own runtime) and falls back to probing
    nvidia-smi, so a CPU-only machine never wastes a failed --foldseek_gpu
    attempt. Any detection error is treated as "no GPU"."""
    try:
        import torch  # Phold depends on torch, so it is importable here
        if torch.cuda.is_available():
            return True
    except Exception:
        pass
    from shutil import which
    if which("nvidia-smi"):
        import subprocess
        try:
            subprocess.run(["nvidia-smi"], capture_output=True, timeout=10, check=True)
            return True
        except Exception:
            return False
    return False


def _run_phold(cfg, candidate_id, input_gbk, phold_dir, gbk_out, log_dir, force):
    if gbk_out.exists() and gbk_out.stat().st_size > 0 and not force:
        log_info("  [Phold] already exists — skipping  (--force to re-run)")
        return

    if not input_gbk.exists():
        log_warn("  [Phold] skipped — Pharokka GBK not found")
        return

    phold_db   = cfg.databases.phold
    # GPU policy: use the GPU only when the config allows it AND a GPU is
    # actually present; otherwise go straight to CPU (no wasted failed attempt).
    want_gpu   = getattr(cfg.annotate, "phold_gpu", True)
    use_gpu    = want_gpu and _gpu_available()
    if want_gpu and not use_gpu:
        log_info("  [Phold] no GPU detected — using CPU")
    # Defensive: --foldseek_gpu needs the GPU-formatted structure DB
    # (all_phold_structures_gpu). If it is missing, fall back to CPU so
    # annotation still runs instead of failing with a Phold exit 1.
    # Build it with: phold install -d <db> --foldseek_gpu
    if use_gpu and not (Path(phold_db) / "all_phold_structures_gpu").exists():
        log_warn(
            "  [Phold] GPU database (all_phold_structures_gpu) not found — "
            "falling back to CPU mode. Run 'phold install -d "
            f"{phold_db} --foldseek_gpu' to enable GPU acceleration."
        )
        use_gpu = False
    batch_size = getattr(cfg.annotate, "phold_batch_size", 1)
    # phold_finetune default matches AnnotateConfig and config.yaml (True)
    finetune   = getattr(cfg.annotate, "phold_finetune",   True)

    # Foldseek-safe contig aliasing (see _contig_alias_map): feed Phold a GBK
    # whose contig ids are plain-letter aliases so Foldseek does not truncate
    # the query id; the real ids are restored in Phold's outputs afterwards, so
    # every downstream consumer (delta report, modules 08/12, plots) still sees
    # the real contig id. Falls back to the Pharokka GBK as-is if aliasing fails.
    phold_input = input_gbk
    alias_map: dict = {}
    try:
        from Bio import SeqIO
        _recs = list(SeqIO.parse(str(input_gbk), "genbank"))
        if _recs:
            alias_map = _contig_alias_map([r.id for r in _recs])
            for r in _recs:
                a = alias_map[r.id]
                r.id = a
                r.name = a
                r.annotations.setdefault("molecule_type", "DNA")
            aliased = phold_dir.parent / f"{candidate_id}_phold_input.gbk"
            SeqIO.write(_recs, str(aliased), "genbank")
            phold_input = aliased
            log_info(f"  [Phold] contig aliasing ON ({len(alias_map)} contig(s)) — Foldseek-safe ids")
    except Exception as exc:
        log_warn(f"  [Phold] contig aliasing skipped ({exc}) — using Pharokka GBK as-is")
        phold_input = input_gbk
        alias_map = {}

    cmd = [
        "phold", "run",
        "-i", str(phold_input),
        "-o", str(phold_dir),
        "-p", candidate_id,
        "-d", str(phold_db),
        "-t", str(cfg.threads),
        "--hyps",
        "-s", str(getattr(cfg.annotate, "phold_sensitivity", _PHOLD_SENSITIVITY)),
        "-e", _PHOLD_EVALUE,
        "--card_vfdb_evalue", _PHOLD_CARD_EVALUE,
        "--batch_size", str(batch_size),
        "--force",
        "--foldseek_gpu" if use_gpu else "--cpu",
    ]

    if finetune:
        cmd.append("--finetune")
        log_info("  [Phold] --finetune enabled (phage-finetuned ProstT5)")

    log_info(
        f"  [Phold] {('--foldseek_gpu' if use_gpu else '--cpu')} | "
        f"--hyps | sensitivity={getattr(cfg.annotate, 'phold_sensitivity', _PHOLD_SENSITIVITY)} | "
        f"card_vfdb_evalue={_PHOLD_CARD_EVALUE}"
    )

    phold_log = log_dir / f"{candidate_id}_phold.log"

    def _phold_reported_no_hits() -> bool:
        """True when Phold exited because Foldseek found no structural hits
        (very small or highly divergent genomes), rather than because of an
        environment failure such as a missing GPU."""
        if not phold_log.exists():
            return False
        try:
            txt = phold_log.read_text(errors="replace").lower()
        except Exception:
            return False
        return "no hits whatsoever" in txt or "no cds" in txt

    def _fallback_to_pharokka_gbk() -> None:
        """Use the Pharokka GBK as the canonical annotation output so the
        pipeline degrades to Pharokka-only annotation instead of leaving a
        hole for plotting and the downstream modules."""
        import shutil as _sh
        if input_gbk.exists() and not gbk_out.exists():
            gbk_out.parent.mkdir(parents=True, exist_ok=True)
            _sh.copy2(input_gbk, gbk_out)

    def _restore_aliases() -> None:
        """Replace Foldseek-safe aliases with the real contig ids in every Phold
        output file (GBK + TSVs). Aliases are unique tokens, so the textual
        substitution cannot touch anything else."""
        if not alias_map:
            return
        rev = {a: r for r, a in alias_map.items()}
        outs = (list(phold_dir.glob("*.gbk")) + list(phold_dir.glob("*.tsv"))
                + list(phold_dir.glob("*.fasta")))
        for p in outs:
            try:
                txt = p.read_text(errors="replace")
            except Exception:
                continue
            new = txt
            for alias, real in rev.items():
                if alias in new:
                    new = new.replace(alias, real)
            if new != txt:
                try:
                    p.write_text(new)
                except Exception:
                    pass

    def _cleanup_aliased() -> None:
        """Remove the temporary Foldseek-safe input GBK handed to Phold."""
        if phold_input != input_gbk:
            try:
                Path(phold_input).unlink()
            except Exception:
                pass

    try:
        run_silent(cmd, log_file=phold_log)
        _restore_aliases()
        _cleanup_aliased()
        log_ok("  [Phold] OK")
        return
    except Exception as exc:
        err = exc
        # Foldseek GPU search is the most common failure on hosts without a
        # usable GPU (missing CUDA driver, no physical device) even when the
        # GPU structure DB is present. CPU search yields identical annotations,
        # so retry once on CPU whenever the genome was run with --foldseek_gpu.
        if use_gpu:
            log_warn("  [Phold] GPU run failed — retrying with --cpu")
            cmd_cpu = ["--cpu" if c == "--foldseek_gpu" else c for c in cmd]
            try:
                run_silent(cmd_cpu, log_file=phold_log)
                _restore_aliases()
                _cleanup_aliased()
                log_ok("  [Phold] OK (CPU fallback)")
                return
            except Exception as exc2:
                err = exc2  # fall through to the Pharokka-GBK fallback below
        # Phold could not produce a GBK. Pharokka already annotated the genome,
        # so fall back to its GBK as the canonical output rather than failing
        # the whole module (and every downstream module that reads the GBK).
        if _phold_reported_no_hits():
            log_warn(
                "  [Phold] no structural hits — genome too small or divergent. "
                "Using Pharokka GBK."
            )
        else:
            code = getattr(err, "returncode", "?")
            log_warn(
                f"  [Phold] failed (exit {code}) — using Pharokka GBK. "
                f"See {phold_log}"
            )
        _fallback_to_pharokka_gbk()
        _cleanup_aliased()

def _run_plots(
    candidate_id: str,
    gbk_phold:   Path,
    plots_dir:   Path,
    log_dir:     Path,
    n_ctg:       int,
    force:       bool,
) -> None:
    """
    Route to the appropriate genome visualisation tool.

    Single-contig (n_ctg == 1):
        phold plot — circular map (PNG + SVG).
        expose, so the Phold GBK is always the correct input.

    Multi-contig (n_ctg > 1):
        pyGenomeViz — single linear figure with one track per contig drawn
        to scale, colored by PHROG category (same palette as phold plot).
        Rationale: phold --all on a multi-record GBK produces n × 2 files
        (PNG + SVG per contig) with no inter-contig context. One figure
        with n tracks is more informative for fragmented assemblies.
        Reference: Shimoyama 2022, bioRxiv 2022.11.24.517870
    """
    existing = list(plots_dir.glob("*.png")) + list(plots_dir.glob("*.svg"))
    if existing and not force:
        log_info(f"  [plot] already exists ({len(existing)} file(s)) — skipping")
        return

    if not gbk_phold.exists():
        log_warn("  [plot] skipped — Phold GBK not found")
        return

    if n_ctg == 1:
        _run_phold_plot_single(candidate_id, gbk_phold, plots_dir, log_dir)
    else:
        _run_pygenomeviz_multi(candidate_id, gbk_phold, plots_dir, log_dir, n_ctg)

def _run_phold_plot_single(
    candidate_id: str,
    gbk_phold:   Path,
    plots_dir:   Path,
    log_dir:     Path,
) -> None:
    """
    phold plot for single-contig complete/circular genomes.

    --all omitted: generates PNG + SVG (2 files) without the additional
    per-feature annotation files that --all adds — sufficient for a
    single-contig genome and avoids redundant output.
    """
    log_info(
        f"  [phold plot] single-contig circular map | "
        f"input: {gbk_phold.name}"
    )
    cmd = [
        "phold", "plot",
        "-i",            str(gbk_phold),
        "-o",            str(plots_dir),
        "-p",            candidate_id,
        "--dpi",         _PLOT_DPI,
        "--annotations", _PLOT_ANNOTATIONS,
        "--label_size",  _PLOT_LABEL_SIZE,
        "--interval",    _PLOT_INTERVAL,
        "-f",   # --force: overwrite existing output
    ]
    try:
        run_silent(cmd, log_file=log_dir / f"{candidate_id}_plot.log")
        pngs = list(plots_dir.glob("*.png"))
        svgs = list(plots_dir.glob("*.svg"))
        log_ok(
            f"  [phold plot] {len(pngs)} PNG + {len(svgs)} SVG → {plots_dir}"
        )
    except Exception as e:
        log_warn(f"  [phold plot] warning: {e}")

def _run_pygenomeviz_multi(
    candidate_id: str,
    gbk_phold:   Path,
    plots_dir:   Path,
    log_dir:     Path,
    n_ctg:       int,
) -> None:
    """
    pyGenomeViz linear figure for multi-contig (fragmented) genomes.

    One horizontal track per contig, drawn to scale. CDS colored by PHROG
    category (/product) using the same palette as phold plot. tRNA and tmRNA
    marked with a distinct color. A shared legend is added at the bottom.

    Reference: Shimoyama 2022, bioRxiv 2022.11.24.517870
    """
    log_info(
        f"  [pyGenomeViz] multi-contig linear map | {n_ctg} tracks | "
        f"input: {gbk_phold.name}"
    )
    out_png = plots_dir / f"{candidate_id}_linear.png"
    out_svg = plots_dir / f"{candidate_id}_linear.svg"

    try:
        from Bio import SeqIO
        from pygenomeviz import GenomeViz
        import matplotlib.patches as mpatches
        import matplotlib.pyplot as plt

        records = list(SeqIO.parse(str(gbk_phold), "genbank"))
        if not records:
            log_warn("  [pyGenomeViz] no records found in Phold GBK")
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
        log_ok(f"  [pyGenomeViz] 2 file(s) → {plots_dir}  (PNG + SVG)")

    except Exception as e:
        log_warn(
            f"  [pyGenomeViz] warning: {e} — "
            f"falling back to phold plot (individual contig maps)"
        )
        _run_phold_plot_single(candidate_id, gbk_phold, plots_dir, log_dir)

# ── Per-CDS TSV parsers ───────────────────────────────────────────────────────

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

def _parse_phold_per_cds(
    phold_dir:   Path,
    candidate_id: str,
    tier1:       dict,
) -> dict:
    """
    Parse Phold per-CDS data from {prefix}_per_cds_predictions.tsv.

    annotation_confidence (high / medium / low) is the primary quality
    indicator per phold documentation.

    Delta logic (--hyps mode):
        Only CDS that were hypothetical in Pharokka (tier1) can be upgraded
        by Phold. Any such CDS that receives a non-hypothetical /product
        from Phold counts as a genuine upgrade.

    Reference: Bouras et al. 2025, bioRxiv 2025.08.05.668817
    """
    tsv = _find_phold_per_cds_tsv(phold_dir, candidate_id)
    if not tsv:
        return {}

    pharokka_hypo: set[str] = set()
    for r in tier1.get("cds_rows", []):
        annot = r.get("annot", "").strip().lower()
        if annot in _UNKNOWN_CATS or annot == "":
            pharokka_hypo.add(r.get("locus_tag", "").strip())

    phold_rows: list[dict] = []
    upgraded = high_conf = medium_conf = low_conf = 0

    with open(tsv, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            phold_rows.append(row)
            # Phold uses "cds_id" not "locus_tag"
            locus   = (row.get("cds_id") or row.get("locus_tag") or "").strip()
            product = row.get("product", "").strip().lower()
            conf    = row.get("annotation_confidence", "").strip().lower()
            source  = row.get("annotation_source", "").strip().lower()

            # Count as upgraded if:
            # 1. Was hypothetical in Pharokka
            # 2. Phold assigned a non-hypothetical product
            # 3. annotation_source is NOT "pharokka" (i.e. Phold added new info)
            #    OR confidence is high/medium (Phold confirmed with structure)
            is_new_annotation = source != "pharokka" or conf in (
                _PHOLD_HIGH_CONF, _PHOLD_MEDIUM_CONF
            )
            if (locus in pharokka_hypo
                    and product not in _UNKNOWN_CATS
                    and product
                    and is_new_annotation):
                upgraded += 1
                if conf == _PHOLD_HIGH_CONF:
                    high_conf += 1
                elif conf == _PHOLD_MEDIUM_CONF:
                    medium_conf += 1
                else:
                    low_conf += 1

    return {
        "upgraded":    upgraded,
        "high_conf":   high_conf,
        "medium_conf": medium_conf,
        "low_conf":    low_conf,
        "phold_rows":  phold_rows,
    }

def _count_noncds_gbk(gbk_path: Path) -> dict[str, int]:
    """Count non-CDS feature lines in a GBK file by feature type keyword.

    GBK feature lines are indented and begin with the feature-type keyword
    (e.g. ``     tRNA            123..456``), so a single streaming pass that
    matches the first whitespace-delimited token is equivalent to — and cheaper
    than — scanning the whole file once per keyword, and avoids loading it all
    into memory.
    """
    wanted = ("tRNA", "tmRNA", "repeat_region", "misc_feature")
    counts: dict[str, int] = {k: 0 for k in wanted}
    if not gbk_path or not gbk_path.exists():
        return {}
    wset = set(wanted)
    with open(gbk_path, errors="replace") as fh:
        for line in fh:
            if not line[:1].isspace():   # feature lines are indented
                continue
            tok = line.split(None, 1)
            if tok and tok[0] in wset:
                counts[tok[0]] += 1
    return counts

def _validate_noncds_in_phold(
    gbk_pharokka: Path, gbk_phold: Path, tier1: dict,
) -> None:
    """Verify Phold preserved non-CDS features from the Pharokka GBK."""
    pk = _count_noncds_gbk(gbk_pharokka)
    ph = _count_noncds_gbk(gbk_phold)
    for feat, n_pk in pk.items():
        n_ph = ph.get(feat, 0)
        if n_pk > 0 and n_ph == 0:
            log_warn(
                f"  [non-CDS] {feat}: in Pharokka ({n_pk}) "
                f"but missing in Phold GBK — check Phold output"
            )
        elif n_pk != n_ph:
            log_warn(
                f"  [non-CDS] {feat}: Pharokka={n_pk} vs Phold={n_ph}"
            )

def _save_delta_report(
    candidate_id: str,
    sample_id:    str,
    tier1:        dict,
    tier2:        dict,
    path:         Path,
) -> None:
    """
    Write a per-CDS delta report joining all three tier TSVs on locus_tag.

    improved_at_tier:
        "1" — Pharokka gave a non-hypothetical annotation
        "2" — Phold upgraded a Pharokka hypothetical
        ""  — still hypothetical / unknown after all three tiers
    """
    p1_map: dict[str, dict] = {
        r.get("locus_tag", "").strip(): r
        for r in tier1.get("cds_rows", [])
    }
    p2_map: dict[str, dict] = {
        (r.get("cds_id") or r.get("locus_tag") or "").strip(): r
        for r in tier2.get("phold_rows", [])
    }
    all_loci = sorted(set(p1_map) | set(p2_map))

    rows: list[dict] = []
    for locus in all_loci:
        r1 = p1_map.get(locus, {})
        r2 = p2_map.get(locus, {})

        t1_annot = r1.get("annot", "").strip()
        t2_prod  = r2.get("product", "").strip()

        t1_annotated = t1_annot.lower() not in _UNKNOWN_CATS and t1_annot != ""
        t2_annotated = t2_prod.lower()  not in _UNKNOWN_CATS and t2_prod  != ""

        if t1_annotated:
            improved = "1"
        elif t2_annotated:
            improved = "2"
        else:
            improved = ""

        rows.append({
            "candidate_id":             candidate_id,
            "locus_tag":                locus,
            "t1_annot":                 t1_annot,
            "t1_phrog":                 r1.get("phrog",    ""),
            "t1_category":              r1.get("category", ""),
            "t1_vfdb_hit":              r1.get("vfdb_hit", ""),
            "t1_card_hit":              r1.get("card_hit", ""),
            "t2_product":               t2_prod,
            "t2_phrog_category":        r2.get("phrog_category",       ""),
            "t2_annotation_confidence": r2.get("annotation_confidence",""),
            "t2_foldseek_evalue":       r2.get("foldseek_evalue",      ""),
            "t2_foldseek_lddt":         r2.get("foldseek_lddt",        ""),
            "t2_tm_score":              r2.get("tm_score",             ""),
            "improved_at_tier":         improved,
        })

    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=_DELTA_HEADERS, delimiter="\t", extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)

    n1 = sum(1 for r in rows if r["improved_at_tier"] == "1")
    n2 = sum(1 for r in rows if r["improved_at_tier"] == "2")
    n0 = sum(1 for r in rows if r["improved_at_tier"] == "")
    log_ok(
        f"  [delta report] {len(rows)} CDS | "
        f"tier1={n1} tier2={n2} still_unknown={n0} "
        f"→ {path.name}"
    )

# ── Helper: locate phold per-CDS TSV ─────────────────────────────────────────

def _find_phold_per_cds_tsv(
    phold_dir: Path, candidate_id: str,
) -> Optional[Path]:
    """Locate the phold per-CDS predictions TSV (named by phold prefix)."""
    candidates = [
        phold_dir / f"{candidate_id}_per_cds_predictions.tsv",
        phold_dir / "phold_per_cds_predictions.tsv",
    ]
    found = next((p for p in candidates if p.exists()), None)
    if found is None:
        tsvs  = list(phold_dir.glob("*per_cds_predictions*.tsv"))
        found = tsvs[0] if tsvs else None
    if found is None:
        log_warn(
            "  [Phold] per_cds_predictions.tsv not found — "
            "Tier 2 delta will be 0. Check Phold output directory."
        )
    return found

# ── Rich display helpers ──────────────────────────────────────────────────────

def _print_completion_panel(
    candidate_id:  str,
    gbk_phold:     Path,
    pharokka_dir:  Path,
    plots_dir:     Path,
    tier1:         dict,
    tier2:         dict,
    n_ctg:         int,
) -> None:
    total = tier1.get("total_cds",  0)
    p1    = tier1.get("annotated",  0)
    p2    = tier2.get("upgraded",   0)
    final = p1 + p2
    hypo  = max(0, total - final)
    plots = list(plots_dir.glob("*.png")) + list(plots_dir.glob("*.svg"))

    plot_mode = "circular" if n_ctg == 1 else f"linear, {n_ctg} contigs"

    text = Text()
    text.append("Annotation improvement (per-CDS TSVs):\n", style="bold")
    text.append(
        f"  Tier 1 Pharokka  : {p1:>4}/{total} "
        f"({tier1.get('pct_annotated','?')}) | "
        f"tRNA={tier1.get('n_trna',0)} "
        f"tmRNA={tier1.get('n_tmrna',0)} "
        f"CRISPR={tier1.get('n_crispr',0)}\n",
        style="cyan",
    )
    if total:
        pct2 = f"{(p1 + p2) / total * 100:.1f}%"
        text.append(
            f"  Tier 2 Phold     : +{p2:>3}  → {p1 + p2:>4}/{total} ({pct2}) | "
            f"high={tier2.get('high_conf',0)} "
            f"medium={tier2.get('medium_conf',0)} "
            f"low={tier2.get('low_conf',0)}\n",
            style="cyan",
        )
        pct3 = f"{final / total * 100:.1f}%"
        text.append(
            f"  Final cumulative : {final:>4}/{total} ({pct3})\n",
            style="bold green",
        )
    text.append(
        f"  Still unknown    : {hypo:>4}/{total}\n\n",
        style="dim white",
    )
    text.append("GBK (Phold)    : ", style="dim white")
    text.append(str(gbk_phold) + "\n", style="white")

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
        width=120,
    ))

# ── Delta report headers ─────────────────────────────────────────────────────────

_DELTA_HEADERS = [
    "candidate_id", "locus_tag",
    "t1_annot", "t1_phrog", "t1_category", "t1_vfdb_hit", "t1_card_hit",
    "t2_product", "t2_phrog_category", "t2_annotation_confidence",
    "t2_foldseek_evalue", "t2_foldseek_lddt", "t2_tm_score",
    "improved_at_tier",
]

# ── Aggregate summary TSV ─────────────────────────────────────────────────────

_SUMMARY_HEADERS = [
    "candidate_id", "sample_id", "genome_bp",
    "total_cds",
    "n_trna", "n_tmrna", "n_crispr",
    "tier1_annotated", "tier1_pct",
    "tier2_upgraded", "tier2_high", "tier2_medium", "tier2_low",
    "final_annotated", "final_pct", "final_hypothetical",
    "tier2_delta_source",
]

def _save_summary_tsv(
    candidate_id: str,
    sample_id:    str,
    genome:       Path,
    tier1:        dict,
    tier2:        dict,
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
    p2    = tier2.get("upgraded",   0)
    final = p1 + p2
    hypo  = max(0, total - final)

    rows[(sample_id, candidate_id)] = {
        "candidate_id":       candidate_id,
        "sample_id":          sample_id,
        "genome_bp":          str(s.get("total_bp", 0)),
        "total_cds":          str(total),
        "n_trna":             str(tier1.get("n_trna",    0)),
        "n_tmrna":            str(tier1.get("n_tmrna",   0)),
        "n_crispr":           str(tier1.get("n_crispr",  0)),
        "tier1_annotated":    str(p1),
        "tier1_pct":          tier1.get("pct_annotated", ""),
        "tier2_upgraded":     str(p2),
        "tier2_high":         str(tier2.get("high_conf",   0)),
        "tier2_medium":       str(tier2.get("medium_conf", 0)),
        "tier2_low":          str(tier2.get("low_conf",    0)),
        "final_annotated":    str(final),
        "final_pct":          f"{final / total * 100:.1f}%" if total else "",
        "final_hypothetical": str(hypo),
        "tier2_delta_source": "tsv",
    }

    with open(path, "w") as f:
        f.write("\t".join(_SUMMARY_HEADERS) + "\n")
        for row in rows.values():
            f.write(
                "\t".join(row.get(h, "") for h in _SUMMARY_HEADERS) + "\n"
            )
