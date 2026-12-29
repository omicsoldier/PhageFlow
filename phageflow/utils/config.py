"""PhageFlow configuration loading."""

from __future__ import annotations
import math
import multiprocessing
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import yaml

from phageflow.utils.logger import log_warn


# ---------------------------------------------------------------------------
# Thread auto-detection
# ---------------------------------------------------------------------------

def _default_threads() -> int:
    """90% of available logical CPUs, minimum 1."""
    return max(1, math.floor(multiprocessing.cpu_count() * 0.9))


# ---------------------------------------------------------------------------
# Sub-configs
# ---------------------------------------------------------------------------

@dataclass
class QcConfig:
    # fastp parameters — purified phage PE150
    # Chen 2018; Wick & Holt 2022; Roux 2019 (MIUViG)
    average_qual:               int  = 20   # Q20=99% accuracy (Roux et al. 2019 MIUViG)
    qualified_quality_phred:    int  = 25
    unqualified_percent_limit:  int  = 15   # lenient to retain divergent-phage reads
    length_required:            int  = 50   # PE150 default; auto-adjusted by read length
    cut_right_window_size:      int  = 4    # auto-adjusted by read length
    cut_right_mean_quality:     int  = 25
    correction:                 bool = True
    overlap_len_require:        int  = 15   # auto-adjusted by read length
    overlap_diff_percent_limit: int  = 5
    low_complexity_filter:      bool = True
    complexity_threshold:       int  = 20
    trim_poly_x:                bool = True
    poly_x_min_len:             int  = 10
    n_base_limit:               int  = 5


@dataclass
class AssemblyConfig:
    kmers:      str  = "21,33,55,77,99,127"  # SPAdes v4.x max k=127; MEGAHIT extended automatically
    min_length: int  = 200
    # Optional third assembler: metaviralSPAdes (`spades.py --metaviral`,
    # Antipov et al. 2020). Same SPAdes binary — no new dependency. Off by
    # default; its contigs are added to the SPAdes+MEGAHIT pool before dedup.
    metaviral:  bool = False


@dataclass
class HostRemovalConfig:
    always_include_accessions: list  = field(default_factory=list)
    kraken2_postfilter:        bool  = False
    postfilter_min_pct:        float = 1.0
    contamination_warn_pct:    float = 5.0
    # Informational second Kraken2 pass with a viral-specific database
    # (``databases.kraken2_viral``) over the reads retained after host removal.
    # Purely a read-level characterisation — it never filters or drops reads.
    # On by default; self-skips when the viral DB is not configured.
    viral_survey:              bool  = True
    # Kraken2 host-removal stringency (used only when no host reference is given).
    # Higher confidence classifies less and leaves more host in (0.5 removes
    # ~nothing on RefSeq-poor soil). 0.1 is the usual setting; lower to 0.05 for
    # bacteria-dominated samples (soil, wastewater) with host-heavy assemblies.
    kraken2_confidence:        float = 0.1
    kraken2_min_hit_groups:    int   = 2


@dataclass
class GenomadConfig:
    min_score:            float = 0.7
    min_hallmarks:        int   = 0
    rescue_min_score:     float = 0.4
    rescue_min_length_bp: int   = 3_000   # captures Microviridae/Inoviridae (Roux et al. 2019 MIUViG)
    sensitivity:          float = 4.2
    splits:               int   = 0
    disable_find_proviruses:    bool = True
    enable_score_calibration:   bool = True
    composition:          str   = "auto"   # auto-detects composition (Camargo et al. 2023)
    lenient_taxonomy:     bool  = True



@dataclass
class CheckvConfig:
    min_completeness:    float = 50.0
    min_viral_genes:     int   = 1
    length_rescue:       int   = 10_000
    min_contig_bp:       int   = 1_500
    large_nd_rescue_bp:  int   = 20_000   # 20 kb: medium phages with no CheckV ref (Roux et al. 2019)
    min_bin_rescue_bp:   int   = 30_000
    max_kmer_freq:       float = 1.5
    max_genome_copies:   float = 1.5


@dataclass
class AnnotateConfig:
    genetic_code:        int   = 11
    # Genome plots (Module 07) are single-threaded and run per candidate, so on a
    # many-candidate virome they add a long serial tail. `plots` selects which
    # candidates get a plot: "auto" (default) draws all on a small isolate run and
    # only the top-quality candidates (complete / high-quality) on a
    # many-candidate / metagenomic run; "all" and "none" force either extreme;
    # "top" always restricts to top-quality. Annotation data (GBK/GFF/TSV) is
    # unaffected — only the PNG/plot is skipped.
    plots:               str   = "auto"
    # Candidates annotated concurrently in Module 07. Each Pharokka run reloads
    # its databases, so the per-candidate cost is dominated by fixed startup;
    # running a few at once overlaps that startup and cuts wall-clock roughly
    # linearly, at the price of one database copy in RAM per concurrent job.
    # "auto" (default) scales with the thread budget, capped at 3; an integer
    # forces that many jobs; 1 keeps the old serial behaviour. Per-candidate
    # output is byte-for-byte identical regardless of this setting.
    jobs:                str   = "auto"


@dataclass
class TaxonomyConfig:
    # Module 10 — ICTV genus/species classification
    taxmyphage: bool           = True
    db:         Optional[Path] = None   # taxmyPHAGE database directory


@dataclass
class LifestyleConfig:
    # Module 09 — lytic vs temperate prediction
    phastyle:            bool           = True
    phastyle_path:       Optional[Path] = None   # cloned PhaStyle repo (or bin/PhaStyle.py)
    phastyle_model:      str            = "neuralbioinfo/PhaStyle-mini"  # HF id or local dir
    phastyle_batch_size: int            = 32
    min_confidence:      float          = 0.7    # binary classifier: winner is always >= 0.5


@dataclass
class CounterDefenseConfig:
    # Module 11 — anti-defense (counter-defense) arsenal prediction
    enabled: bool           = True
    db:      Optional[Path] = None    # dbAPIS HMM profiles (.hmm file or directory)
    evalue:  float          = 1e-5    # hmmsearch reporting E-value threshold


@dataclass
class RbpConfig:
    # Module 12 — receptor-binding proteins & depolymerases (host range / anti-capsule)
    enabled: bool           = True
    hmm_db:  Optional[Path] = None    # optional PhageRBPdetect-style HMMs (hmmsearch)
    evalue:  float          = 1e-5    # hmmsearch reporting E-value threshold


@dataclass
class CompareConfig:
    # Module 13 — inter-candidate comparative genomics (redundancy / cocktail design)
    enabled:           bool  = True
    species_threshold: float = 95.0   # ICTV species demarcation (intergenomic %)
    genus_threshold:   float = 70.0   # ICTV genus demarcation (intergenomic %)
    min_candidates:    int   = 2      # need ≥2 genomes to compare


@dataclass
class TherapeuticConfig:
    # Module 14 — genome synthesis (pure bioinformatic aggregation, no new tools)
    enabled:          bool  = True
    min_completeness: float = 90.0   # CheckV completeness (%) for the complete/draft vs partial split


@dataclass
class HostPredictionConfig:
    # Module 15 — CRISPR spacer host prediction (SpacePHARER). Optional: skips
    # when the spacer DB (databases.spacepharer) or the tool is absent.
    enabled: bool  = True
    fdr:     float = 0.05   # SpacePHARER S_comb FDR cut-off for reported matches


@dataclass
class DatabaseConfig:
    checkv:   Path           = Path("databases/checkv_db/checkv-db-v1.5")
    pharokka: Path           = Path("databases/pharokka_db")
    genomad:  Path           = Path("databases/genomad_db")
    kraken2:  Optional[Path] = None
    # Viral-specific Kraken2 DB (RefSeq viral) for the informational post-host-
    # removal survey. Optional: when unset, the survey self-skips.
    kraken2_viral: Optional[Path] = None
    # SpacePHARER query spacer set DB (Module 15). Optional: when unset, host
    # prediction self-skips.
    spacepharer: Optional[Path] = None


# ---------------------------------------------------------------------------
# Main Config
# ---------------------------------------------------------------------------

def _package_version() -> str:
    try:
        from phageflow import __version__
        return __version__
    except Exception:  # pragma: no cover - defensive during partial imports
        return "unknown"


@dataclass
class Config:
    project:   str  = "PhageFlow"
    version:   str  = field(default_factory=_package_version)
    threads:   int  = field(default_factory=_default_threads)
    memory_gb: int  = 32
    workdir:   Path = Path(".")

    _output_dir:  Optional[Path] = field(default=None, repr=False, compare=False)
    _reports_dir: Optional[Path] = field(default=None, repr=False, compare=False)

    databases:    DatabaseConfig    = field(default_factory=DatabaseConfig)
    qc:           QcConfig          = field(default_factory=QcConfig)
    assembly:     AssemblyConfig    = field(default_factory=AssemblyConfig)
    host_removal: HostRemovalConfig = field(default_factory=HostRemovalConfig)
    genomad:      GenomadConfig     = field(default_factory=GenomadConfig)
    checkv:       CheckvConfig      = field(default_factory=CheckvConfig)
    annotate:     AnnotateConfig    = field(default_factory=AnnotateConfig)
    lifestyle:    LifestyleConfig   = field(default_factory=LifestyleConfig)
    taxonomy:     TaxonomyConfig    = field(default_factory=TaxonomyConfig)
    counterdefense: CounterDefenseConfig = field(default_factory=CounterDefenseConfig)
    rbp:          RbpConfig         = field(default_factory=RbpConfig)
    therapeutic:  TherapeuticConfig = field(default_factory=TherapeuticConfig)
    compare:      CompareConfig     = field(default_factory=CompareConfig)
    host_prediction: HostPredictionConfig = field(default_factory=HostPredictionConfig)

    # ------------------------------------------------------------------
    # Directory resolution
    # ------------------------------------------------------------------

    @property
    def results_dir(self) -> Path:
        # Heavy intermediate outputs. The on-disk folder is named ``work``
        # (v0.3.0+); the ``results`` method/property names are kept as the
        # stable Python API so modules need no changes.
        return self._output_dir or (self.workdir / "work")

    # Canonical alias for the heavy-output tree.
    @property
    def work_dir(self) -> Path:
        return self.results_dir

    @property
    def reports_dir(self) -> Path:
        return self._reports_dir or (self.workdir / "reports")

    @property
    def final_dir(self) -> Path:
        """Top-level deliverable tree (sibling of ``work`` and ``reports``)."""
        return self.results_dir.parent / "final"

    def set_output_dir(self, path: Optional[Path]) -> None:
        if path is not None:
            self._output_dir = Path(path)

    def set_reports_dir(self, path: Optional[Path]) -> None:
        if path is not None:
            self._reports_dir = Path(path)

    def results(self, step: str, sample_id: str = "") -> Path:
        """Get results directory for a step and optionally a sample.
        
        Examples:
            cfg.results("01_qc", "sample_001")  → results_dir/sample_001/01_qc/
            cfg.results("01_qc")                 → results_dir/01_qc/  (backward compat)
        """
        base = self.results_dir
        if sample_id:
            return base / sample_id / step
        return base / step


    def reports(self, step: str) -> Path:
        """Get reports directory for a step (deprecated in v0.2.0)."""
        return self.reports_dir / step

    def logs_dir(self, sample_id: str = "") -> Path:
        """Consolidated log tree: ``reports_dir/logs[/sample_id]``."""
        base = self.reports_dir / "logs"
        return base / sample_id if sample_id else base

    def log_file(self, sample_id: str, stem: str) -> Path:
        """Return the path for a module log, creating its parent directory.

        All pipeline logs live together under ``reports/logs/<sample_id>/`` so
        they are easy to find and tar up, instead of being scattered across the
        per-step report folders. *stem* is the file name without the ``.log``
        suffix (e.g. ``"qc"`` for a run-level module, ``f"{candidate_id}_rbp"``
        for a per-candidate one).
        """
        d = self.logs_dir(sample_id)
        d.mkdir(parents=True, exist_ok=True)
        return d / f"{stem}.log"


# ---------------------------------------------------------------------------
# YAML loader
# ---------------------------------------------------------------------------

def _find_user_config() -> Optional[Path]:
    """Look for user-level config at ~/.config/phageflow/config.yaml."""
    user_cfg = Path.home() / ".config" / "phageflow" / "config.yaml"
    return user_cfg if user_cfg.exists() else None


def _find_db_path() -> Optional[Path]:
    """Resolve database path from environment variable PHAGEFLOW_DB."""
    import os
    db_env = os.environ.get("PHAGEFLOW_DB")
    if db_env:
        p = Path(db_env).expanduser()
        if p.exists():
            return p
    return None


# Sub-directory layout expected under $PHAGEFLOW_DB (matches download-databases).
_ENV_DB_LAYOUT = {
    "checkv":   Path("checkv_db") / "checkv-db-v1.5",
    "genomad":  Path("genomad_db"),
    "pharokka": Path("pharokka_db"),
    "kraken2":  Path("k2_db"),
    "kraken2_viral": Path("k2_viral_db"),
    # Optional, module-scoped databases (resolved into their own config sections,
    # not the top-level ``databases:`` block).
    "taxmyphage": Path("taxmyphage_db"),
    "dbapis":     Path("dbapis") / "dbAPIS.hmm",
    "phastyle":   Path("PhaStyle"),
}


def _env_db_paths(db_root: Path) -> dict[str, Path]:
    """Database paths under a PHAGEFLOW_DB root.

    CheckV creates a versioned sub-directory (checkv-db-vX.Y); pick the newest
    one present instead of hard-coding v1.5.
    """
    paths = {k: db_root / v for k, v in _ENV_DB_LAYOUT.items()}
    versions = sorted((db_root / "checkv_db").glob("checkv-db-v*"))
    if versions:
        paths["checkv"] = versions[-1]
    return paths


def load_config(
    config_path: Path,
    workdir: Optional[Path] = None,
    is_bundled: bool = False,
) -> Config:
    """Load config.yaml and return a fully resolved Config object.

    Database path priority (highest first):
      1. ``databases:`` entries of a user/project config file
      2. ``$PHAGEFLOW_DB`` environment variable
      3. ``databases:`` entries of the bundled default config / dataclass defaults

    ``is_bundled`` marks *config_path* as the packaged default_config.yaml, whose
    relative database paths are placeholders and must not mask PHAGEFLOW_DB.
    """
    config_path = Path(config_path)
    with open(config_path) as f:
        raw = yaml.safe_load(f) or {}
    if not isinstance(raw, dict):
        raise ValueError(f"Config file {config_path} must contain a YAML mapping")

    cfg         = Config()
    cfg.workdir = Path(workdir) if workdir else config_path.parent.parent
    cfg.project = raw.get("project", cfg.project)

    if raw.get("threads") is not None:
        cfg.threads = max(1, int(raw["threads"]))
    if raw.get("memory_gb") is not None:
        cfg.memory_gb = int(raw["memory_gb"])

    def _resolve(p) -> Path:
        p = Path(str(p)).expanduser()
        return p if p.is_absolute() else cfg.workdir / p

    # Output / report directories
    d = raw.get("dirs") or {}
    # ``work`` is the current key; ``results`` is still accepted for configs
    # written before v0.3.0.
    if d.get("work") or d.get("results"):
        cfg._output_dir = _resolve(d.get("work") or d["results"])
    if d.get("reports"):
        cfg._reports_dir = _resolve(d["reports"])

    # databases
    db_raw = raw.get("databases") or {}
    db_env = _find_db_path()
    env_paths = _env_db_paths(db_env) if db_env else {}
    for key in ("checkv", "pharokka", "genomad", "kraken2"):
        explicit = db_raw.get(key)
        if explicit and not (is_bundled and key in env_paths):
            setattr(cfg.databases, key, _resolve(explicit))
        elif key in env_paths:
            setattr(cfg.databases, key, env_paths[key])
        elif key != "kraken2":
            setattr(cfg.databases, key, _resolve(getattr(cfg.databases, key)))

    # Viral-survey DB (optional, same resolution order as kraken2: explicit
    # config entry, else the k2_viral_db sub-dir under $PHAGEFLOW_DB). Only set
    # when it actually resolves to a path so the survey can self-skip cleanly.
    kv_explicit = db_raw.get("kraken2_viral")
    if kv_explicit and not (is_bundled and "kraken2_viral" in env_paths):
        cfg.databases.kraken2_viral = _resolve(kv_explicit)
    elif "kraken2_viral" in env_paths and env_paths["kraken2_viral"].exists():
        cfg.databases.kraken2_viral = env_paths["kraken2_viral"]

    # SpacePHARER spacer set DB (Module 15, optional). Resolved from the explicit
    # config entry written by `download-databases --spacepharer`; left None
    # otherwise so host prediction self-skips.
    sp_explicit = db_raw.get("spacepharer")
    if sp_explicit:
        cfg.databases.spacepharer = _resolve(sp_explicit)

    # qc
    if raw.get("qc"):
        q = raw["qc"]
        cfg.qc.average_qual               = int(  q.get("average_qual",               cfg.qc.average_qual))
        cfg.qc.qualified_quality_phred    = int(  q.get("qualified_quality_phred",    cfg.qc.qualified_quality_phred))
        cfg.qc.unqualified_percent_limit  = int(  q.get("unqualified_percent_limit",  cfg.qc.unqualified_percent_limit))
        cfg.qc.length_required            = int(  q.get("length_required",            cfg.qc.length_required))
        cfg.qc.cut_right_window_size      = int(  q.get("cut_right_window_size",      cfg.qc.cut_right_window_size))
        cfg.qc.cut_right_mean_quality     = int(  q.get("cut_right_mean_quality",     cfg.qc.cut_right_mean_quality))
        cfg.qc.correction                 = bool( q.get("correction",                 cfg.qc.correction))
        cfg.qc.overlap_len_require        = int(  q.get("overlap_len_require",        cfg.qc.overlap_len_require))
        cfg.qc.overlap_diff_percent_limit = int(  q.get("overlap_diff_percent_limit", cfg.qc.overlap_diff_percent_limit))
        cfg.qc.low_complexity_filter      = bool( q.get("low_complexity_filter",      cfg.qc.low_complexity_filter))
        cfg.qc.complexity_threshold       = int(  q.get("complexity_threshold",       cfg.qc.complexity_threshold))
        cfg.qc.trim_poly_x                = bool( q.get("trim_poly_x",               cfg.qc.trim_poly_x))
        cfg.qc.poly_x_min_len             = int(  q.get("poly_x_min_len",             cfg.qc.poly_x_min_len))
        cfg.qc.n_base_limit               = int(  q.get("n_base_limit",               cfg.qc.n_base_limit))

    # assembly
    if raw.get("assembly"):
        a = raw["assembly"]
        cfg.assembly.kmers               = a.get("kmers",      cfg.assembly.kmers)
        cfg.assembly.min_length          = int(a.get("min_length", cfg.assembly.min_length))
        cfg.assembly.metaviral           = bool(a.get("metaviral", cfg.assembly.metaviral))

    # host_removal
    if raw.get("host_removal"):
        hr = raw["host_removal"]
        cfg.host_removal.always_include_accessions = list(hr.get("always_include_accessions") or [])
        cfg.host_removal.kraken2_postfilter        = bool(hr.get("kraken2_postfilter",   cfg.host_removal.kraken2_postfilter))
        cfg.host_removal.postfilter_min_pct        = float(hr.get("postfilter_min_pct",  cfg.host_removal.postfilter_min_pct))
        cfg.host_removal.contamination_warn_pct    = float(hr.get("contamination_warn_pct", cfg.host_removal.contamination_warn_pct))
        cfg.host_removal.viral_survey              = bool(hr.get("viral_survey", cfg.host_removal.viral_survey))
        cfg.host_removal.kraken2_confidence        = float(hr.get("kraken2_confidence", cfg.host_removal.kraken2_confidence))
        cfg.host_removal.kraken2_min_hit_groups    = int(hr.get("kraken2_min_hit_groups", cfg.host_removal.kraken2_min_hit_groups))

    # genomad
    if raw.get("genomad"):
        g = raw["genomad"]
        cfg.genomad.min_score            = float(g.get("min_score",    cfg.genomad.min_score))
        cfg.genomad.min_hallmarks        = int(g.get("min_virus_hallmarks", g.get("min_hallmarks", cfg.genomad.min_hallmarks)))
        cfg.genomad.rescue_min_score     = float(g.get("rescue_min_score",     cfg.genomad.rescue_min_score))
        cfg.genomad.rescue_min_length_bp = int(  g.get("rescue_min_length_bp", cfg.genomad.rescue_min_length_bp))
        cfg.genomad.sensitivity          = float(g.get("sensitivity",          cfg.genomad.sensitivity))
        cfg.genomad.splits               = int(  g.get("splits",               cfg.genomad.splits))
        cfg.genomad.disable_find_proviruses  = bool(g.get("disable_find_proviruses",  cfg.genomad.disable_find_proviruses))
        cfg.genomad.enable_score_calibration = bool(g.get("enable_score_calibration", cfg.genomad.enable_score_calibration))
        cfg.genomad.composition              = g.get("composition",   cfg.genomad.composition)
        cfg.genomad.lenient_taxonomy         = bool(g.get("lenient_taxonomy", cfg.genomad.lenient_taxonomy))

    # checkv
    if raw.get("checkv"):
        c = raw["checkv"]
        cfg.checkv.min_completeness   = float(c.get("min_completeness",   cfg.checkv.min_completeness))
        cfg.checkv.min_viral_genes    = int(  c.get("min_viral_genes",    cfg.checkv.min_viral_genes))
        cfg.checkv.length_rescue      = int(  c.get("length_rescue",      cfg.checkv.length_rescue))
        cfg.checkv.min_contig_bp      = int(  c.get("min_contig_bp",      cfg.checkv.min_contig_bp))
        cfg.checkv.large_nd_rescue_bp = int(  c.get("large_nd_rescue_bp", cfg.checkv.large_nd_rescue_bp))
        cfg.checkv.min_bin_rescue_bp  = int(  c.get("min_bin_rescue_bp",  cfg.checkv.min_bin_rescue_bp))
        cfg.checkv.max_kmer_freq      = float(c.get("max_kmer_freq",      cfg.checkv.max_kmer_freq))
        cfg.checkv.max_genome_copies  = float(c.get("max_genome_copies",  cfg.checkv.max_genome_copies))

    # annotate
    if raw.get("annotate"):
        a = raw["annotate"]
        cfg.annotate.genetic_code        = int(  a.get("genetic_code",        cfg.annotate.genetic_code))
        cfg.annotate.plots               = str(  a.get("plots",               cfg.annotate.plots)).lower()
        cfg.annotate.jobs                = str(  a.get("jobs",                cfg.annotate.jobs)).lower()

    # lifestyle
    if raw.get("lifestyle"):
        ls = raw["lifestyle"]
        cfg.lifestyle.phastyle       = bool( ls.get("phastyle",       cfg.lifestyle.phastyle))
        cfg.lifestyle.min_confidence = float(ls.get("min_confidence", cfg.lifestyle.min_confidence))
        cfg.lifestyle.phastyle_model = str(ls.get("phastyle_model") or cfg.lifestyle.phastyle_model)
        cfg.lifestyle.phastyle_batch_size = int(
            ls.get("phastyle_batch_size", cfg.lifestyle.phastyle_batch_size))
        phastyle_path = ls.get("phastyle_path")
        cfg.lifestyle.phastyle_path  = _resolve(phastyle_path) if phastyle_path else None
        if "phatyp" in ls or "phatyp_db" in ls:
            log_warn("  config: lifestyle.phatyp / phatyp_db are obsolete (PhaBOX2 "
                     "was removed) — use lifestyle.phastyle_path instead")

    # taxonomy
    if raw.get("taxonomy"):
        tx = raw["taxonomy"]
        cfg.taxonomy.taxmyphage = bool(tx.get("taxmyphage", cfg.taxonomy.taxmyphage))
        tax_db = tx.get("db")
        cfg.taxonomy.db         = _resolve(tax_db) if tax_db else None

    # counter-defense
    if raw.get("counterdefense"):
        cd = raw["counterdefense"]
        cfg.counterdefense.enabled = bool( cd.get("enabled", cfg.counterdefense.enabled))
        cfg.counterdefense.evalue  = float(cd.get("evalue",  cfg.counterdefense.evalue))
        cd_db = cd.get("db")
        cfg.counterdefense.db      = _resolve(cd_db) if cd_db else None

    # Fall back to $PHAGEFLOW_DB for the optional, module-scoped databases when a
    # config file did not set them explicitly. Mirrors the top-level
    # ``databases:`` fallback above so a bioconda install configured only with
    # PHAGEFLOW_DB still finds taxmyPHAGE / dbAPIS / PhaStyle.
    if cfg.taxonomy.db is None and env_paths.get("taxmyphage") \
            and env_paths["taxmyphage"].exists():
        cfg.taxonomy.db = env_paths["taxmyphage"]
    if cfg.counterdefense.db is None and env_paths.get("dbapis") \
            and env_paths["dbapis"].exists():
        cfg.counterdefense.db = env_paths["dbapis"]
    if cfg.lifestyle.phastyle_path is None and env_paths.get("phastyle") \
            and env_paths["phastyle"].exists():
        cfg.lifestyle.phastyle_path = env_paths["phastyle"]

    # rbp / depolymerase
    if raw.get("rbp"):
        rb = raw["rbp"]
        cfg.rbp.enabled = bool( rb.get("enabled", cfg.rbp.enabled))
        cfg.rbp.evalue  = float(rb.get("evalue",  cfg.rbp.evalue))
        rb_db = rb.get("hmm_db")
        cfg.rbp.hmm_db  = _resolve(rb_db) if rb_db else None

    # therapeutic
    if raw.get("therapeutic"):
        th = raw["therapeutic"]
        cfg.therapeutic.enabled          = bool( th.get("enabled",          cfg.therapeutic.enabled))
        cfg.therapeutic.min_completeness = float(th.get("min_completeness", cfg.therapeutic.min_completeness))

    # compare
    if raw.get("compare"):
        cp = raw["compare"]
        cfg.compare.enabled           = bool( cp.get("enabled",           cfg.compare.enabled))
        cfg.compare.species_threshold = float(cp.get("species_threshold", cfg.compare.species_threshold))
        cfg.compare.genus_threshold   = float(cp.get("genus_threshold",   cfg.compare.genus_threshold))
        cfg.compare.min_candidates    = int(  cp.get("min_candidates",    cfg.compare.min_candidates))

    # host_prediction (Module 15)
    if raw.get("host_prediction"):
        hp = raw["host_prediction"]
        cfg.host_prediction.enabled = bool( hp.get("enabled", cfg.host_prediction.enabled))
        cfg.host_prediction.fdr     = float(hp.get("fdr",     cfg.host_prediction.fdr))

    return cfg
