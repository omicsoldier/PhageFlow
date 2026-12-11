"""PhageFlow genome-rescue subsystem (short-read-only).

This package implements the native, dependency-free algorithmic core of
PhageFlow's *packaging-aware multi-evidence genome rescue* — a methodology
for recovering high-quality bacteriophage genomes from short-read-only
assemblies without the fragmentation and completeness ambiguity that
affects single-signal approaches.

Design principles
-----------------
1. **Native reimplementation.** Every signal is computed in pure Python
   from standard library primitives. No dedicated conda environment, no
   Gurobi, no external binary is introduced by this subsystem. This keeps
   the single-environment policy intact and makes the method portable and
   auditable.

2. **Orthogonal evidence.** Completeness/circularity is inferred from
   *independent* lines of evidence that fail in different ways:
     - terminal redundancy of the contig sequence (``termini``),
     - cumulative GC-skew two-domain structure (``skew``),
     - assembly-graph topology (``gfa``),
     - coverage uniformity (consumed from Module 04 output).
   Agreement across orthogonal signals is far stronger evidence than any
   single tool's score.

3. **Measurement separated from scoring.** The signal modules *measure and
   report* the raw signals and a simple agreement count; the noisy-OR
   confidence, completeness class and isotonic ``calibrated_confidence``
   (``score``, ``calibration``) and the fragment reconciliation
   (``reconcile``) build on top. Keeping measurement and scoring separate
   makes each signal independently testable and the final score auditable.

References
----------
Garneau et al. 2017 (Sci Rep 7:8292) — PhageTerm: read-based detection of
  phage termini and packaging mechanism.
Mallawaarachchi et al. 2023 (Bioinformatics 39:btad586) — Phables: viral
  genome resolution from assembly graphs (requires Gurobi).
Nayfach et al. 2021 (Nat Biotechnol 39:578) — CheckV: terminal direct
  repeats as a completeness/circularity signal.
Roux et al. 2019 (Nat Biotechnol 37:29) — MIUViG minimum-information
  standards for uncultivated virus genomes.
"""

from __future__ import annotations

from phageflow.rescue.calibration import calibrated_probability, load_curve
from phageflow.rescue.conformal import (
    PredictionSet,
    conformal_quantiles,
    load_quantiles,
    predict_set,
)
from phageflow.rescue.ensemble import EnsembleCompleteness, ensemble_completeness
from phageflow.rescue.gfa import (
    GfaSegment,
    circular_segments,
    match_contig_to_segment,
    parse_gfa,
    parse_paths,
    path_circular,
    resolve_gfa,
)
from phageflow.rescue.packaging import (
    FragmentLink,
    PackagingCall,
    SamRecord,
    TerminusStat,
    final_packaging_class,
    fragment_links,
    iter_sam,
    packaging_classes,
    terminus_and_packaging,
    terminus_stats,
)
from phageflow.rescue.reconcile import (
    ReconcileGroup,
    reconcile_fragments,
    write_reconciliation_tsv,
)
from phageflow.rescue.resolve import (
    ResolutionSummary,
    ResolvedGenome,
    resolve_genomes,
    summarise,
    write_resolution_tsv,
)
from phageflow.rescue.score import (
    RescueScore,
    score_all,
    score_contig,
    write_scores_tsv,
)
from phageflow.rescue.signals import (
    RescueSignal,
    compute_rescue_signals,
    write_signals_tsv,
)
from phageflow.rescue.skew import gc_skew
from phageflow.rescue.termini import terminal_repeat

__all__ = [
    "EnsembleCompleteness",
    "FragmentLink",
    "GfaSegment",
    "PackagingCall",
    "PredictionSet",
    "ReconcileGroup",
    "ResolutionSummary",
    "ResolvedGenome",
    "RescueScore",
    "RescueSignal",
    "SamRecord",
    "TerminusStat",
    "circular_segments",
    "compute_rescue_signals",
    "conformal_quantiles",
    "ensemble_completeness",
    "final_packaging_class",
    "fragment_links",
    "gc_skew",
    "iter_sam",
    "load_quantiles",
    "match_contig_to_segment",
    "packaging_classes",
    "predict_set",
    "calibrated_probability",
    "load_curve",
    "parse_gfa",
    "parse_paths",
    "path_circular",
    "reconcile_fragments",
    "resolve_genomes",
    "resolve_gfa",
    "score_all",
    "score_contig",
    "summarise",
    "terminal_repeat",
    "terminus_and_packaging",
    "terminus_stats",
    "write_reconciliation_tsv",
    "write_resolution_tsv",
    "write_scores_tsv",
    "write_signals_tsv",
]
