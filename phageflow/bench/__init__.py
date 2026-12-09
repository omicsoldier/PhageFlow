"""PhageFlow rescue benchmark harness (scaffold).

A dependency-free harness to **calibrate and validate** the genome-rescue
subsystem against ground truth. The pipeline is:

    synthesize genome (known truth)  →  fragment into contigs (known labels)
        →  simulate read-start pileup (SAM)  →  run rescue signals + score
        →  evaluate confidence vs. truth (calibration metrics)

v0 (this scaffold) provides the pure-Python core — truth genomes, fragmenter,
SAM-start simulator, and calibration metrics — so the whole loop runs in CI with
no external tool. Real Illumina read simulation (ART / InSilicoSeq), assembly,
and comparator runs (metaviralSPAdes + CheckV; Phables is optional and needs
Gurobi) are victus-side steps added on top. The harness only *measures* the
rescue score; it never alters it, and the per-signal strengths it will calibrate
stay the literature-informed priors until a calibration run replaces them.

Only the standard library is used here.
"""

from __future__ import annotations

from phageflow.bench.assemble import assemble, build_spades_cmd, spades_available
from phageflow.bench.evaluate import calibration_report, pair_confidence_with_truth
from phageflow.bench.figures import render_figures
from phageflow.bench.fragment import (
    Fragment,
    fragment_genome,
    truth_labels,
    write_fragments_fasta,
)
from phageflow.bench.harness import (
    BenchItem,
    default_panel,
    effective_mode,
    label_contigs_by_length,
    run_benchmark,
)
from phageflow.bench.mapreads import (
    build_depth_cmd,
    build_index_cmd,
    build_map_sort_cmd,
    coverage_tsv_from_bam,
    map_reads,
    mapper_available,
)
from phageflow.bench.metrics import (
    Confusion,
    ReliabilityBin,
    apply_isotonic,
    auroc,
    brier_score,
    confusion_at,
    pav_isotonic,
    reliability_bins,
)
from phageflow.bench.simreads import (
    reads_for_coverage,
    simulate_reads,
    simulator_available,
)
from phageflow.bench.simulate import simulate_sam
from phageflow.bench.truth import (
    TruthGenome,
    simulation_template,
    synthesize_genome,
)

__all__ = [
    "BenchItem",
    "Confusion",
    "Fragment",
    "ReliabilityBin",
    "TruthGenome",
    "apply_isotonic",
    "assemble",
    "auroc",
    "brier_score",
    "build_depth_cmd",
    "build_index_cmd",
    "build_map_sort_cmd",
    "build_spades_cmd",
    "calibration_report",
    "confusion_at",
    "coverage_tsv_from_bam",
    "default_panel",
    "effective_mode",
    "fragment_genome",
    "label_contigs_by_length",
    "map_reads",
    "mapper_available",
    "render_figures",
    "pair_confidence_with_truth",
    "pav_isotonic",
    "reads_for_coverage",
    "reliability_bins",
    "run_benchmark",
    "simulate_reads",
    "simulate_sam",
    "simulation_template",
    "simulator_available",
    "spades_available",
    "synthesize_genome",
    "truth_labels",
    "write_fragments_fasta",
]
