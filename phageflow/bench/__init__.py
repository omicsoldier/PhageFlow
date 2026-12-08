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

from phageflow.bench.evaluate import calibration_report, pair_confidence_with_truth
from phageflow.bench.fragment import (
    Fragment,
    fragment_genome,
    truth_labels,
    write_fragments_fasta,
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
from phageflow.bench.simulate import simulate_sam
from phageflow.bench.truth import TruthGenome, synthesize_genome

__all__ = [
    "Confusion",
    "Fragment",
    "ReliabilityBin",
    "TruthGenome",
    "apply_isotonic",
    "auroc",
    "brier_score",
    "calibration_report",
    "confusion_at",
    "fragment_genome",
    "pair_confidence_with_truth",
    "pav_isotonic",
    "reliability_bins",
    "simulate_sam",
    "synthesize_genome",
    "truth_labels",
    "write_fragments_fasta",
]
