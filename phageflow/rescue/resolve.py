"""Genome resolution — turn per-contig evidence into resolved molecules.

The rescue subsystem measures signals per contig (`signals`, `score`), detects
assembly-graph circularity (`gfa`) and groups paired-end-linked contigs
(`reconcile`). This module performs the final **synthesis** the rest of the
pipeline needs: it answers, for one sample, *how many genomes (molecules) were
actually recovered, and in what state* — because a single biological genome can
leave the assembler as one circular contig, as several linear fragments of one
molecule, or as a tangle, and "N candidate contigs" must not be read as "N
genomes".

It is the short-read, Gurobi-free counterpart to the resolution step of Phables
(Mallawaarachchi et al. 2023, Bioinformatics 39:btad586): the unambiguous shapes
(a closed graph loop; a clean PE-linked path or cycle) are resolved, and the
genuinely ambiguous ones (branching tangles) are reported as such instead of
being forced into a single call.

Resolution classes
-------------------
Each resolved molecule carries a ``resolution``:

  * ``circular``   — a single contig closed in the assembly graph (or DTR), the
                     strongest "one complete genome" call;
  * ``complete``   — a single contig the rescue score classes complete without a
                     graph loop (e.g. ITR / terminus evidence);
  * ``multi-fragment`` — several contigs the paired-end linkage reconciles into
                     one molecule, with the group's structure (linear / circular
                     / pair / branching) carried through;
  * ``fragment``   — a lone contig with no closure and no linkage: an
                     unresolved piece, reported on its own.

A contig is assigned to **exactly one** molecule: graph/score-complete singletons
first, then multi-contig reconciliation groups, then the leftovers as fragments.
This makes the per-sample counts (complete vs multi-fragment vs unresolved) a
faithful, non-double-counting summary.

Only the standard library is used; inputs are plain data from the other rescue
modules, so this module never touches the filesystem except to write its TSV.
"""

from __future__ import annotations

from typing import NamedTuple, Optional, Sequence

from phageflow.rescue.reconcile import ReconcileGroup
from phageflow.rescue.score import RescueScore

_CIRCULAR = "circular"
_COMPLETE = "complete"
_MULTI = "multi-fragment"
_FRAGMENT = "fragment"


class ResolvedGenome(NamedTuple):
    """One molecule the resolution step recovered from a sample."""

    molecule_id: str
    resolution: str               # circular | complete | multi-fragment | fragment
    members: tuple[str, ...]      # contig(s) that make up this molecule
    n_contigs: int
    total_length: int
    structure: str                # reconciliation structure, "" for singletons
    confidence: float             # rescue confidence (singleton) or group conf.
    note: str


class ResolutionSummary(NamedTuple):
    """Per-sample roll-up of the resolved molecules."""

    n_molecules: int
    n_circular: int
    n_complete: int
    n_multi_fragment: int
    n_fragment: int
    n_input_contigs: int
    headline: str                 # one-line human summary


def resolve_genomes(
    scores: Sequence[RescueScore],
    groups: Sequence[ReconcileGroup],
    circular_contigs: Optional[set[str]] = None,
    lengths: Optional[dict[str, int]] = None,
) -> list[ResolvedGenome]:
    """Synthesise resolved molecules from per-contig and linkage evidence.

    Parameters
    ----------
    scores           : per-contig :class:`RescueScore` (from ``score_all``).
    groups           : :class:`ReconcileGroup` list (from ``reconcile_fragments``).
    circular_contigs : contig names closed in the assembly graph (``gfa``); a
                       singleton here is resolved as ``circular``.
    lengths          : contig id → length (bp); falls back to each score.length.

    Returns
    -------
    A list of :class:`ResolvedGenome`, each contig assigned to exactly one
    molecule, ordered circular/complete first, then multi-fragment, then
    leftover fragments; within a class by descending length.
    """
    circular_contigs = circular_contigs or set()
    lengths = dict(lengths or {})
    for s in scores:
        lengths.setdefault(s.contig, s.length)

    claimed: set[str] = set()
    molecules: list[ResolvedGenome] = []

    # 1) Multi-contig reconciliation groups claim their members first, so a
    #    fragment that is part of a resolved molecule is never also counted as a
    #    standalone piece. (A group of one is not a group — skip it.)
    for gi, grp in enumerate(groups, start=1):
        members = tuple(m for m in grp.contigs)
        if len(members) < 2:
            continue
        if any(m in claimed for m in members):
            continue  # overlapping groups: first (highest-confidence) wins
        claimed.update(members)
        total = grp.total_length or sum(lengths.get(m, 0) for m in members)
        molecules.append(ResolvedGenome(
            molecule_id=f"mol_grp{gi}",
            resolution=_MULTI,
            members=members,
            n_contigs=len(members),
            total_length=total,
            structure=grp.structure,
            confidence=grp.confidence,
            note=f"{len(members)} contigs linked by paired-end reads "
                 f"({grp.structure}); possible parts of one genome",
        ))

    # 2) Remaining contigs become singleton molecules, classed by their own
    #    evidence: graph-circular > score-complete > fragment.
    singles = [s for s in scores if s.contig not in claimed]
    singles.sort(key=lambda s: -lengths.get(s.contig, s.length))
    for s in singles:
        if s.contig in circular_contigs:
            resolution, note = _CIRCULAR, "single contig closed in assembly graph"
        elif s.completeness_class == _COMPLETE:
            resolution, note = _COMPLETE, f"complete by rescue signals ({s.rationale})"
        else:
            resolution, note = _FRAGMENT, f"unresolved {s.completeness_class}"
        molecules.append(ResolvedGenome(
            molecule_id=f"mol_{s.contig}",
            resolution=resolution,
            members=(s.contig,),
            n_contigs=1,
            total_length=lengths.get(s.contig, s.length),
            structure="",
            confidence=s.confidence,
            note=note,
        ))

    order = {_CIRCULAR: 0, _COMPLETE: 1, _MULTI: 2, _FRAGMENT: 3}
    molecules.sort(key=lambda m: (order[m.resolution], -m.total_length))
    return molecules


def summarise(molecules: Sequence[ResolvedGenome]) -> ResolutionSummary:
    """Roll resolved molecules up into per-sample counts and a headline."""
    n_circ = sum(1 for m in molecules if m.resolution == _CIRCULAR)
    n_comp = sum(1 for m in molecules if m.resolution == _COMPLETE)
    n_multi = sum(1 for m in molecules if m.resolution == _MULTI)
    n_frag = sum(1 for m in molecules if m.resolution == _FRAGMENT)
    n_input = sum(m.n_contigs for m in molecules)

    complete_total = n_circ + n_comp
    parts = []
    if complete_total:
        parts.append(f"{complete_total} complete genome(s)"
                     + (f" ({n_circ} circular)" if n_circ else ""))
    if n_multi:
        parts.append(f"{n_multi} multi-fragment molecule(s)")
    if n_frag:
        parts.append(f"{n_frag} unresolved fragment(s)")
    headline = (f"{len(molecules)} molecule(s) from {n_input} contig(s): "
                + ("; ".join(parts) if parts else "none"))

    return ResolutionSummary(
        n_molecules=len(molecules),
        n_circular=n_circ,
        n_complete=n_comp,
        n_multi_fragment=n_multi,
        n_fragment=n_frag,
        n_input_contigs=n_input,
        headline=headline,
    )


_TSV_HEADERS = [
    "molecule_id", "resolution", "n_contigs", "total_length",
    "structure", "confidence", "members", "note",
]


def write_resolution_tsv(molecules: Sequence[ResolvedGenome], path) -> "object":
    """Write the resolved molecules to a TSV. Returns the path."""
    from pathlib import Path
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(_TSV_HEADERS) + "\n")
        for m in molecules:
            row = {
                "molecule_id": m.molecule_id,
                "resolution": m.resolution,
                "n_contigs": m.n_contigs,
                "total_length": m.total_length,
                "structure": m.structure,
                "confidence": m.confidence,
                "members": "|".join(m.members),
                "note": m.note,
            }
            fh.write("\t".join(str(row[h]) for h in _TSV_HEADERS) + "\n")
    return path
