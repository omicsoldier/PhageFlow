"""Assembly-graph topology from a GFA1 file (SPAdes ``assembly_graph.gfa``).

The assembly graph records how the assembler's unitigs/edges connect. A
complete circular phage genome that the assembler could not linearise into a
single contig frequently survives in the graph as a **closed loop** — a
self-looping segment, or a simple cycle of a few segments with no branches.
Recovering that topology is an orthogonal completeness signal: it is derived
from the graph connectivity, independently of the contig *sequence* (terminal
repeats, GC skew) and of *read depth* (coverage uniformity).

This is the short-read, Gurobi-free counterpart to the graph step of Phables
(Mallawaarachchi et al. 2023, Bioinformatics 39:btad586), which resolves viral
genomes from assembly graphs using an integer linear program solved with the
proprietary Gurobi optimiser. Here we detect the unambiguous closed components
(self-loops and simple cycles) using only standard-library graph traversal; the
unambiguous fragment shapes are reconciled in ``reconcile.py`` (networkx, no
Gurobi), while branch-resolving disambiguation (the part that truly needs
optimisation) remains future work.

GFA1 link semantics
-------------------
``L A oA B oB <overlap>`` joins one end of segment ``A`` to one end of
segment ``B``. With orientation ``+`` the link leaves ``A`` from its right
(3') end and enters ``B`` at its left (5') end; ``-`` flips the end used::

    source end = (A, "R") if oA == "+" else (A, "L")
    target end = (B, "L") if oB == "+" else (B, "R")

Modelling each segment as two ends joined by the segment body, a component is
circular when, starting from one end and alternately crossing a segment body
and a (unique) link, the walk returns to its start having used exactly one
link at every end. Self-loops are the size-1 case of that same walk.

Only the standard library is used.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import NamedTuple, Optional

_LEN_RE = re.compile(r"length_(\d+)")
_COV_RE = re.compile(r"cov_([\d.]+)")
_LN_TAG = re.compile(r"\bLN:i:(\d+)\b")
_DP_TAG = re.compile(r"\bdp:f:([\d.]+)\b")
_KC_TAG = re.compile(r"\bKC:i:(\d+)\b")

_End = tuple[str, str]  # (segment_name, "L" | "R")


class GfaSegment(NamedTuple):
    """One GFA segment (assembly-graph edge)."""

    name: str
    length: int
    depth: Optional[float]  # read depth if available (dp tag, else KC-derived), else None


def parse_gfa(path: Path | str) -> tuple[dict[str, GfaSegment], list[tuple[str, str, str, str]]]:
    """Parse a GFA1 file into ``(segments, links)``.

    ``segments`` maps name → :class:`GfaSegment`. Length is taken from the
    ``LN:i:`` tag when present, else from the inline sequence length. Depth is
    taken from ``dp:f:`` when present; otherwise, if a ``KC:i:`` k-mer count is
    present, a length-normalised proxy ``KC / length`` is used (monotonic in
    depth, adequate for the relative matching this module needs).

    ``links`` is a list of ``(A, orientA, B, orientB)`` tuples (overlap field
    discarded). A missing or unreadable file yields empty containers rather
    than raising, so the caller can treat graph topology as simply unavailable.
    """
    segments: dict[str, GfaSegment] = {}
    links: list[tuple[str, str, str, str]] = []
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return segments, links

    try:
        with open(p) as fh:
            for line in fh:
                if not line or line[0] not in ("S", "L"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if parts[0] == "S" and len(parts) >= 3:
                    name = parts[1]
                    seq = parts[2]
                    rest = "\t".join(parts[3:])
                    m = _LN_TAG.search(rest)
                    length = int(m.group(1)) if m else (0 if seq == "*" else len(seq))
                    depth: Optional[float] = None
                    md = _DP_TAG.search(rest)
                    if md:
                        depth = float(md.group(1))
                    else:
                        mk = _KC_TAG.search(rest)
                        if mk and length > 0:
                            depth = int(mk.group(1)) / length
                    segments[name] = GfaSegment(name, length, depth)
                elif parts[0] == "L" and len(parts) >= 5:
                    links.append((parts[1], parts[2], parts[3], parts[4]))
    except (OSError, ValueError):
        return {}, []

    return segments, links


def _source_end(name: str, orient: str) -> _End:
    return (name, "R") if orient == "+" else (name, "L")


def _target_end(name: str, orient: str) -> _End:
    return (name, "L") if orient == "+" else (name, "R")


# SPAdes writes the graph under these names (newest first); the bare
# ``assembly_graph.gfa`` of older releases is kept last for compatibility. Only
# the ``*_with_scaffolds`` graph carries ``P`` (path) lines, so it is preferred:
# it lets circularity be decided on the actual contig path (see path_circular).
_GFA_NAMES = (
    "assembly_graph_with_scaffolds.gfa",
    "assembly_graph_after_simplification.gfa",
    "assembly_graph.gfa",
)


def resolve_gfa(spades_dir: Path | str) -> Optional[Path]:
    """Return the assembly graph SPAdes actually wrote in *spades_dir*, or None.

    SPAdes has not written a file literally named ``assembly_graph.gfa`` for
    several major versions; it writes ``assembly_graph_with_scaffolds.gfa`` and
    ``assembly_graph_after_simplification.gfa``. Resolving the real name keeps
    the graph-circularity signal alive instead of silently absent.
    """
    d = Path(spades_dir)
    for name in _GFA_NAMES:
        p = d / name
        if p.exists() and p.stat().st_size > 0:
            return p
    return None


def parse_paths(path: Path | str) -> dict[str, list[tuple[str, str]]]:
    """Parse GFA1 ``P`` lines into ``contig_name → [(segment, orient), …]``.

    A SPAdes ``P`` line names a contig/scaffold exactly as the ``contigs.fasta``
    header does (e.g. ``NODE_1_length_40555_cov_16.030815``) and lists the
    oriented segments it walks (``5957+,5689+,705-,5689+``). A missing or
    unreadable file yields an empty map rather than raising.
    """
    paths: dict[str, list[tuple[str, str]]] = {}
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return paths
    try:
        with open(p) as fh:
            for line in fh:
                if not line.startswith("P\t"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                steps: list[tuple[str, str]] = []
                for tok in parts[2].split(","):
                    tok = tok.strip()
                    if tok and tok[-1] in ("+", "-"):
                        steps.append((tok[:-1], tok[-1]))
                if steps:
                    paths[parts[1]] = steps
    except (OSError, ValueError):
        return {}
    return paths


def path_circular(
    paths: dict[str, list[tuple[str, str]]],
    links: list[tuple[str, str, str, str]],
) -> set[str]:
    """Return the contig names whose path closes into a cycle.

    A contig walk is circular when a link joins the exit end of its last
    oriented segment back to the entry end of its first — i.e. the path returns
    to where it started. This ties circularity to the *actual contig* (by name),
    so it works for multi-segment contigs (a circular genome with a collapsed
    terminal repeat spans several edges) that no single-segment length match or
    simple-cycle component walk can capture. The size-1 path (a self-looping
    single edge) is the degenerate case of the same test.
    """
    adj: dict[_End, set[_End]] = {}
    for a, oa, b, ob in links:
        s = _source_end(a, oa)
        t = _target_end(b, ob)
        adj.setdefault(s, set()).add(t)
        adj.setdefault(t, set()).add(s)

    circular: set[str] = set()
    for name, steps in paths.items():
        if not steps:
            continue
        first_seg, first_or = steps[0]
        last_seg, last_or = steps[-1]
        entry = _target_end(first_seg, first_or)   # where the path begins
        exit_ = _source_end(last_seg, last_or)      # where the path ends
        if entry in adj.get(exit_, ()):             # a link closes the walk
            circular.add(name)
    return circular


def circular_segments(
    segments: dict[str, GfaSegment],
    links: list[tuple[str, str, str, str]],
) -> set[str]:
    """Return the names of segments that lie on a *closed* graph component.

    A component is closed when a walk that alternately crosses a segment body
    and follows the unique link at the end it reaches returns to its starting
    end, with exactly one link incident at every end traversed. This captures:

      * self-looping segments (an isolated circular contig), and
      * simple multi-segment cycles with no branches,

    while excluding branching/tangled components, whose resolution requires the
    optimisation step left to future work. Only segments present in
    ``segments`` are considered; links referencing unknown segments are ignored.
    """
    # Build the link adjacency on segment ends: each end → set of partner ends.
    link_adj: dict[_End, set[_End]] = {}
    for a, oa, b, ob in links:
        if a not in segments or b not in segments:
            continue
        src = _source_end(a, oa)
        dst = _target_end(b, ob)
        link_adj.setdefault(src, set()).add(dst)
        link_adj.setdefault(dst, set()).add(src)

    def _other(end: _End) -> _End:
        name, side = end
        return (name, "R" if side == "L" else "L")

    circular: set[str] = set()
    handled: set[str] = set()

    for name in segments:
        if name in handled:
            continue
        start: _End = (name, "L")
        walk_segments: list[str] = []
        seen_ends: set[_End] = set()
        cur = start
        ok = True

        while True:
            if cur in seen_ends:
                # Returned to an already-visited end without closing cleanly.
                ok = False
                break
            seen_ends.add(cur)
            seg = cur[0]
            walk_segments.append(seg)
            body_exit = _other(cur)
            partners = link_adj.get(body_exit)
            if not partners or len(partners) != 1:
                ok = False  # dead-end or branch → not a simple cycle
                break
            nxt = next(iter(partners))
            # The link at body_exit must be reciprocal (exactly one partner on
            # each side) for the walk to be an unambiguous cycle.
            back = link_adj.get(nxt)
            if not back or len(back) != 1 or next(iter(back)) != body_exit:
                ok = False
                break
            if nxt == start:
                break  # closed the loop back to the starting end
            cur = nxt

        if ok and walk_segments:
            circular.update(walk_segments)
        handled.update(walk_segments)

    return circular


def match_contig_to_segment(
    contig_header: str,
    segments: dict[str, GfaSegment],
    length_tol: int = 1,
) -> Optional[str]:
    """Best-effort map a SPAdes contig header to a GFA segment name.

    SPAdes contig headers carry ``length_<L>`` and ``cov_<C>`` fields
    (optionally behind a ``SPAdes|`` source tag added by the assembly module).
    GFA segment *names* do not generally equal contig NODE numbers across
    SPAdes versions, so the match is made on length (within ``length_tol`` bp)
    and, among length-matches, on closest depth. Returns the segment name or
    ``None`` when no confident match exists (ambiguous ties return ``None``).
    """
    lm = _LEN_RE.search(contig_header)
    if not lm:
        return None
    target_len = int(lm.group(1))
    cm = _COV_RE.search(contig_header)
    target_cov = float(cm.group(1)) if cm else None

    candidates = [
        s for s in segments.values()
        if abs(s.length - target_len) <= length_tol
    ]
    if not candidates:
        return None
    if len(candidates) == 1:
        return candidates[0].name

    # Several segments share the length: disambiguate by depth when we can.
    if target_cov is not None and all(c.depth is not None for c in candidates):
        candidates.sort(key=lambda s: abs((s.depth or 0.0) - target_cov))
        if len(candidates) >= 2 and abs(
            (candidates[0].depth or 0.0) - target_cov
        ) == abs((candidates[1].depth or 0.0) - target_cov):
            return None  # genuine tie → not confident
        return candidates[0].name
    return None  # ambiguous length match with no depth to break the tie
