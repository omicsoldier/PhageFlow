"""Fragment reconciliation — group contigs that are parts of one genome.

A genome that fails to assemble into a single contig leaves several contigs
linked by the paired-end reads that bridge the breakpoints (``rescue.packaging``
measures those links). This module turns that linkage into **reconciliation
groups**: sets of contigs that the read evidence says belong to one molecule,
together with the arrangement (linear / circular / branching) and a support-
based confidence.

The linkage is modelled as a graph (contigs = nodes, bridging-pair counts =
weighted edges) and analysed with **networkx**. Connected components are the
candidate genome groups; a component's shape tells us the arrangement:

  * every node degree 2, a single closed loop   → **circular** genome
  * a simple path (two degree-1 ends)            → **linear** genome (**pair**
                                                    for the two-contig case)
  * anything with a branch                        → **branching** (ambiguous;
                                                    reported without an order)

This is the short-read, **Gurobi-free** counterpart to the graph-resolution
step of Phables (Mallawaarachchi et al. 2023, Bioinformatics 39:btad586), which
formulates genome recovery as an integer linear program solved with the
proprietary Gurobi optimiser. This module resolves the unambiguous shapes (paths
and cycles) and flags the rest for review; branch disambiguation via the assembly
graph and read-end orientation is future work. The reconciliation score is
support-based and transparent (distinct from the rescue completeness confidence).

networkx is imported lazily so the rest of the rescue subsystem stays importable
during environment upgrades where networkx is not yet installed.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple, Optional

from phageflow.rescue.packaging import FragmentLink

if TYPE_CHECKING:  # pragma: no cover - typing only
    pass

# Support → confidence shaping: conf rises with the weakest link's pair count.
_SUPPORT_K = 5.0
# A branch makes the arrangement ambiguous, so its confidence is discounted.
_STRUCT_FACTOR = {"circular": 1.0, "linear": 1.0, "pair": 1.0, "branching": 0.6}


class ReconcileGroup(NamedTuple):
    """A set of contigs that paired-end evidence groups into one molecule."""

    contigs: tuple[str, ...]      # members, in traversal order when resolvable
    n_contigs: int
    structure: str                # circular | linear | pair | branching
    total_length: int             # summed member lengths (0 when unknown)
    n_edges: int                  # linkage edges within the group
    min_support: int              # weakest bridging-pair count in the group
    order: str                    # "|"-joined traversal order, "" if ambiguous
    confidence: float             # support- and structure-based, in [0, 1]


def _require_networkx():
    try:
        import networkx as nx
    except ImportError as exc:  # pragma: no cover - environment-dependent
        raise ImportError(
            "fragment reconciliation requires networkx (declared in "
            "environment.yml / pyproject.toml). Install it with "
            "`pip install networkx` or `conda install networkx`."
        ) from exc
    return nx


def _structure(nx, H) -> str:
    n_nodes = H.number_of_nodes()
    n_edges = H.number_of_edges()
    degrees = [d for _, d in H.degree()]
    if n_nodes == 2:
        return "pair"
    if all(d == 2 for d in degrees) and n_edges == n_nodes:
        return "circular"
    if max(degrees) <= 2 and degrees.count(1) == 2 and n_edges == n_nodes - 1:
        return "linear"
    return "branching"


def _order(nx, H, structure: str) -> list[str]:
    """Traversal order of a group's contigs (empty for branching groups)."""
    if structure in ("linear", "pair"):
        endpoints = sorted(n for n, d in H.degree() if d == 1)
        start = endpoints[0] if endpoints else sorted(H.nodes())[0]
        return list(nx.dfs_preorder_nodes(H, source=start))
    if structure == "circular":
        start = sorted(H.nodes())[0]
        edges = nx.find_cycle(H, source=start)
        return [u for u, _v, *_ in edges]
    return []


def reconcile_fragments(
    links: list[FragmentLink],
    lengths: Optional[dict[str, int]] = None,
    min_support: int = 2,
) -> list[ReconcileGroup]:
    """Group linked contigs into candidate genomes.

    Parameters
    ----------
    links       : paired-end contig links (from ``rescue.packaging``).
    lengths     : contig id → length (bp) for group total-length; optional.
    min_support : drop links with fewer than this many bridging pairs before
                  building the graph.

    Returns
    -------
    One :class:`ReconcileGroup` per connected component of two or more contigs,
    sorted by descending confidence then size.
    """
    nx = _require_networkx()
    lengths = lengths or {}

    g = nx.Graph()
    for link in links:
        if link.n_links >= min_support:
            g.add_edge(link.contig_a, link.contig_b, weight=link.n_links)

    groups: list[ReconcileGroup] = []
    for comp in nx.connected_components(g):
        if len(comp) < 2:
            continue
        H = g.subgraph(comp)
        structure = _structure(nx, H)
        order_nodes = _order(nx, H, structure)
        members = tuple(order_nodes) if order_nodes else tuple(sorted(comp))

        weights = [d["weight"] for _, _, d in H.edges(data=True)]
        min_sup = min(weights) if weights else 0
        support_factor = min_sup / (min_sup + _SUPPORT_K) if min_sup else 0.0
        confidence = round(_STRUCT_FACTOR[structure] * support_factor, 4)

        groups.append(ReconcileGroup(
            contigs=members,
            n_contigs=len(members),
            structure=structure,
            total_length=sum(lengths.get(c, 0) for c in members),
            n_edges=H.number_of_edges(),
            min_support=min_sup,
            order=("|".join(order_nodes) if order_nodes else ""),
            confidence=confidence,
        ))

    groups.sort(key=lambda grp: (-grp.confidence, -grp.n_contigs, grp.contigs))
    return groups


_TSV_HEADERS = [
    "group", "n_contigs", "structure", "total_length",
    "n_edges", "min_support", "order", "confidence",
]


def write_reconciliation_tsv(groups: list[ReconcileGroup], path) -> "object":
    """Write the reconciliation groups to a TSV. Returns the path."""
    from pathlib import Path
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(_TSV_HEADERS) + "\n")
        for i, grp in enumerate(groups, start=1):
            row = {
                "group": f"group_{i}",
                "n_contigs": grp.n_contigs,
                "structure": grp.structure,
                "total_length": grp.total_length,
                "n_edges": grp.n_edges,
                "min_support": grp.min_support,
                "order": grp.order or ",".join(grp.contigs),
                "confidence": grp.confidence,
            }
            fh.write("\t".join(str(row[h]) for h in _TSV_HEADERS) + "\n")
    return path
