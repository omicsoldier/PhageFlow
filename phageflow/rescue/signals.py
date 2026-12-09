"""Per-contig rescue-signal measurement — orthogonal evidence table.

This module assembles, for every contig, the four orthogonal completeness /
circularity signals of the rescue subsystem into a single auditable table:

  1. ``terminal_repeat``  — DTR/ITR of the contig sequence         (termini.py)
  2. ``gc_skew``          — two-domain cumulative-skew coherence    (skew.py)
  3. ``graph_circular``   — closed assembly-graph component         (gfa.py)
  4. ``coverage_cv``      — read-depth uniformity                   (Module 04)

This module *measures and reports* these signals and the count of those that
agree on completeness; it does not score. The noisy-OR confidence and completeness
class (``score.py``, with the calibrated-probability layer) and the fragment
reconciliation (``reconcile.py``) consume this table downstream. Separating
measurement from scoring keeps every signal independently testable and the score
auditable against this table — the paper's Figure 1.

The coverage coefficient of variation is reused from Module 04's CoverM parser
rather than recomputed, so the two modules cannot disagree on how CV is
defined.
"""

from __future__ import annotations

from pathlib import Path
from typing import NamedTuple, Optional

from phageflow.rescue.gfa import (
    circular_segments,
    match_contig_to_segment,
    parse_gfa,
    parse_paths,
    path_circular,
)
from phageflow.rescue.packaging import TerminusStat
from phageflow.rescue.skew import gc_skew
from phageflow.rescue.termini import terminal_repeat

# Defaults for the "signal fired" decisions. These are deliberately lenient
# measurement thresholds, not a tuned classifier; the empirical calibration lives
# in the scoring layer (score.py / calibration.py), not here.
_DEFAULT_MIN_REPEAT = 20       # bp; shorter terminal matches are not specific
_DEFAULT_SKEW_WINDOWS = 100
_DEFAULT_MAX_SIGN_CHANGES = 2  # a coherent two-domain genome has <= 2 reversals
_DEFAULT_CV_MAX = 1.0          # CV <= 1 is uniform depth (Module 04 warns at CV>2)


class RescueSignal(NamedTuple):
    """Orthogonal rescue signals for a single contig."""

    contig: str
    length: int
    terminal_repeat_kind: Optional[str]   # "DTR" | "ITR" | None
    terminal_repeat_len: int
    gc_skew_sign_changes: int
    gc_skew_amplitude: float
    gc_content: float
    coverage_cv: Optional[float]          # None when coverage data is absent
    graph_circular: Optional[bool]        # None when graph/match is unavailable
    terminus_tau: Optional[float]         # read-start enrichment; None without BAM
    has_terminus: Optional[bool]          # True when tau+peak clear thresholds
    n_signals: int                        # how many of the signals fired
    signals: str                          # comma-separated names of fired signals


def _iter_fasta(path: Path):
    """Yield ``(id, sequence)`` for each record; id is the first header token."""
    name: Optional[str] = None
    parts: list[str] = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name = line[1:].split()[0].strip()
                parts = []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def _coverage_cv_map(coverage_tsv: Optional[Path], lengths: dict[str, int]) -> dict[str, float]:
    """Map contig → coverage CV, reusing Module 04's CoverM parser.

    Returns an empty map when the TSV is absent/empty so that coverage simply
    counts as an unavailable signal rather than an error.
    """
    if not coverage_tsv:
        return {}
    coverage_tsv = Path(coverage_tsv)
    if not coverage_tsv.exists() or coverage_tsv.stat().st_size == 0:
        return {}
    # Import lazily to avoid a hard import cycle at package load time.
    from phageflow.modules.coverage import _parse_coverage

    cv_map: dict[str, float] = {}
    for m in _parse_coverage(coverage_tsv, lengths=lengths):
        if m.get("mean_cov", 0.0) > 0:
            cv_map[m["contig"]] = m["cv"]
    return cv_map


def compute_rescue_signals(
    contigs_fa: Path | str,
    gfa_path: Optional[Path | str] = None,
    coverage_tsv: Optional[Path | str] = None,
    *,
    terminus_by_contig: Optional[dict[str, TerminusStat]] = None,
    min_len: int = 1,
    min_repeat: int = _DEFAULT_MIN_REPEAT,
    skew_windows: int = _DEFAULT_SKEW_WINDOWS,
    max_sign_changes: int = _DEFAULT_MAX_SIGN_CHANGES,
    cv_max: float = _DEFAULT_CV_MAX,
) -> list[RescueSignal]:
    """Measure the four orthogonal rescue signals for every contig.

    Parameters
    ----------
    contigs_fa   : contig FASTA (assembly NR contigs, or any viral subset).
    gfa_path     : SPAdes ``assembly_graph.gfa`` (optional). Absent → the
                   graph signal is reported as ``None`` for every contig.
    coverage_tsv : Module 04 CoverM output (optional). Absent → the coverage
                   signal is reported as ``None``.
    terminus_by_contig : per-contig read-start/packaging statistic, precomputed
                   by the caller from the persisted BAM (see
                   ``rescue.packaging``). Absent → the terminus signal is
                   reported as ``None``. Passed in (rather than streamed here)
                   so this function stays free of subprocess/samtools and fully
                   unit-testable.
    min_len      : skip contigs shorter than this (bp).

    Returns
    -------
    List of :class:`RescueSignal`, one per contig of length >= ``min_len``,
    in FASTA order.
    """
    contigs_fa = Path(contigs_fa)

    # Graph topology. Prefer per-contig circularity from the GFA ``P`` (path)
    # lines — that decides circularity on the actual contig walk and handles
    # multi-segment contigs (a circular genome with a collapsed terminal repeat).
    # Fall back to single-segment length matching against closed components when
    # the graph carries no path lines.
    segments, links = parse_gfa(gfa_path) if gfa_path else ({}, [])
    paths = parse_paths(gfa_path) if gfa_path else {}
    circ = circular_segments(segments, links) if segments else set()
    circ_paths = path_circular(paths, links) if paths else set()
    have_graph = bool(segments) or bool(paths)

    # Coverage CV per contig (reused from Module 04), keyed by contig id.
    lengths: dict[str, int] = {}
    seqs: list[tuple[str, str]] = []
    for cid, seq in _iter_fasta(contigs_fa):
        lengths[cid] = len(seq)
        seqs.append((cid, seq))
    cv_map = _coverage_cv_map(Path(coverage_tsv) if coverage_tsv else None, lengths)

    results: list[RescueSignal] = []
    for cid, seq in seqs:
        length = len(seq)
        if length < min_len:
            continue

        tr = terminal_repeat(seq, min_len=min_repeat)
        sk = gc_skew(seq, n_windows=skew_windows)

        graph_circular: Optional[bool] = None
        if cid in paths:
            graph_circular = cid in circ_paths           # authoritative: contig path
        elif have_graph:
            seg_name = match_contig_to_segment(cid, segments)
            graph_circular = (seg_name in circ) if seg_name is not None else None

        cv = cv_map.get(cid)

        ts = terminus_by_contig.get(cid) if terminus_by_contig else None
        terminus_tau = ts.tau if ts is not None else None
        has_terminus = ts.has_terminus if ts is not None else None

        fired: list[str] = []
        if tr.kind is not None:
            fired.append(f"terminal_repeat:{tr.kind}")
        if sk.sign_changes <= max_sign_changes:
            fired.append("skew_coherent")
        if cv is not None and cv <= cv_max:
            fired.append("coverage_uniform")
        if graph_circular:
            fired.append("graph_circular")
        if has_terminus:
            fired.append("terminus_peak")

        results.append(RescueSignal(
            contig=cid,
            length=length,
            terminal_repeat_kind=tr.kind,
            terminal_repeat_len=tr.length,
            gc_skew_sign_changes=sk.sign_changes,
            gc_skew_amplitude=round(sk.amplitude, 4),
            gc_content=round(sk.gc_content, 4),
            coverage_cv=(round(cv, 4) if cv is not None else None),
            graph_circular=graph_circular,
            terminus_tau=terminus_tau,
            has_terminus=has_terminus,
            n_signals=len(fired),
            signals=",".join(fired),
        ))

    return results


_TSV_HEADERS = [
    "contig", "length",
    "terminal_repeat_kind", "terminal_repeat_len",
    "gc_skew_sign_changes", "gc_skew_amplitude", "gc_content",
    "coverage_cv", "graph_circular",
    "terminus_tau", "has_terminus",
    "n_signals", "signals",
]


def _fmt(value) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "yes" if value else "no"
    return str(value)


def write_signals_tsv(rows: list[RescueSignal], path: Path | str) -> Path:
    """Write rescue signals to a TSV. Returns the written path."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(_TSV_HEADERS) + "\n")
        for r in rows:
            d = r._asdict()
            fh.write("\t".join(_fmt(d[h]) for h in _TSV_HEADERS) + "\n")
    return path
