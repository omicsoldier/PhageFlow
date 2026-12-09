"""Read-level packaging signals — termini pileup and paired-end contig linkage.

Two read-based signals complement the sequence/graph/coverage signals of
``rescue.signals``. Both are computed from the alignment of the sample's reads
to its own contigs (the BAM persisted by Module 04). To keep the rescue
subsystem dependency-free, the alignment is streamed through ``samtools view``
by the caller and parsed here with the standard library only; every function in
this module operates on an *iterable of SAM lines*, so it is fully unit-testable
with synthetic input and needs no ``samtools`` or ``pysam`` at test time.

1. Terminus / packaging signal (PhageTerm-style)
   ------------------------------------------------
   A phage that packages its DNA from a fixed physical end (a *cos* site, a
   *pac* site processed into a defined terminus, or a direct terminal repeat)
   produces sequencing reads whose 5' ends pile up at one genomic position far
   above the background. Garneau et al. 2017 (Sci Rep 7:8292, PhageTerm) exploit
   exactly this: the *starting-position coverage* (how many reads begin at each
   base) shows a sharp peak at the packaging terminus of a complete genome,
   whereas a randomly sheared fragment shows a flat start distribution.

   For each contig and strand we count read 5'-start positions and report
   ``tau`` = (reads starting at the top position) / (mean reads-per-base),
   i.e. how many fold above a uniform start distribution the strongest terminus
   is. A high ``tau`` is orthogonal evidence of a complete, correctly-terminated
   genome; it fails differently from terminal-repeat detection (which is
   sequence-only) because it is driven by the *library's* read starts.

2. Paired-end fragment linkage
   -----------------------------
   When a genome is split across several contigs, read pairs that bridge the
   split map with one mate on each contig. Counting such cross-contig pairs
   yields a linkage graph whose edges say "these two contigs are parts of one
   molecule". This is the raw evidence consumed by the fragment-reconciliation
   step (``reconcile.py``); here we only measure and report the per-pair links.

3. Packaging-strategy classification (descriptive)
   -----------------------------------------------
   The same read-start pileup that yields ``tau`` also carries the *shape* of the
   terminus, which reflects the phage's DNA-packaging strategy (Garneau et al.
   2017; Casjens & Gilcrease 2009, Methods Mol Biol 502:91). From the per-strand
   peaks alone we distinguish, short-read-only:

     - ``cos``  — a significant start peak on **both** strands flanking one
       junction (the two single-strand nicks of a cohesive-end genome, λ-like);
     - ``pac``  — a significant peak on a **single** strand (directional, headful
       *pac*-site packaging, P22/T4-like, the other end circularly permuted);
     - ``undetermined`` — no significant read-start terminus (random shearing,
       an incomplete fragment, or headful packaging with no detectable *pac*).

   A **direct terminal repeat** in the *sequence* (``termini.terminal_repeat``)
   overrides the read call to ``DTR`` (terminally redundant / T7-like), since
   that is the strongest and most specific packaging signature.

   This classification is **descriptive**: it is reported in its own table and
   does **not** feed the rescue-confidence noisy-OR. The ``tau``/``has_terminus``
   signal and its weight are unchanged. Because this call is descriptive and never
   scored, the simulation benchmark (which calibrates the scored confidence) does
   not tune it: the peak-significance thresholds and the cohesive-end co-location
   window below stay fixed heuristics.

Only the standard library is used here.
"""

from __future__ import annotations

import re
from collections import Counter, defaultdict
from typing import Iterable, Iterator, NamedTuple, Optional

# SAM FLAG bits
_UNMAPPED = 0x4
_REVERSE = 0x10
_SECONDARY = 0x100
_SUPPLEMENTARY = 0x800

# CIGAR operations that consume reference bases.
_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_REF_CONSUMING = frozenset("MDN=X")

# Terminus-call heuristics (measurement thresholds, not a tuned classifier).
_DEFAULT_TAU_MIN = 20.0   # top start position >= 20x the uniform expectation
_DEFAULT_PEAK_MIN = 20    # and backed by at least this many reads
# Max distance (bp, circular) between the two strand peaks to call cohesive ends.
# Accommodates the single-strand overhang (λ cos = 12 nt) plus assembly/rounding
# noise; a fixed heuristic (this descriptive call is not scored or calibrated).
_DEFAULT_COS_WINDOW = 20


class SamRecord(NamedTuple):
    """Minimal parsed SAM alignment (only the fields the signals need)."""

    qname: str
    flag: int
    rname: str
    pos: int          # 1-based leftmost mapped position
    rnext: str        # reference of the mate ('=' same, '*' none)
    ref_span: int     # reference bases consumed (from CIGAR)

    @property
    def is_reverse(self) -> bool:
        return bool(self.flag & _REVERSE)

    @property
    def five_prime(self) -> int:
        """1-based genomic position of the read's 5' end."""
        if self.is_reverse:
            return self.pos + max(self.ref_span, 1) - 1
        return self.pos


class TerminusStat(NamedTuple):
    """Per-contig termini / packaging summary."""

    tau: float            # peak starts / mean starts-per-base (fold enrichment)
    peak: int             # read count at the strongest start position
    position: int         # 1-based position of that peak
    strand: str           # "+" or "-"
    n_reads: int          # mapped primary reads on the contig
    has_terminus: bool    # tau and peak both clear the thresholds


def _ref_span(cigar: str) -> int:
    """Reference bases consumed by a CIGAR string (0 for '*')."""
    if cigar == "*":
        return 0
    return sum(int(n) for n, op in _CIGAR_RE.findall(cigar) if op in _REF_CONSUMING)


def iter_sam(lines: Iterable[str]) -> Iterator[SamRecord]:
    """Parse SAM lines into primary mapped :class:`SamRecord` objects.

    Header lines ('@...'), unmapped, secondary and supplementary alignments are
    skipped, so callers see one record per read per primary placement.
    """
    for line in lines:
        if not line or line[0] == "@":
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        try:
            flag = int(f[1])
        except ValueError:
            continue
        if flag & (_UNMAPPED | _SECONDARY | _SUPPLEMENTARY):
            continue
        rname = f[2]
        if rname == "*":
            continue
        try:
            pos = int(f[3])
        except ValueError:
            continue
        yield SamRecord(
            qname=f[0], flag=flag, rname=rname, pos=pos,
            rnext=f[6], ref_span=_ref_span(f[5]),
        )


def _start_pileups(
    records: Iterable[SamRecord],
) -> tuple[dict[str, dict[str, Counter]], Counter]:
    """One pass over alignments → per-contig, per-strand 5'-start Counters.

    Shared by :func:`terminus_stats` and the packaging classifier so both derive
    from a single stream of the BAM.
    """
    starts: dict[str, dict[str, Counter]] = defaultdict(
        lambda: {"+": Counter(), "-": Counter()}
    )
    n_reads: Counter = Counter()
    for rec in records:
        strand = "-" if rec.is_reverse else "+"
        starts[rec.rname][strand][rec.five_prime] += 1
        n_reads[rec.rname] += 1
    return starts, n_reads


def _strand_stat(counter: Counter, length: int):
    """Top start position of one strand: ``(peak_pos, peak, tau)`` or ``None``.

    ``tau`` is returned **unrounded** so callers apply thresholds before any
    rounding (preserving the exact terminus-call behaviour).
    """
    if not counter:
        return None
    peak_pos, peak = max(counter.items(), key=lambda kv: kv[1])
    strand_total = sum(counter.values())
    # Uniform expectation: this strand's starts spread over the contig (or over
    # the observed start span when the length is unknown).
    span = length if length > 0 else (max(counter) - min(counter) + 1)
    expected = strand_total / span if span > 0 else strand_total
    tau = peak / expected if expected > 0 else 0.0
    return peak_pos, peak, tau


def _terminus_from_pileups(
    starts: dict[str, dict[str, Counter]],
    n_reads: Counter,
    lengths: dict[str, int],
    tau_min: float,
    peak_min: int,
) -> dict[str, TerminusStat]:
    out: dict[str, TerminusStat] = {}
    for contig, by_strand in starts.items():
        total = n_reads[contig]
        length = lengths.get(contig, 0)
        best: Optional[TerminusStat] = None
        for strand, counter in by_strand.items():
            st = _strand_stat(counter, length)
            if st is None:
                continue
            peak_pos, peak, tau = st
            if best is None or tau > best.tau:
                best = TerminusStat(
                    tau=round(tau, 2), peak=peak, position=peak_pos,
                    strand=strand, n_reads=total,
                    has_terminus=(tau >= tau_min and peak >= peak_min),
                )
        if best is not None:
            out[contig] = best
    return out


def terminus_stats(
    records: Iterable[SamRecord],
    lengths: dict[str, int],
    tau_min: float = _DEFAULT_TAU_MIN,
    peak_min: int = _DEFAULT_PEAK_MIN,
) -> dict[str, TerminusStat]:
    """Compute the per-contig termini/packaging statistic.

    Parameters
    ----------
    records : parsed primary alignments (e.g. from :func:`iter_sam`).
    lengths : contig id → length (bp); used as the denominator for the uniform
              start-density expectation. Contigs absent from ``lengths`` are
              scored against their observed start span instead.

    Returns
    -------
    contig id → :class:`TerminusStat`. Only contigs with at least one mapped
    read are present.
    """
    starts, n_reads = _start_pileups(records)
    return _terminus_from_pileups(starts, n_reads, lengths, tau_min, peak_min)


class PackagingCall(NamedTuple):
    """Per-contig DNA-packaging-strategy classification (descriptive)."""

    contig: str
    read_class: str       # "cos" | "pac" | "undetermined" (read-evidence only)
    tau_fwd: float
    pos_fwd: int
    peak_fwd: int
    tau_rev: float
    pos_rev: int
    peak_rev: int
    n_reads: int
    rationale: str


def _circ_delta(a: int, b: int, length: int) -> int:
    """Smallest distance between two positions, wrapping on a circular contig."""
    d = abs(a - b)
    if length > 0:
        d = min(d, length - d)
    return d


def _packaging_from_pileups(
    starts: dict[str, dict[str, Counter]],
    n_reads: Counter,
    lengths: dict[str, int],
    tau_min: float,
    peak_min: int,
    cos_window: int,
) -> dict[str, PackagingCall]:
    out: dict[str, PackagingCall] = {}
    for contig, by_strand in starts.items():
        length = lengths.get(contig, 0)
        fwd = _strand_stat(by_strand["+"], length)
        rev = _strand_stat(by_strand["-"], length)

        def _sig(st) -> bool:
            return st is not None and st[2] >= tau_min and st[1] >= peak_min

        fwd_sig, rev_sig = _sig(fwd), _sig(rev)

        if fwd_sig and rev_sig and _circ_delta(fwd[0], rev[0], length) <= cos_window:
            read_class = "cos"
            why = (f"significant start peak on both strands {cos_window} bp apart "
                   f"(Δ={_circ_delta(fwd[0], rev[0], length)} bp) — cohesive ends")
        elif fwd_sig and rev_sig:
            read_class = "undetermined"
            why = ("significant peaks on both strands but not co-located "
                   f"(Δ={_circ_delta(fwd[0], rev[0], length)} bp) — ambiguous")
        elif fwd_sig or rev_sig:
            strand = "+" if fwd_sig else "-"
            read_class = "pac"
            why = (f"significant start peak on the {strand} strand only — "
                   "directional / headful pac-site packaging")
        else:
            read_class = "undetermined"
            why = "no significant read-start terminus"

        out[contig] = PackagingCall(
            contig=contig, read_class=read_class,
            tau_fwd=round(fwd[2], 2) if fwd else 0.0,
            pos_fwd=fwd[0] if fwd else 0, peak_fwd=fwd[1] if fwd else 0,
            tau_rev=round(rev[2], 2) if rev else 0.0,
            pos_rev=rev[0] if rev else 0, peak_rev=rev[1] if rev else 0,
            n_reads=n_reads[contig], rationale=why,
        )
    return out


def packaging_classes(
    records: Iterable[SamRecord],
    lengths: dict[str, int],
    tau_min: float = _DEFAULT_TAU_MIN,
    peak_min: int = _DEFAULT_PEAK_MIN,
    cos_window: int = _DEFAULT_COS_WINDOW,
) -> dict[str, PackagingCall]:
    """Classify each contig's packaging strategy from the read-start pileup.

    Returns contig id → :class:`PackagingCall` (read-evidence class only; apply
    :func:`final_packaging_class` to fold in the sequence terminal repeat).
    """
    starts, n_reads = _start_pileups(records)
    return _packaging_from_pileups(starts, n_reads, lengths, tau_min, peak_min, cos_window)


def terminus_and_packaging(
    records: Iterable[SamRecord],
    lengths: dict[str, int],
    tau_min: float = _DEFAULT_TAU_MIN,
    peak_min: int = _DEFAULT_PEAK_MIN,
    cos_window: int = _DEFAULT_COS_WINDOW,
) -> tuple[dict[str, TerminusStat], dict[str, PackagingCall]]:
    """Terminus statistic **and** packaging classification from one BAM pass.

    The terminus result is byte-identical to :func:`terminus_stats`; both are
    derived from the same per-strand start pileup so the stream is read once.
    """
    starts, n_reads = _start_pileups(records)
    term = _terminus_from_pileups(starts, n_reads, lengths, tau_min, peak_min)
    pack = _packaging_from_pileups(starts, n_reads, lengths, tau_min, peak_min, cos_window)
    return term, pack


def final_packaging_class(read_class: str, terminal_repeat_kind: str) -> str:
    """Fold the sequence terminal repeat into the read-evidence class.

    A direct terminal repeat (DTR) is the strongest, most specific packaging
    signature, so it overrides the read call. Everything else keeps the
    read-evidence class.
    """
    if (terminal_repeat_kind or "").upper() == "DTR":
        return "DTR"
    return read_class


class FragmentLink(NamedTuple):
    """A paired-end linkage between two contigs."""

    contig_a: str
    contig_b: str
    n_links: int   # number of read pairs bridging the two contigs


def fragment_links(
    records: Iterable[SamRecord],
    min_links: int = 1,
) -> list[FragmentLink]:
    """Count read pairs whose mates map to *different* contigs.

    Each bridging pair is reported by both mates (mate ``rnext`` naming the
    other contig), so raw observations are halved to obtain pair counts. Links
    with fewer than ``min_links`` pairs are dropped. Results are sorted by
    descending link count, then contig names, for stable output.
    """
    raw: Counter = Counter()
    for rec in records:
        mate = rec.rnext
        if mate in ("=", "*") or mate == rec.rname:
            continue
        key = tuple(sorted((rec.rname, mate)))
        raw[key] += 1

    links: list[FragmentLink] = []
    for (a, b), observed in raw.items():
        pairs = observed // 2 if observed >= 2 else observed
        if pairs >= min_links:
            links.append(FragmentLink(a, b, pairs))
    links.sort(key=lambda link: (-link.n_links, link.contig_a, link.contig_b))
    return links
