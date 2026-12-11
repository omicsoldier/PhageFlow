"""Optional ANI channel for inter-candidate comparison (Pyskani / skani).

Module 13 (`compare`) quantifies how the phage genomes recovered from one sample
relate to each other with a VIRIDIC-style blastn intergenomic-similarity matrix.
That alignment-based similarity is the right measure near the species boundary,
but it is slow on many candidates and conflates alignment coverage with
identity. This module adds an **orthogonal, alignment-free ANI matrix** using
**skani** through its pure-Python bindings **Pyskani** (Larralde 2025, NAR
Genom. Bioinform. 7:lqaf095; skani: Shaw & Yu 2023, Nat. Methods 20:1661).

skani estimates average nucleotide identity from sparse k-mer sketches with an
orthology correction, so it is fast and robust on fragmented, incomplete
assemblies — exactly the draft/partial genomes PhageFlow recovers — and reports
both ANI and the aligned fraction. It is reported **alongside** the VIRIDIC-style
matrix, never replacing it: the two agree on clearly-same / clearly-different
pairs and bracket the uncertain ones.

Pyskani is an **optional** dependency. When it is not importable this module
reports that the ANI channel is unavailable and the pipeline proceeds on the
blastn matrix alone — nothing here is fatal, and no external binary is required
(Pyskani is a self-contained Rust/Python wheel, no skani install needed).

The FASTA reading and matrix writing are kept independent of Pyskani so they can
be tested without the optional wheel present.
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional


def pyskani_available() -> bool:
    """True if the optional Pyskani binding can be imported."""
    import importlib.util
    try:
        return importlib.util.find_spec("pyskani") is not None
    except (ImportError, ValueError):
        return False


def _read_contigs(genome: Path) -> list[bytes]:
    """Read a FASTA into a list of contig sequences (bytes), one per record."""
    contigs: list[bytes] = []
    cur: list[str] = []
    try:
        with open(genome) as fh:
            for line in fh:
                if line.startswith(">"):
                    if cur:
                        contigs.append("".join(cur).encode())
                        cur = []
                else:
                    cur.append(line.strip())
        if cur:
            contigs.append("".join(cur).encode())
    except OSError:
        return []
    return [c for c in contigs if c]


def compute_ani(genomes: list[Path]) -> Optional[dict[frozenset, float]]:
    """All-vs-all ANI (%) between candidate genomes via Pyskani.

    Returns ``{frozenset({A, B}): ani_percent}`` for every pair skani reports a
    hit for (symmetric, the larger of the two directional identities), or
    ``None`` when Pyskani is unavailable or fewer than two genomes are given.
    Never raises: a per-genome sketch/query failure is skipped.
    """
    if len(genomes) < 2 or not pyskani_available():
        return None

    import pyskani

    db = pyskani.Database()
    names: list[str] = []
    seqs: dict[str, list[bytes]] = {}
    for g in genomes:
        name = g.stem
        contigs = _read_contigs(g)
        if not contigs:
            continue
        try:
            db.sketch(name, *contigs)
        except Exception:
            continue
        names.append(name)
        seqs[name] = contigs

    if len(names) < 2:
        return None

    ani: dict[frozenset, float] = {}
    for name in names:
        try:
            hits = db.query(name, *seqs[name])
        except Exception:
            continue
        for hit in hits:
            ref = getattr(hit, "reference_name", None)
            ident = getattr(hit, "identity", None)
            if ref is None or ident is None or ref == name:
                continue
            pct = round(float(ident) * 100.0, 2)
            key = frozenset({name, ref})
            ani[key] = max(ani.get(key, 0.0), pct)
    return ani


def _hit_fraction(hit) -> Optional[float]:
    """Best-effort aligned fraction (0–1) from a Pyskani Hit.

    skani reports an aligned fraction for the query and the reference; the
    Pyskani binding has exposed these under a few attribute spellings across
    versions. Return the larger of whatever is present, or ``None`` when no
    aligned-fraction attribute is found (so callers can fall back rather than
    treat an unknown fraction as zero).
    """
    vals: list[float] = []
    for q_attr, r_attr in (
        ("query_fraction", "reference_fraction"),
        ("af_query", "af_ref"),
        ("align_fraction_query", "align_fraction_ref"),
    ):
        qv = getattr(hit, q_attr, None)
        rv = getattr(hit, r_attr, None)
        if qv is not None:
            vals.append(float(qv))
        if rv is not None:
            vals.append(float(rv))
    return max(vals) if vals else None


def compute_ani_af(
    seqs: dict,
) -> Optional[dict[frozenset, tuple[float, float]]]:
    """All-vs-all ANI (%) and aligned fraction (%) between candidates via Pyskani.

    ``seqs`` maps a candidate name to its sequence — a ``str``/``bytes`` for a
    single contig, or a list of contig ``bytes``. Returns
    ``{frozenset({A, B}): (ani_percent, aligned_fraction_percent)}`` for every
    pair skani reports (keeping the strongest, highest-ANI direction), or
    ``None`` when Pyskani is unavailable, fewer than two usable genomes are
    given, or Pyskani does not expose an aligned fraction. Returning ``None`` in
    the last case is deliberate: the caller then falls back to an alignment
    method rather than silently under-dereplicating on a missing fraction.

    Alignment-based ANI/AF is robust to a circular genome assembled with a
    different start position or strand — the whole-genome fraction is unchanged
    by rotation — which is exactly the redundancy an linear-containment check
    misses (Shaw & Yu 2023, Nat Methods 20:1661; thresholds per MIUViG, Roux et
    al. 2019, Nat Biotechnol 37:29, and CheckV, Nayfach et al. 2021, Nat
    Biotechnol 39:578). Never raises: a per-genome failure is skipped.
    """
    names = [n for n, s in seqs.items() if s]
    if len(names) < 2 or not pyskani_available():
        return None

    import pyskani

    db = pyskani.Database()
    stored: dict[str, list[bytes]] = {}
    for n in names:
        s = seqs[n]
        if isinstance(s, (list, tuple)):
            contigs = [c if isinstance(c, bytes) else str(c).encode() for c in s]
        else:
            contigs = [s if isinstance(s, bytes) else str(s).encode()]
        contigs = [c for c in contigs if c]
        if not contigs:
            continue
        try:
            db.sketch(n, *contigs)
        except Exception:
            continue
        stored[n] = contigs

    if len(stored) < 2:
        return None

    out: dict[frozenset, tuple[float, float]] = {}
    saw_fraction = False
    for n in stored:
        try:
            hits = db.query(n, *stored[n])
        except Exception:
            continue
        for hit in hits:
            ref = getattr(hit, "reference_name", None)
            ident = getattr(hit, "identity", None)
            if ref is None or ident is None or ref == n:
                continue
            af = _hit_fraction(hit)
            if af is not None:
                saw_fraction = True
            ani = round(float(ident) * 100.0, 2)
            afp = round((af if af is not None else 0.0) * 100.0, 2)
            key = frozenset({n, ref})
            prev = out.get(key)
            if prev is None or ani > prev[0]:
                out[key] = (ani, afp)

    if not out or not saw_fraction:
        return None
    return out


def write_ani_matrix(
    ani: dict[frozenset, float], cands: list[str], path: Path
) -> Path:
    """Write a symmetric ANI (%) matrix TSV over *cands*. Returns the path.

    The diagonal is 100.00; a pair skani reported no hit for is left blank
    (below skani's ~80% ANI horizon, i.e. effectively unrelated).
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("candidate\t" + "\t".join(cands) + "\n")
        for a in cands:
            cells = []
            for b in cands:
                if a == b:
                    cells.append("100.00")
                else:
                    v = ani.get(frozenset({a, b}))
                    cells.append(f"{v:.2f}" if v is not None else "")
            fh.write(a + "\t" + "\t".join(cells) + "\n")
    return path
