"""Cumulative GC-skew structure as a genome-completeness signal.

GC skew is the strand compositional asymmetry ``(G - C) / (G + C)``. In a
complete double-stranded genome with a single, fixed replication origin and
terminus, the *cumulative* skew traces a characteristic two-domain "V" (or
inverted "Λ") shape: it descends monotonically along the leading strand of
one replichore to a global minimum at the origin, then ascends along the
other replichore to a global maximum at the terminus (Lobry 1996, Mol Biol
Evol 13:660; Grigoriev 1998, Nucleic Acids Res 26:2286).

A *complete* phage genome therefore tends to show a coherent cumulative skew
with few major direction changes — essentially two monotonic arms. A
*fragmented* or chimeric contig, lacking a single coherent origin/terminus
organisation, produces an incoherent skew that reverses direction many
times. The number of major sign reversals in the windowed skew is thus a
cheap, assembler-independent, orthogonal completeness signal that fails for
different reasons than terminal-repeat or coverage signals.

This is a *supporting* signal, not a determinant: some complete genomes have
weak skew and some fragments happen to look coherent, which is precisely why
it is combined with orthogonal evidence rather than used alone.

Method (v0)
-----------
1. Bin the sequence into ``n_windows`` equal windows (default 100).
2. For each window compute the local skew ``(G - C) / (G + C)`` (0 when the
   window has no G or C).
3. Count *major* sign reversals: transitions between a run of positive and a
   run of negative window-skew, ignoring windows at or below ``flat_eps``
   (treated as neutral so that near-zero noise does not inflate the count).
4. Report the cumulative-skew amplitude (max - min of the running sum,
   normalised by sequence length) and the fractional positions of the global
   minimum and maximum of the cumulative curve.

Only the standard library is used.
"""

from __future__ import annotations

from typing import NamedTuple


class GcSkew(NamedTuple):
    """Windowed GC-skew summary for one sequence.

    sign_changes : number of major direction reversals in the windowed skew
                   (0-2 is typical of a coherent, complete genome).
    amplitude    : (max - min) of the cumulative skew, divided by sequence
                   length — the depth of the two-domain structure.
    min_frac     : fractional position (0-1) of the cumulative-skew minimum
                   (origin proxy).
    max_frac     : fractional position (0-1) of the cumulative-skew maximum
                   (terminus proxy).
    gc_content   : overall GC fraction (0-1); reported for context.
    """

    sign_changes: int
    amplitude: float
    min_frac: float
    max_frac: float
    gc_content: float


def gc_skew(seq: str, n_windows: int = 100, flat_eps: float = 0.05) -> GcSkew:
    """Compute the windowed/cumulative GC-skew summary for ``seq``.

    Parameters
    ----------
    seq       : nucleotide sequence (ACGT, any case; other bases ignored).
    n_windows : number of equal windows to bin the sequence into. Windowing
                makes the sign-reversal count robust to base-level noise.
    flat_eps  : windows with |skew| <= flat_eps are treated as neutral and do
                not start or break a sign run.

    Returns
    -------
    GcSkew. For a sequence too short to window (< ``n_windows`` bases, or with
    no G/C at all) a neutral result is returned (sign_changes=0, amplitude=0).
    """
    seq = seq.strip().upper()
    n = len(seq)
    total_g = seq.count("G")
    total_c = seq.count("C")
    gc_total = total_g + total_c
    gc_content = gc_total / n if n else 0.0

    if n < max(n_windows, 2) or gc_total == 0:
        return GcSkew(0, 0.0, 0.0, 0.0, gc_content)

    win = n // n_windows
    window_skews: list[float] = []
    cumulative = 0.0
    cum_min = 0.0
    cum_max = 0.0
    cum_min_pos = 0
    cum_max_pos = 0

    for w in range(n_windows):
        start = w * win
        end = n if w == n_windows - 1 else (w + 1) * win
        chunk = seq[start:end]
        g = chunk.count("G")
        c = chunk.count("C")
        denom = g + c
        skew = (g - c) / denom if denom else 0.0
        window_skews.append(skew)

        cumulative += (g - c)
        if cumulative < cum_min:
            cum_min, cum_min_pos = cumulative, end
        if cumulative > cum_max:
            cum_max, cum_max_pos = cumulative, end

    sign_changes = _count_sign_changes(window_skews, flat_eps)
    amplitude = (cum_max - cum_min) / n

    return GcSkew(
        sign_changes=sign_changes,
        amplitude=amplitude,
        min_frac=cum_min_pos / n,
        max_frac=cum_max_pos / n,
        gc_content=gc_content,
    )


def _count_sign_changes(skews: list[float], flat_eps: float) -> int:
    """Count transitions between positive and negative runs.

    Windows within ``flat_eps`` of zero are neutral: they neither start a run
    nor break one, so a short near-zero stretch inside a monotonic arm does
    not register as a reversal.
    """
    changes = 0
    last_sign = 0  # -1, 0, +1
    for s in skews:
        if s > flat_eps:
            sign = 1
        elif s < -flat_eps:
            sign = -1
        else:
            continue  # neutral window: carry the previous sign
        if last_sign != 0 and sign != last_sign:
            changes += 1
        last_sign = sign
    return changes
