"""Publication figures for the rescue calibration benchmark.

Reads the TSVs :mod:`phageflow.bench.harness` writes (``benchmark_scores.tsv``
and ``benchmark_calibration_curve.tsv``) and renders paper-ready PNGs:

  - ``fig_reliability.png``        — reliability diagram, raw vs calibrated;
  - ``fig_roc.png``               — ROC curve with AUROC;
  - ``fig_confidence_by_class.png`` — score distribution split by truth;
  - ``fig_calibration_curve.png`` — the adopted raw→calibrated curve.

matplotlib (already a PhageFlow dependency) renders headless via the Agg
backend. The module reads only the benchmark TSVs, so figures can be
regenerated from a saved report without re-running the benchmark.
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional

_SCORES = "benchmark_scores.tsv"
_CURVE = "benchmark_calibration_curve.tsv"


# ── TSV loading (stdlib) ─────────────────────────────────────────────────────

def _read_tsv(path: Path) -> tuple[list[str], list[list[str]]]:
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    return header, rows


def _load_scores(path: Path) -> tuple[list[float], list[float], list[int]]:
    """Return (raw_confidence, calibrated_confidence, truth_complete)."""
    header, rows = _read_tsv(path)
    idx = {h: i for i, h in enumerate(header)}
    raw, cal, truth = [], [], []
    for r in rows:
        try:
            raw.append(float(r[idx["confidence"]]))
            cal.append(float(r[idx["calibrated_confidence"]]))
            truth.append(int(r[idx["truth_complete"]]))
        except (KeyError, ValueError, IndexError):
            continue
    return raw, cal, truth


# ── Metrics computed locally (keep figures self-contained) ───────────────────

def _reliability(preds: list[float], truth: list[int], n_bins: int = 10):
    """(mean_pred, frac_pos, weight) per occupied equal-width bin."""
    bins: list[tuple[float, float, int]] = []
    for b in range(n_bins):
        lo, hi = b / n_bins, (b + 1) / n_bins
        sel = [(p, t) for p, t in zip(preds, truth)
               if (p >= lo and (p < hi or (b == n_bins - 1 and p <= hi)))]
        if not sel:
            continue
        mp = sum(p for p, _ in sel) / len(sel)
        fp = sum(t for _, t in sel) / len(sel)
        bins.append((mp, fp, len(sel)))
    return bins


def _roc(scores: list[float], truth: list[int]) -> tuple[list[float], list[float], float]:
    """ROC (fpr, tpr) sweep + AUROC (trapezoid)."""
    order = sorted(range(len(scores)), key=lambda i: scores[i], reverse=True)
    P = sum(truth)
    N = len(truth) - P
    if P == 0 or N == 0:
        return [0.0, 1.0], [0.0, 1.0], float("nan")
    tp = fp = 0
    fpr, tpr = [0.0], [0.0]
    prev: Optional[float] = None
    for i in order:
        s = scores[i]
        if prev is not None and s != prev:
            fpr.append(fp / N)
            tpr.append(tp / P)
        if truth[i] == 1:
            tp += 1
        else:
            fp += 1
        prev = s
    fpr.append(fp / N)
    tpr.append(tp / P)
    auc = 0.0
    for k in range(1, len(fpr)):
        auc += (fpr[k] - fpr[k - 1]) * (tpr[k] + tpr[k - 1]) / 2
    return fpr, tpr, auc


# ── Figure rendering ─────────────────────────────────────────────────────────

def render_figures(report_dir: Path | str,
                   out_dir: Optional[Path | str] = None) -> list[Path]:
    """Render the benchmark figures from a report directory; return the paths."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    report_dir = Path(report_dir)
    out_dir = Path(out_dir) if out_dir else report_dir / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)

    scores_path = report_dir / _SCORES
    if not scores_path.exists():
        raise FileNotFoundError(f"{scores_path} not found — run `phageflow bench` first")
    raw, cal, truth = _load_scores(scores_path)
    written: list[Path] = []

    _C_RAW, _C_CAL = "#4C72B0", "#C44E52"

    # 1. Reliability diagram — raw vs calibrated.
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot([0, 1], [0, 1], ls="--", lw=1, color="0.6", label="perfect")
    for preds, color, lab in ((raw, _C_RAW, "raw confidence"),
                              (cal, _C_CAL, "calibrated")):
        pts = _reliability(preds, truth)
        if pts:
            xs = [p[0] for p in pts]
            ys = [p[1] for p in pts]
            sizes = [20 + 3 * p[2] ** 0.5 * 10 for p in pts]
            ax.plot(xs, ys, "-o", color=color, label=lab, markersize=4)
            ax.scatter(xs, ys, s=sizes, color=color, alpha=0.25)
    ax.set_xlabel("predicted probability")
    ax.set_ylabel("observed fraction complete")
    ax.set_title("Reliability: raw vs calibrated")
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
    ax.legend(loc="upper left", frameon=False)
    written.append(_save(fig, out_dir / "fig_reliability.png", plt))

    # 2. ROC curve.
    fpr, tpr, auc = _roc(raw, truth)
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot([0, 1], [0, 1], ls="--", lw=1, color="0.6")
    ax.plot(fpr, tpr, "-", color=_C_RAW, lw=2, label=f"AUROC = {auc:.3f}")
    ax.set_xlabel("false positive rate")
    ax.set_ylabel("true positive rate")
    ax.set_title("Completeness ranking (ROC)")
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
    ax.legend(loc="lower right", frameon=False)
    written.append(_save(fig, out_dir / "fig_roc.png", plt))

    # 3. Score distribution by truth class (raw + calibrated).
    import random
    rng = random.Random(0)
    fig, ax = plt.subplots(figsize=(6, 4.5))
    groups = [
        ("incomplete\n(raw)", [p for p, t in zip(raw, truth) if t == 0], _C_RAW),
        ("complete\n(raw)", [p for p, t in zip(raw, truth) if t == 1], _C_RAW),
        ("incomplete\n(calibrated)", [p for p, t in zip(cal, truth) if t == 0], _C_CAL),
        ("complete\n(calibrated)", [p for p, t in zip(cal, truth) if t == 1], _C_CAL),
    ]
    for x0, (lab, vals, color) in enumerate(groups):
        xs = [x0 + (rng.random() - 0.5) * 0.3 for _ in vals]
        ax.scatter(xs, vals, s=10, color=color, alpha=0.35, edgecolors="none")
        if vals:
            med = sorted(vals)[len(vals) // 2]
            ax.plot([x0 - 0.25, x0 + 0.25], [med, med], color="0.2", lw=2)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups], fontsize=8)
    ax.set_ylabel("confidence")
    ax.set_title("Confidence by true completeness")
    ax.set_ylim(-0.02, 1.02)
    written.append(_save(fig, out_dir / "fig_confidence_by_class.png", plt))

    # 4. Adopted calibration curve (if present).
    curve_path = report_dir / _CURVE
    if curve_path.exists():
        header, rows = _read_tsv(curve_path)
        ci = {h: i for i, h in enumerate(header)}
        xs, ys, ns = [], [], []
        for r in rows:
            try:
                xs.append(float(r[ci["raw_confidence"]]))
                ys.append(float(r[ci["calibrated"]]))
                ns.append(int(r[ci["n"]]))
            except (KeyError, ValueError, IndexError):
                continue
        if xs:
            fig, ax = plt.subplots(figsize=(5, 5))
            ax.plot([0, 1], [0, 1], ls="--", lw=1, color="0.6", label="identity")
            ax.plot(xs, ys, "-", color=_C_CAL, lw=2, zorder=2)
            ax.scatter(xs, ys, s=[20 + n for n in ns], color=_C_CAL,
                       alpha=0.5, zorder=3, label="calibration anchors")
            ax.set_xlabel("raw confidence")
            ax.set_ylabel("calibrated probability")
            ax.set_title("Adopted isotonic calibration")
            ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
            ax.legend(loc="upper left", frameon=False)
            written.append(_save(fig, out_dir / "fig_calibration_curve.png", plt))

    return written


def _save(fig, path: Path, plt) -> Path:
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
