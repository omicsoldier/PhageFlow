"""Module 13 — inter-candidate comparative genomics.

PhageFlow's distinguishing use-case is recovering **several phage genomes from a
single sample**. Once characterised, the practical question for phage therapy is
no longer "what is each genome" but "**how do they relate to each other**" — are
two candidates near-identical (redundant in a cocktail) or genuinely distinct
(complementary)? This module answers that by computing a VIRIDIC-style
intergenomic-similarity matrix *between the sample's own candidates* and
clustering them at the ICTV species (95%) and genus (70%) demarcation thresholds
(Moraru et al. 2020, *Viruses* 12:1268).

It is a **run-level, cross-candidate** step (one call per sample over all
candidates), unlike the per-candidate characterisation modules. It reuses the
`blastn` already required by the quality module, so it needs **no new
dependency**, and is auto-skipped when fewer than two candidates are present or
BLAST+ is unavailable. It never fails the pipeline.

Scope note: this compares candidates *to one another* for redundancy/cocktail
reasoning. For publication-grade ICTV placement against reference phages, use the
taxonomy module (09, taxmyPHAGE). The similarity here is an aligned-identity
intergenomic metric (alignment fraction × ANI over aligned regions), a faithful
reimplementation of the VIRIDIC concept for within-sample clustering rather than
a call to VIRIDIC itself.
"""
from __future__ import annotations

import csv
import shutil
import subprocess
import tempfile
from pathlib import Path

from rich.panel import Panel

from phageflow.utils.config import Config
from phageflow.utils.logger import console, log_info, log_ok, log_step, log_warn
from phageflow.utils.tools import mkdirs

STEP = "13_compare"


# ── Public entry point ────────────────────────────────────────────────────────

def run(
    cfg:       Config,
    sample_id: str,
    genomes:   list[Path],
    force:     bool = False,
) -> Path:
    """Compare all candidate genomes of *sample_id* to each other.

    Parameters
    ----------
    genomes : the sample's annotation-ready candidate FASTAs.

    Returns
    -------
    Path to ``compare_clusters.tsv`` (per-candidate cluster assignment).
    """
    genomes = [Path(g) for g in genomes]

    rpt_dir = cfg.reports(STEP) / sample_id
    mkdirs(rpt_dir)
    clusters_tsv = rpt_dir / "compare_clusters.tsv"
    matrix_tsv   = rpt_dir / "compare_similarity_matrix.tsv"

    log_step(f"Module 13 — comparative genomics  [{sample_id}]")

    cc = getattr(cfg, "compare", None)
    if cc is not None and not getattr(cc, "enabled", True):
        log_info("  comparative genomics disabled in config — skipping")
        return clusters_tsv

    if clusters_tsv.exists() and not force:
        log_info("  Already compared — skipping  (--force to re-run)")
        return clusters_tsv

    min_cand = int(getattr(cc, "min_candidates", 2)) if cc is not None else 2
    if len(genomes) < min_cand:
        log_info(f"  Only {len(genomes)} candidate(s) — nothing to compare")
        _write_clusters(clusters_tsv, [
            {"sample_id": sample_id, "candidate_id": g.stem,
             "species_cluster": "1", "genus_cluster": "1",
             "representative": "YES", "n_redundant_with": "0"}
            for g in genomes
        ])
        _update_summary(cfg.reports(STEP) / "compare_summary.tsv",
                        sample_id, len(genomes), len(genomes), 0)
        return clusters_tsv

    if not (shutil.which("blastn") and shutil.which("makeblastdb")):
        log_warn("  blastn / makeblastdb not found — comparative genomics skipped "
                 "(conda install -c bioconda blast)")
        return clusters_tsv

    species_t = float(getattr(cc, "species_threshold", 95.0)) if cc is not None else 95.0
    genus_t   = float(getattr(cc, "genus_threshold", 70.0)) if cc is not None else 70.0

    # ── Build combined FASTA + length / metadata maps ────────────────────────
    seqid2cand, cand_len, cand_meta, combined = _collect(genomes)
    if not combined:
        log_warn("  No sequence content in candidates — skipping")
        return clusters_tsv

    sim = _all_vs_all_similarity(combined, seqid2cand, cand_len,
                                 threads=cfg.threads)
    if sim is None:
        log_warn("  BLAST step failed — comparative genomics skipped")
        return clusters_tsv

    cand_ids = sorted(cand_len)
    _write_matrix(matrix_tsv, cand_ids, sim)

    sp_clusters = _single_linkage(cand_ids, sim, species_t)
    gn_clusters = _single_linkage(cand_ids, sim, genus_t)
    rows = _cluster_rows(sample_id, cand_ids, sp_clusters, gn_clusters, cand_meta)
    _write_clusters(clusters_tsv, rows)

    n_species = len(set(sp_clusters.values()))
    n_redundant = len(cand_ids) - n_species
    _update_summary(cfg.reports(STEP) / "compare_summary.tsv",
                    sample_id, len(cand_ids), n_species, n_redundant)

    log_ok(f"  {len(cand_ids)} candidates → {n_species} distinct (species-level) "
           f"group(s); {n_redundant} redundant")
    _print_panel(sample_id, rpt_dir, cand_ids, n_species, n_redundant,
                 sp_clusters, species_t)
    return clusters_tsv


# ── Sequence collection ─────────────────────────────────────────────────────────

def _collect(genomes: list[Path]):
    """Read all candidates into one combined FASTA (unique seq ids per contig).

    Returns (seqid→candidate, candidate→length, candidate→meta, combined_fasta_text).
    """
    seqid2cand: dict[str, str] = {}
    cand_len:   dict[str, int] = {}
    cand_meta:  dict[str, dict] = {}
    out_lines: list[str] = []

    for i, g in enumerate(genomes):
        cand = g.stem
        cand_len.setdefault(cand, 0)
        cand_meta[cand] = _parse_header_meta(g)
        k = 0
        header_seen = False
        try:
            with open(g) as f:
                for line in f:
                    if line.startswith(">"):
                        header_seen = True
                        sid = f"c{i}__{k}"
                        k += 1
                        seqid2cand[sid] = cand
                        out_lines.append(f">{sid}\n")
                    elif header_seen:
                        seq = line.strip()
                        cand_len[cand] += len(seq)
                        out_lines.append(seq + "\n")
        except Exception:
            continue

    return seqid2cand, cand_len, cand_meta, "".join(out_lines)


def _parse_header_meta(genome: Path) -> dict:
    """Completeness/length from the candidate FASTA header (for representative pick)."""
    meta = {"completeness": 0.0, "length": 0}
    try:
        with open(genome) as f:
            for line in f:
                if not line.startswith(">"):
                    continue
                for key in ("completeness", "length"):
                    tag = f"[{key}="
                    i = line.find(tag)
                    if i == -1:
                        continue
                    j = line.find("]", i)
                    if j != -1:
                        val = line[i + len(tag):j].strip().rstrip("%")
                        try:
                            meta[key] = float(val)
                        except ValueError:
                            pass
                break
    except Exception:
        pass
    return meta


# ── Similarity computation (blastn all-vs-all) ─────────────────────────────────

def _all_vs_all_similarity(combined_fasta: str, seqid2cand, cand_len, threads):
    """Return {frozenset({A,B}): similarity%} for all candidate pairs, or None."""
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        fasta = tmp / "candidates.fasta"
        fasta.write_text(combined_fasta)
        db = tmp / "db"
        try:
            subprocess.run(
                ["makeblastdb", "-in", str(fasta), "-dbtype", "nucl", "-out", str(db)],
                capture_output=True, check=True, timeout=120,
            )
        except Exception:
            return None
        out = tmp / "blast.tsv"
        try:
            subprocess.run(
                ["blastn", "-query", str(fasta), "-db", str(db),
                 "-outfmt", "6 qseqid sseqid pident length qstart qend",
                 "-evalue", "1e-10", "-num_threads", str(min(threads, 8)),
                 "-out", str(out)],
                capture_output=True, check=True, timeout=1200,
            )
        except Exception:
            return None

        rows: list[tuple] = []
        if out.exists():
            with open(out) as f:
                for line in f:
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) >= 6:
                        rows.append(tuple(cols[:6]))
        return _similarity_from_hsps(rows, seqid2cand, cand_len)


def _similarity_from_hsps(rows, seqid2cand, cand_len) -> dict:
    """Compute per-pair intergenomic similarity from blastn HSP rows.

    Each row is (qseqid, sseqid, pident, length, qstart, qend). Similarity is
    ``alignment_fraction × ANI`` (0–100): the de-overlapped query coverage of
    both genomes over their summed length, times the length-weighted mean
    percent identity over aligned regions — a faithful reimplementation of the
    VIRIDIC intergenomic-similarity concept (Moraru et al. 2020).
    """
    q_intervals: dict[tuple, dict[str, list]] = {}
    pid_num: dict[frozenset, float] = {}
    pid_den: dict[frozenset, float] = {}

    for qs, ss, pid, length, qstart, qend in rows:
        qc = seqid2cand.get(qs)
        sc = seqid2cand.get(ss)
        if qc is None or sc is None or qc == sc:
            continue
        try:
            pidf = float(pid)
            ln   = int(length)
            a, b = int(qstart), int(qend)
        except (TypeError, ValueError):
            continue
        lo, hi = (a, b) if a <= b else (b, a)
        q_intervals.setdefault((qc, sc), {}).setdefault(qs, []).append((lo, hi))
        key = frozenset({qc, sc})
        pid_num[key] = pid_num.get(key, 0.0) + pidf * ln
        pid_den[key] = pid_den.get(key, 0.0) + ln

    # Covered query bases per ordered pair (merge overlaps per contig).
    covered: dict[tuple, int] = {}
    for (qc, sc), by_contig in q_intervals.items():
        covered[(qc, sc)] = sum(_merged_len(ivs) for ivs in by_contig.values())

    sim: dict[frozenset, float] = {}
    cands = list(cand_len)
    for i in range(len(cands)):
        for j in range(i + 1, len(cands)):
            A, B = cands[i], cands[j]
            key = frozenset({A, B})
            lenA, lenB = cand_len.get(A, 0), cand_len.get(B, 0)
            if lenA == 0 or lenB == 0:
                sim[key] = 0.0
                continue
            aln_frac = (covered.get((A, B), 0) + covered.get((B, A), 0)) / (lenA + lenB)
            ani = (pid_num.get(key, 0.0) / pid_den[key]) if pid_den.get(key) else 0.0
            sim[key] = round(min(aln_frac * ani, 100.0), 2)
    return sim


def _merged_len(intervals: list[tuple]) -> int:
    """Total length covered by a set of [lo, hi] intervals after merging overlaps."""
    if not intervals:
        return 0
    ivs = sorted(intervals)
    total = 0
    cur_lo, cur_hi = ivs[0]
    for lo, hi in ivs[1:]:
        if lo <= cur_hi + 1:
            cur_hi = max(cur_hi, hi)
        else:
            total += cur_hi - cur_lo + 1
            cur_lo, cur_hi = lo, hi
    total += cur_hi - cur_lo + 1
    return total


# ── Clustering ─────────────────────────────────────────────────────────────────

def _single_linkage(cands: list[str], sim: dict, threshold: float) -> dict[str, int]:
    """Single-linkage clustering: candidates with similarity ≥ threshold join."""
    parent = {c: c for c in cands}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for i in range(len(cands)):
        for j in range(i + 1, len(cands)):
            if sim.get(frozenset({cands[i], cands[j]}), 0.0) >= threshold:
                union(cands[i], cands[j])

    # Deterministic cluster ids: ordered by first member.
    roots: dict[str, int] = {}
    out: dict[str, int] = {}
    for c in cands:
        r = find(c)
        if r not in roots:
            roots[r] = len(roots) + 1
        out[c] = roots[r]
    return out


def _cluster_rows(sample_id, cands, sp_clusters, gn_clusters, cand_meta) -> list[dict]:
    members: dict[int, list[str]] = {}
    for c in cands:
        members.setdefault(sp_clusters[c], []).append(c)

    # Representative per species cluster: highest completeness, then longest.
    rep: dict[int, str] = {}
    for cl, mem in members.items():
        rep[cl] = max(mem, key=lambda c: (cand_meta.get(c, {}).get("completeness", 0.0),
                                          cand_meta.get(c, {}).get("length", 0)))

    rows = []
    for c in cands:
        cl = sp_clusters[c]
        rows.append({
            "sample_id":        sample_id,
            "candidate_id":     c,
            "species_cluster":  str(cl),
            "genus_cluster":    str(gn_clusters[c]),
            "representative":   "YES" if rep[cl] == c else "NO",
            "n_redundant_with": str(len(members[cl]) - 1),
        })
    return rows


# ── Output ─────────────────────────────────────────────────────────────────────

_CLUSTER_HEADERS = ["sample_id", "candidate_id", "species_cluster",
                    "genus_cluster", "representative", "n_redundant_with"]


def _write_matrix(path: Path, cands: list[str], sim: dict) -> None:
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["candidate_id"] + cands)
        for a in cands:
            row = [a]
            for b in cands:
                row.append("100.00" if a == b
                           else f"{sim.get(frozenset({a, b}), 0.0):.2f}")
            w.writerow(row)


def _write_clusters(path: Path, rows: list[dict]) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=_CLUSTER_HEADERS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def _update_summary(path: Path, sample_id, n_cand, n_species, n_redundant) -> None:
    headers = ["sample_id", "n_candidates", "n_species_clusters", "n_redundant"]
    path.parent.mkdir(parents=True, exist_ok=True)
    rows: dict = {}
    if path.exists():
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                rows[r.get("sample_id", "")] = r
    rows[sample_id] = {
        "sample_id": sample_id, "n_candidates": str(n_cand),
        "n_species_clusters": str(n_species), "n_redundant": str(n_redundant),
    }
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=headers, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows.values():
            w.writerow(r)


def _print_panel(sample_id, rpt_dir, cands, n_species, n_redundant,
                 sp_clusters, species_t) -> None:
    members: dict[int, list[str]] = {}
    for c in cands:
        members.setdefault(sp_clusters[c], []).append(c)
    color = "bold yellow" if n_redundant else "bold green"
    lines = [
        "[bold]Comparative genomics[/bold]",
        f"  [cyan]Candidates        :[/cyan] {len(cands)}",
        f"  [cyan]Distinct (species):[/cyan] [{color}]{n_species}[/{color}]"
        f"  (≥{species_t:.0f}% intergenomic = same group)",
        f"  [cyan]Redundant         :[/cyan] {n_redundant}",
        "",
        "[bold]Species-level groups[/bold] (cocktail should use one per group)",
    ]
    for cl in sorted(members):
        lines.append(f"  [cyan]group {cl}:[/cyan] {', '.join(sorted(members[cl]))}")
    lines += [
        "",
        "[dim]Intergenomic similarity (VIRIDIC-style, Moraru 2020) between this "
        "sample's candidates — for redundancy/cocktail design, not ICTV placement.[/dim]",
        "",
        "[bold]Output[/bold]",
        f"  Clusters : {rpt_dir / 'compare_clusters.tsv'}",
        f"  Matrix   : {rpt_dir / 'compare_similarity_matrix.tsv'}",
    ]
    console.print(Panel("\n".join(lines), border_style=color, expand=False))
