"""Module 13 — inter-candidate comparative genomics.

PhageFlow's distinguishing use-case is recovering **several phage genomes from a
single sample**. Once characterised, the practical question is no longer "what
is each genome" but "**how do they relate to each other**" — are two candidates
near-identical (redundant, likely the same genome recovered twice or as
fragments) or genuinely distinct? This module answers that by computing a
VIRIDIC-style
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
taxonomy module (10, taxmyPHAGE). The similarity here is an aligned-identity
intergenomic metric (alignment fraction × ANI over aligned regions), a faithful
reimplementation of the VIRIDIC concept for within-sample clustering rather than
a call to VIRIDIC itself.

Fragment reconciliation: short reads cannot assemble across repeats longer than
the insert size, so a single genome can shatter into several non-overlapping
contigs that each become a distinct "candidate". This module cross-references
CheckV's per-contig closest-reference length (``aai_expected_length``) with read
depth to group mutually-dissimilar candidates that map to one reference at a
compatible coverage — reporting them as ONE fragmented genome (with combined
completeness) rather than N phages, and flagging that long-read/hybrid
sequencing is needed to close it (Nayfach et al. 2021, *Nat Biotechnol* 39:578;
Elek et al. 2023, *Microb Genom* 9:001065; Adler et al. 2022, *Environ
Microbiol* 24:2136). It is advisory, reuses existing CheckV output (no new
dependency), and never fails the pipeline.
"""
from __future__ import annotations

import csv
import shutil
import subprocess
import tempfile
from pathlib import Path

from rich.panel import Panel

from phageflow.modules.ani import compute_ani, pyskani_available, write_ani_matrix
from phageflow.utils.config import Config
from phageflow.utils.logger import console, log_info, log_ok, log_step, log_warn
from phageflow.utils.tools import fasta_header_tags, mkdirs
from phageflow.utils.tsv import upsert_aggregate

STEP = "13_compare"

# ── Fragment-reconciliation defaults (overridable via cfg.compare.*) ────────────
# Non-overlapping candidates that CheckV maps to a reference of the same length,
# at a compatible read depth, are very likely co-linear fragments of ONE genome
# that short reads could not assemble across repeats — not distinct phages.
_FRAG_LEN_TOL      = 0.15   # CheckV expected genome lengths within ±15% → same genome
_FRAG_COV_RATIO    = 4.0    # mean depths within ≤4× → same population (vs co-infection)
_FRAG_COMPLETE_MAX = 90.0   # only sub-complete candidates are treated as fragments

# A group of truly co-linear (non-overlapping) fragments sums to ≈100%
# completeness. CheckV's AAI completeness over-estimates, so we tolerate some
# excess; well beyond that the members over-cover the reference, i.e. they
# OVERLAP in genome space (redundant copies) or come from DISTINCT strains — not
# one fragmented genome. The optional ANI matrix then separates the two cases:
# near-identical members (ANI ≥ 95%) are redundant copies of one strain, lower
# ANI indicates a mix of sub-populations.
_FRAG_OVERCOMPLETE_TOL = 25.0   # combined completeness > 100 + tol (>125%) ⇒ over-complete
_ANI_SAME_STRAIN       = 95.0   # median member ANI ≥ 95% ⇒ same strain (ICTV species cutoff)

# Cap enumerated multi-candidate groups in the console panel; the rest are
# summarised as a count (the full assignment is always in compare_clusters.tsv).
_GROUP_LIST_CAP = 10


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

    # ── Optional orthogonal ANI matrix (skani via Pyskani) ───────────────────
    # Alignment-free ANI alongside the blastn VIRIDIC-style similarity; skipped
    # silently when the optional Pyskani binding is absent. Never fatal.
    ani = _write_ani_matrix(rpt_dir, genomes, cand_ids)

    sp_clusters = _single_linkage(cand_ids, sim, species_t)
    gn_clusters = _single_linkage(cand_ids, sim, genus_t)
    for c, n in cand_len.items():  # real sequence length beats a header tag
        if n:
            cand_meta.setdefault(c, {})["length"] = n
    rows = _cluster_rows(sample_id, cand_ids, sp_clusters, gn_clusters, cand_meta)
    _write_clusters(clusters_tsv, rows)

    # ── Fragment reconciliation (CheckV shared-reference + coverage) ──────────
    frag_tsv = rpt_dir / "compare_fragments.tsv"
    recs, frag_groups = _reconcile_fragments(cfg, sample_id, cand_ids, sim,
                                             species_t, genomes, ani=ani)
    if recs:
        _write_fragments(frag_tsv, sample_id, cand_ids, recs, frag_groups)
        if frag_groups:
            n_split = sum(len(g["members"]) for g in frag_groups)
            log_warn(f"  {n_split} candidate(s) reconcile into {len(frag_groups)} "
                     f"fragmented genome(s) — see compare_fragments.tsv")

    n_species = len(set(sp_clusters.values()))
    n_redundant = len(cand_ids) - n_species
    _update_summary(cfg.reports(STEP) / "compare_summary.tsv",
                    sample_id, len(cand_ids), n_species, n_redundant)

    log_ok(f"  {len(cand_ids)} candidates → {n_species} distinct (species-level) "
           f"group(s); {n_redundant} redundant")
    _print_panel(sample_id, rpt_dir, cand_ids, n_species, n_redundant,
                 sp_clusters, species_t, sim)
    if frag_groups:
        _print_fragments_panel(sample_id, frag_tsv, frag_groups)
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
    for key, val in fasta_header_tags(genome, ("completeness", "length")).items():
        try:
            meta[key] = float(val)
        except ValueError:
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


# ── Fragment reconciliation ────────────────────────────────────────────────────

def _num(v) -> float:
    """Parse a TSV cell to a positive float, else 0.0."""
    try:
        f = float(str(v).strip())
        return f if f > 0 else 0.0
    except (TypeError, ValueError):
        return 0.0


def _reconcile_fragments(cfg, sample_id, cand_ids, sim, species_t,
                         genomes=None, ani=None):
    """Identify candidates that are co-linear fragments of a single genome.

    Short reads cannot assemble across repeats longer than the insert size, so
    one phage genome can shatter into several non-overlapping contigs that each
    become a separate "candidate". CheckV reports, per contig, the length of its
    closest reference genome (``aai_expected_length``); candidates that (a) are
    mutually dissimilar (low intergenomic similarity → non-overlapping), (b) map
    to a reference of the same length, and (c) share a compatible read depth are
    very likely pieces of ONE genome rather than distinct phages. Reporting this
    prevents over-counting and flags that long-read sequencing is needed to close
    the genome (Nayfach et al. 2021, *Nat Biotechnol* 39:578; Elek et al. 2023,
    *Microb Genom* 9:001065; Adler et al. 2022, *Environ Microbiol* 24:2136).

    Returns ``(recs, groups)`` — per-candidate records and the multi-member
    fragment groups — or ``({}, [])`` when CheckV / rename_map data are absent.
    Never raises.
    """
    try:
        recs = _load_fragment_data(cfg, sample_id, set(cand_ids), genomes)
    except Exception:
        return {}, []
    if not recs:
        return {}, []

    cc = getattr(cfg, "compare", None)
    rel_tol   = float(getattr(cc, "frag_len_tol", _FRAG_LEN_TOL)) if cc else _FRAG_LEN_TOL
    cov_ratio = float(getattr(cc, "frag_cov_ratio", _FRAG_COV_RATIO)) if cc else _FRAG_COV_RATIO
    comp_max  = float(getattr(cc, "frag_complete_max", _FRAG_COMPLETE_MAX)) if cc else _FRAG_COMPLETE_MAX

    frags = {c: r for c, r in recs.items()
             if r["expected_len"] > 0 and r["completeness"] < comp_max}
    groups = _group_fragments(frags, sim or {}, species_t, rel_tol, cov_ratio)
    multi = [g for g in groups if len(g["members"]) >= 2]
    for g in multi:
        _classify_group(g, ani)
    return recs, multi


def _quality_sample_dir(genomes) -> Path | None:
    """The Module 06 ``results/06_quality/<sample>/`` directory, derived from a
    candidate FASTA path (``.../06_quality/<sample>/annotation_ready/phages/x.fasta``).

    `compare` is handed the annotation-ready candidates, which live *inside* the
    quality results tree, so this locates the sibling ``checkv/`` and
    ``rename_map`` reliably even when a user ``config.yaml`` redirects
    ``cfg.results``/``cfg.reports`` away from the actual run output.
    """
    for g in genomes or []:
        try:
            qdir = Path(g).resolve().parent  # phages/
            if qdir.name == "phages" and qdir.parent.name == "annotation_ready":
                return qdir.parent.parent     # .../06_quality/<sample>/
        except (OSError, IndexError):
            continue
    return None


def _first_existing(*paths: Path) -> Path | None:
    for p in paths:
        try:
            if p and p.exists():
                return p
        except OSError:
            continue
    return None


def _load_fragment_data(cfg, sample_id, cand_set, genomes=None) -> dict:
    """Join rename_map.tsv (06_quality reports) with CheckV completeness.tsv.

    Returns ``{candidate_id: {completeness, contig_length, depth, expected_len}}``
    for the compared candidates only. Missing files → ``{}``.
    """
    # Module 06 writes out_dir = cfg.results(STEP)/sample_id and
    # rpt_dir = cfg.reports(STEP)/sample_id. A user config.yaml can redirect
    # cfg.results/cfg.reports away from the run's actual output, so prefer the
    # directory derived from the candidate FASTAs themselves (they live inside
    # the quality results tree) and fall back to the cfg-based layout.
    qdir = _quality_sample_dir(genomes)
    rename_map = _first_existing(
        cfg.reports("06_quality") / sample_id / "rename_map.tsv",
        (qdir / "rename_map.tsv") if qdir else None,
    )
    checkv = _first_existing(
        (qdir / "checkv" / "completeness.tsv") if qdir else None,
        cfg.results("06_quality") / sample_id / "checkv" / "completeness.tsv",
    )
    if rename_map is None:
        return {}

    exp_len: dict[str, float] = {}
    if checkv is not None:
        with open(checkv) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                exp_len[(row.get("contig_id") or "").strip()] = \
                    _num(row.get("aai_expected_length"))

    recs: dict[str, dict] = {}
    with open(rename_map) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            cid = (row.get("candidate_id") or "").strip()
            if not cid or cid not in cand_set:
                continue
            seq   = (row.get("seq_name") or "").strip()
            comp  = _num(row.get("completeness"))
            clen  = int(_num(row.get("contig_length")))
            depth = _num(row.get("mean_depth"))
            elen  = exp_len.get(seq, 0.0)
            cur = recs.get(cid)
            if cur is None:
                recs[cid] = {"completeness": comp, "contig_length": clen,
                             "depth": depth, "expected_len": elen}
            else:  # multi-contig (bin-rescue) candidate: fold rows together
                cur["contig_length"] += clen
                cur["completeness"]   = max(cur["completeness"], comp)
                cur["expected_len"]   = cur["expected_len"] or elen
                cur["depth"]          = cur["depth"] or depth
    return recs


def _fragments_compatible(a: dict, b: dict, rel_tol: float, cov_ratio: float) -> bool:
    """True when two candidates could be fragments of the same genome."""
    la, lb = a["expected_len"], b["expected_len"]
    if la <= 0 or lb <= 0 or abs(la - lb) / max(la, lb) > rel_tol:
        return False
    da, db = a["depth"], b["depth"]
    if (da > 0) != (db > 0):
        return False                       # depth known for only one → cannot confirm
    if da > 0 and db > 0 and max(da, db) / min(da, db) > cov_ratio:
        return False                       # different coverage → different populations
    return True


def _group_fragments(frags: dict, sim: dict, species_t: float,
                     rel_tol: float, cov_ratio: float) -> list[dict]:
    """Single-linkage grouping of compatible, non-overlapping fragments."""
    ids = sorted(frags)
    parent = {c: c for c in ids}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            a, b = ids[i], ids[j]
            if (sim.get(frozenset({a, b}), 0.0) < species_t
                    and _fragments_compatible(frags[a], frags[b], rel_tol, cov_ratio)):
                union(a, b)

    roots: dict[str, list] = {}
    for c in ids:
        roots.setdefault(find(c), []).append(c)

    groups = []
    for members in roots.values():
        members.sort(key=lambda c: (-frags[c]["contig_length"], c))
        elens  = [frags[c]["expected_len"] for c in members if frags[c]["expected_len"] > 0]
        depths = [frags[c]["depth"] for c in members if frags[c]["depth"] > 0]
        groups.append({
            "members":               members,
            "expected_len":          sum(elens) / len(elens) if elens else 0.0,
            "combined_completeness": round(sum(frags[c]["completeness"] for c in members), 2),
            "combined_length":       sum(frags[c]["contig_length"] for c in members),
            "mean_depth":            sum(depths) / len(depths) if depths else 0.0,
        })
    groups.sort(key=lambda g: (-g["combined_completeness"], g["members"][0]))
    return groups


def _median_member_ani(members: list[str], ani: dict | None) -> float:
    """Median pairwise ANI (%) among group members, or 0.0 when unavailable.

    Only pairs skani actually reported a hit for are counted — unrelated members
    have no ANI entry, so a missing pair is skipped rather than scored 0.
    """
    if not ani:
        return 0.0
    vals = []
    for i in range(len(members)):
        for j in range(i + 1, len(members)):
            v = ani.get(frozenset({members[i], members[j]}))
            if v is not None:
                vals.append(float(v))
    if not vals:
        return 0.0
    vals.sort()
    n = len(vals)
    return vals[n // 2] if n % 2 else (vals[n // 2 - 1] + vals[n // 2]) / 2.0


def _classify_group(g: dict, ani: dict | None) -> None:
    """Annotate a fragment group with a redundancy factor and interpretation.

    A set of genuinely co-linear (non-overlapping) fragments of ONE genome sums
    to ≈100% CheckV completeness. A combined completeness well above that means
    the members over-cover the reference — they overlap in genome space. The
    redundancy factor (combined completeness / 100) estimates how many
    genome-equivalents the fragments represent; the optional ANI matrix then
    tells redundant copies of one strain (ANI ≥ 95%) from a mix of strains.

    Sets ``redundancy``, ``median_ani``, ``over_complete`` and
    ``interpretation`` on ``g`` in place.
    """
    comp = g["combined_completeness"]
    r = round(comp / 100.0, 2)
    median_ani = _median_member_ani(g["members"], ani)
    over = comp > 100.0 + _FRAG_OVERCOMPLETE_TOL

    g["redundancy"] = r
    g["median_ani"] = round(median_ani, 2)
    g["over_complete"] = over

    if not over:
        g["interpretation"] = "co-linear fragments of one genome (long reads would close it)"
    elif median_ani >= _ANI_SAME_STRAIN:
        g["interpretation"] = (
            f"overlapping near-identical fragments — redundant copies of one "
            f"genome (×{r:.1f}, ANI {median_ani:.0f}%)")
    elif median_ani > 0.0:
        g["interpretation"] = (
            f"mixed strains / sub-populations over one reference "
            f"(×{r:.1f}, ANI {median_ani:.0f}%) — not a single genome")
    else:
        g["interpretation"] = (
            f"over-complete (×{r:.1f}): overlapping fragments or mixed strains — "
            f"not a single genome; install Pyskani to distinguish")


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


def _write_ani_matrix(rpt_dir: Path, genomes: list[Path],
                      cand_ids: list[str]) -> dict | None:
    """Write the optional skani/Pyskani ANI matrix; never fatal.

    Skipped (with a one-line note) when Pyskani is not installed, so the blastn
    VIRIDIC-style matrix remains the pipeline's required similarity output.

    Returns the ``{frozenset({A, B}): ani%}`` dict (reused by fragment
    reconciliation to tell redundant copies from mixed strains), or ``None``
    when the ANI channel is unavailable.
    """
    if not pyskani_available():
        log_info("  ANI channel: Pyskani not installed (optional) — "
                 "pip install pyskani to add skani ANI alongside the blastn matrix")
        return None
    try:
        ani = compute_ani(genomes)
    except Exception as e:  # defensive: never break comparative genomics
        log_warn(f"  ANI channel (Pyskani) failed: {e} — using blastn matrix only")
        return None
    if not ani:
        return None
    out = write_ani_matrix(ani, cand_ids, rpt_dir / "compare_ani_matrix.tsv")
    log_ok(f"  ANI matrix (skani/Pyskani) → {out.name}")
    return ani


_FRAGMENT_HEADERS = [
    "sample_id", "candidate_id", "fragment_group", "expected_genome_len",
    "completeness", "contig_length", "mean_depth",
    "group_size", "group_combined_completeness",
    "group_redundancy", "group_median_ani", "group_interpretation",
]


def _write_fragments(path: Path, sample_id: str, cand_ids: list[str],
                     recs: dict, groups: list[dict]) -> None:
    """One row per compared candidate with its fragment-group assignment."""
    group_of: dict[str, tuple] = {}
    for gi, g in enumerate(groups, start=1):
        for m in g["members"]:
            group_of[m] = (f"G{gi}", g)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=_FRAGMENT_HEADERS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for c in cand_ids:
            r = recs.get(c, {})
            gid, g = group_of.get(c, ("singleton", None))
            w.writerow({
                "sample_id":            sample_id,
                "candidate_id":         c,
                "fragment_group":       gid,
                "expected_genome_len":  int(r.get("expected_len", 0)),
                "completeness":         f'{r.get("completeness", 0.0):.2f}',
                "contig_length":        int(r.get("contig_length", 0)),
                "mean_depth":           f'{r.get("depth", 0.0):.1f}',
                "group_size":           len(g["members"]) if g else 1,
                "group_combined_completeness":
                    f'{g["combined_completeness"]:.2f}' if g
                    else f'{r.get("completeness", 0.0):.2f}',
                "group_redundancy":     f'{g["redundancy"]:.2f}' if g else "1.00",
                "group_median_ani":     f'{g["median_ani"]:.2f}' if g else "",
                "group_interpretation": g["interpretation"] if g else "singleton",
            })


def _print_fragments_panel(sample_id: str, frag_tsv: Path, groups: list[dict]) -> None:
    lines = [
        "[bold]Fragment reconciliation[/bold]  "
        "[dim](CheckV shared-reference + coverage)[/dim]",
        f"  [cyan]Genomes split across candidates:[/cyan] {len(groups)}",
        "",
    ]
    for gi, g in enumerate(groups, start=1):
        kb      = g["expected_len"] / 1000.0
        depth   = g["mean_depth"]
        depth_s = f"~{depth:.0f}×" if depth > 0 else "coverage n/a"
        interp  = g.get("interpretation", "")
        colour  = "yellow" if g.get("over_complete") else "green"
        lines.append(
            f"  [bold]G{gi}[/bold]: {len(g['members'])} candidates over one "
            f"~{kb:.0f} kb reference → combined completeness "
            f"[bold]{g['combined_completeness']:.1f}%[/bold] · {depth_s}")
        lines.append(f"       [{colour}]→ {interp}[/{colour}]")
        lines.append(f"       {', '.join(g['members'])}")
    lines += [
        "",
        "[dim]Non-overlapping candidates mapping to one reference genome are "
        "likely a single genome broken at repeats that short reads cannot span. "
        "Long-read or hybrid sequencing is recommended to close it "
        "(Elek et al. 2023; Nayfach et al. 2021).[/dim]",
        "",
        f"  Report : {frag_tsv}",
    ]
    console.print(Panel("\n".join(lines), border_style="bold yellow", expand=False))


def _write_clusters(path: Path, rows: list[dict]) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=_CLUSTER_HEADERS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def _update_summary(path: Path, sample_id, n_cand, n_species, n_redundant) -> None:
    headers = ["sample_id", "n_candidates", "n_species_clusters", "n_redundant"]
    upsert_aggregate(path, headers, {
        "sample_id": sample_id, "n_candidates": str(n_cand),
        "n_species_clusters": str(n_species), "n_redundant": str(n_redundant),
    }, key_fields=("sample_id",))


def _pair_sim(sim: dict, a: str, b: str) -> float:
    return float(sim.get(frozenset({a, b}), 0.0))


def _print_panel(sample_id, rpt_dir, cands, n_species, n_redundant,
                 sp_clusters, species_t, sim) -> None:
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
    # Only multi-member groups are worth enumerating — they are the redundancy /
    # cocktail-relevant collapses. Singletons (one candidate = one species) are a
    # distinct phage each, so a virome of mostly-distinct candidates would print
    # one line per candidate; collapse them into a single count instead.
    multi = [cl for cl in sorted(members) if len(members[cl]) > 1]
    singletons = [cl for cl in sorted(members) if len(members[cl]) == 1]
    # Quantify "same vs different": annotate each multi-member group with the
    # intergenomic similarity among its members (the evidence that they are the
    # SAME genome), reading the values already computed into `sim`.
    for cl in multi[:_GROUP_LIST_CAP]:
        mem = sorted(members[cl])
        ps = [_pair_sim(sim, a, b)
              for i, a in enumerate(mem) for b in mem[i + 1:]]
        tag = ""
        if ps:
            lo, hi = min(ps), max(ps)
            rng = f"{lo:.1f}%" if (hi - lo) < 0.05 else f"{lo:.1f}–{hi:.1f}%"
            tag = f"  [green]≡ same genome ({rng} ≥{species_t:.0f}%)[/green]"
        lines.append(f"  [cyan]group {cl}:[/cyan] {', '.join(mem)}{tag}")
    if len(multi) > _GROUP_LIST_CAP:
        lines.append(f"  [dim]… +{len(multi) - _GROUP_LIST_CAP} more "
                     f"multi-candidate group(s) — see compare_clusters.tsv[/dim]")
    if singletons:
        lines.append(
            f"  [dim]{len(singletons)} singleton group(s) "
            f"(one distinct candidate each)[/dim]")
    # How distinct are the groups? One line with the strongest cross-group
    # similarity shows the separation is real (the "DIFFERENT phage" evidence).
    if n_species > 1:
        cross = [_pair_sim(sim, a, b)
                 for i, a in enumerate(cands) for b in cands[i + 1:]
                 if sp_clusters[a] != sp_clusters[b]]
        if cross:
            lines.append(
                f"  [dim]max similarity between distinct groups: "
                f"{max(cross):.1f}% (<{species_t:.0f}% → different phages)[/dim]")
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
