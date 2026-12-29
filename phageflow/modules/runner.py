"""PhageFlow master runner — executes all modules for a list of (r1, r2) pairs.

Called by ``phageflow run``. Receives pairs auto-discovered from a directory
(or supplied explicitly via --r1/--r2) — no samples.tsv required.

Pipeline order
--------------
  01  qc              : adapter trimming, quality filter, poly-X removal
  02  host-removal    : remove host reads (bwa-mem2 or Kraken2)
  03  assembly        : SPAdes + MEGAHIT + cd-hit-est NR
  04  coverage        : per-contig coverage profiling (CoverM)
  05  viral-id        : geNomad viral classification
  06  quality         : CheckV quality tiers + dereplication
  07  annotate        : Pharokka per candidate
  08  resistance      : AMR + virulence + ACR + defense screening
  09  lifestyle       : lytic vs temperate prediction per candidate
  10  taxonomy        : ICTV genus/species classification per candidate
  11  counterdefense  : anti-defense arsenal prediction (dbAPIS) per candidate
  12  rbp             : receptor-binding proteins + depolymerases per candidate
  13  compare         : inter-candidate comparative genomics (run-level)
  15  host-prediction : CRISPR spacer host prediction (SpacePHARER, run-level;
                        runs before 14 so synthesis can report the predicted host)
  14  therapeutic     : genome synthesis — recovery class + feature report

Resume support
--------------
  --from-module NAME : skip all modules before NAME.
  Intermediate outputs are inferred from standard paths.
  Example: resume from assembly after fixing host-removal parameters:
    phageflow run --from-module assembly --r1 ... --r2 ... -o ...

Error handling
--------------
  Per-sample errors are caught and logged without stopping other samples.
  Per-candidate errors (annotate, resistance) are caught individually.
  Final summary shows OK / FAILED status per sample.
"""

from __future__ import annotations
import time
import traceback
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator, Optional

from phageflow.utils import status as _status
from phageflow.utils.config import Config
from phageflow.utils.logger import (
    log_step, log_info, log_ok, log_warn, log_error,
    set_compact, is_compact, log_module_header,
    set_summary, is_summary,
)

# Above this many annotation-ready candidates (and without --full), collapse the
# per-candidate OK lines of modules 07–14 to hidden detail lines (summary mode):
# a virome yields dozens of candidates, so one OK line each is hundreds of lines.
# Small isolate runs stay below the threshold and keep the readable one-line-per-
# candidate output.
_SUMMARY_MIN_CANDIDATES = 12


def _fmt_dur(seconds: float) -> str:
    """Compact human duration: ``45s`` / ``12m`` / ``1h23m`` (for heartbeats)."""
    s = int(max(0, seconds))
    if s < 60:
        return f"{s}s"
    m, _ = divmod(s, 60)
    if m < 60:
        return f"{m}m"
    h, m = divmod(m, 60)
    return f"{h}h{m:02d}m"


def _resolve_annotate_jobs(cfg, n: int) -> tuple[int, int]:
    """Resolve (jobs, threads_per_job) for concurrent Module 07 annotation.

    Each Pharokka run reloads its databases, so the per-candidate cost is mostly
    fixed startup; running a few candidates at once overlaps that startup. Jobs
    are capped by the candidate count and the thread budget. ``annotate.jobs``:
    ``auto`` → one job per ~6 threads, capped at 3; an integer forces that many;
    1 keeps the serial path. Per-candidate output is identical either way."""
    raw = str(getattr(cfg.annotate, "jobs", "auto")).lower()
    total = max(1, int(getattr(cfg, "threads", 1)))
    if raw == "auto":
        jobs = min(3, max(1, total // 6))
    else:
        try:
            jobs = max(1, int(raw))
        except ValueError:
            jobs = 1
    jobs = max(1, min(jobs, n))
    per_job = max(1, total // jobs)
    return jobs, per_job

# Module order for --from-module resume
_MODULE_ORDER = [
    "qc",
    "host-removal",
    "assembly",
    "coverage",
    "rescue",
    "viral-id",
    "quality",
    "annotate",
    "resistance",
    "lifestyle",
    "taxonomy",
    "counterdefense",
    "rbp",
    "compare",
    "host-prediction",
    "therapeutic",
]


def _host_label(host_file: Optional[Path], accessions: Optional[list[str]]) -> str:
    """Short description of the host-removal mode for the per-sample summary."""
    if accessions:
        n = len(accessions)
        return f"bwa-mem2 ({n} accesión{'es' if n != 1 else ''})"
    if host_file:
        return "bwa-mem2 (host-FASTA)"
    return "Kraken2"


# Canonical Module 06 tier names and the aliases a user may pass to --tiers.
_TIER_CANON = ("complete", "high-quality", "medium-quality", "large-nd", "bin-rescue")
_TIER_ALIASES = {
    "complete": "complete",
    "hq": "high-quality", "high-quality": "high-quality", "high_quality": "high-quality",
    "mq": "medium-quality", "medium-quality": "medium-quality",
    "medium_quality": "medium-quality", "medium": "medium-quality",
    "large-nd": "large-nd", "large_nd": "large-nd", "largend": "large-nd",
    "large": "large-nd", "nd": "large-nd",
    "bin": "bin-rescue", "bin-rescue": "bin-rescue", "bin_rescue": "bin-rescue",
}


def parse_tiers(spec: Optional[str]) -> Optional[set[str]]:
    """Parse a --tiers spec ("complete,hq") into a set of canonical tier names.

    None / empty / "all" → None (no filter, keep every candidate). Unknown
    tokens raise ValueError naming the accepted values."""
    if not spec:
        return None
    tokens = [t.strip().lower() for t in spec.replace(";", ",").split(",") if t.strip()]
    if not tokens or "all" in tokens:
        return None
    out: set[str] = set()
    for t in tokens:
        if t not in _TIER_ALIASES:
            raise ValueError(
                f"unknown tier '{t}'. Accepted: {', '.join(_TIER_CANON)} "
                f"(aliases: hq, mq, large, bin) or 'all'.")
        out.add(_TIER_ALIASES[t])
    return out


def _candidate_tiers(cfg, sample_id: str) -> dict[str, str]:
    """candidate_id → tier, read from Module 06's rename_map.tsv (empty if absent)."""
    import csv
    path = cfg.reports("06_quality") / sample_id / "rename_map.tsv"
    out: dict[str, str] = {}
    if not Path(path).exists():
        return out
    try:
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cid = (r.get("candidate_id") or "").strip()
                if cid:
                    out[cid] = (r.get("tier") or "").strip().lower()
    except OSError:
        return {}
    return out


def run(
    cfg:         Config,
    pairs:       list[tuple[Path, Path]],
    force:       bool                = False,
    host_file:   Optional[Path]      = None,
    accessions:  Optional[list[str]] = None,
    from_module: Optional[str]       = None,
    sample_ids:  Optional[list[str]] = None,
    full:        bool                = False,
    rescue:      bool                = True,
    tiers:       Optional[set[str]]  = None,
    mode:        str                 = "auto",
) -> dict[str, str]:
    """Execute the full pipeline for every (r1, r2) pair.

    Parameters
    ----------
    cfg         : loaded Config object
    pairs       : list of (r1, r2) Path tuples; sample_id inferred from r1
    force       : pass --force to every module
    host_file   : passed to host-removal (local FASTA reference)
    accessions  : passed to host-removal (NCBI accessions to download)
    from_module : resume from this module, skipping earlier ones
    sample_ids  : explicit sample IDs (one per pair, same order), overriding
                  the filename-derived IDs; used by ``run --sample-id``

    Returns
    -------
    dict mapping sample_id → "ok" | "failed: <reason>"
    """
    from phageflow.cli import _infer_sample_id

    start_idx = 0
    if from_module:
        key = from_module.lower()
        if key in _MODULE_ORDER:
            start_idx = _MODULE_ORDER.index(key)
        else:
            log_warn(
                f"  Unknown --from-module '{from_module}'. "
                f"Valid options: {', '.join(_MODULE_ORDER)}"
            )

    mode = (mode or "auto").lower()
    if mode not in ("auto", "isolate", "metagenome"):
        raise ValueError(
            f"--mode must be auto, isolate or metagenome (got '{mode}')")

    log_step(f"PhageFlow run — {len(pairs)} sample(s)")
    if mode != "auto":
        log_info(f"  Sample mode    : {mode} (explicit)")
    # An explicit metagenome run uses geNomad's metagenome calibration (unless
    # the user pinned a composition in config). Isolate keeps 'auto'. This is a
    # run-level choice, applied once for all samples.
    if (mode == "metagenome"
            and (cfg.genomad.composition or "auto").lower() == "auto"):
        cfg.genomad.composition = "metagenome"
        log_info("  geNomad        : composition=metagenome (from --mode)")

    # Record software + database provenance up front (reproducibility).
    # Never let a provenance hiccup abort the run.
    try:
        from phageflow.utils import provenance as _prov
        prov_path = _prov.write(cfg, cfg.reports_dir)
        log_info(f"  Provenance     : {prov_path}")
    except Exception as exc:  # pragma: no cover - defensive
        log_warn(f"  Could not write provenance report: {exc}")

    if from_module and start_idx > 0:
        log_info(f"  Resuming from  : {from_module} (skipping {_MODULE_ORDER[:start_idx]})")
    if host_file:
        log_info(f"  Host reference : {host_file}")
    if accessions:
        log_info(f"  Accessions     : {', '.join(accessions)}")

    results: dict[str, str] = {}

    # Two R1 files that infer to the same sample ID would silently overwrite
    # each other's outputs — refuse to start instead.
    if sample_ids is not None:
        if len(sample_ids) != len(pairs):
            raise ValueError(
                f"sample_ids ({len(sample_ids)}) must match pairs ({len(pairs)})"
            )
        ids = list(sample_ids)
    else:
        ids = [_infer_sample_id(r1) for r1, _ in pairs]
    dupes = sorted(sid for sid, n in Counter(ids).items() if n > 1)
    if dupes:
        raise ValueError(
            "Several read pairs map to the same sample ID: "
            f"{', '.join(dupes)}. Rename the FASTQ files so each sample is unique."
        )

    for (r1, r2), sample_id in zip(pairs, ids):
        log_step(f"Sample : {sample_id}")
        log_info(f"  R1 : {r1}")
        log_info(f"  R2 : {r2}")

        try:
            _run_sample(
                cfg, sample_id, r1, r2,
                force, host_file, accessions, start_idx, full, rescue, tiers,
                mode,
            )
            results[sample_id] = "ok"
            log_ok(f"  Sample {sample_id} — pipeline complete")
        except KeyboardInterrupt:
            raise
        except (Exception, SystemExit) as exc:
            # SystemExit is raised by require_tools() / missing-DB checks; it
            # must not abort the remaining samples.
            reason = str(exc) or type(exc).__name__
            log_error(f"  Sample {sample_id} FAILED: {reason}")
            if not isinstance(exc, SystemExit):
                traceback.print_exc()
            results[sample_id] = f"failed: {reason}"

    # ── Final summary ─────────────────────────────────────────────────────────
    log_step("PhageFlow run — summary")
    n_ok   = sum(1 for v in results.values() if v == "ok")
    n_fail = len(results) - n_ok
    for sid, status in results.items():
        if status == "ok":
            log_ok(f"  {sid:40s} ✓ OK")
        else:
            log_warn(f"  {sid:40s} ✗ {status}")
    log_info(f"  {n_ok}/{len(results)} samples completed successfully")
    if n_fail:
        log_warn(f"  {n_fail} sample(s) failed — check logs above")

    return results


def _run_sample(
    cfg:         Config,
    sample_id:   str,
    r1:          Path,
    r2:          Path,
    force:       bool,
    host_file:   Optional[Path],
    accessions:  Optional[list[str]],
    start_idx:   int,
    full:        bool = False,
    rescue:      bool = True,
    tiers:       Optional[set[str]] = None,
    mode:        str = "auto",
) -> None:
    """Execute all pipeline modules for a single sample."""

    def _skip(module: str) -> bool:
        """Return True if this module should be skipped (resume mode)."""
        try:
            skip = _MODULE_ORDER.index(module) < start_idx
        except ValueError:
            return False
        if skip:
            log_info(f"  [skip] {module}")
        return skip

    @contextmanager
    def _track(module: str, fatal: bool = True) -> Iterator[None]:
        """Record running/completed/failed in reports/pipeline_status.tsv."""
        rpt = cfg.reports_dir
        _status.mark(rpt, sample_id, module, "running")
        try:
            yield
        except BaseException as exc:
            _status.mark(rpt, sample_id, module, "failed",
                         notes=(str(exc) or type(exc).__name__)[:200])
            if fatal or not isinstance(exc, Exception):
                raise
            log_warn(f"  [{module}] non-fatal error: {exc} — continuing")
        else:
            _status.mark(rpt, sample_id, module, "completed")

    def _require(path: Path, module: str) -> None:
        """When resuming, fail early with a clear message if an input is missing."""
        if not Path(path).exists():
            raise FileNotFoundError(
                f"Resume input for '{module}' not found: {path}. "
                "Run the earlier modules first or choose an earlier --from-module."
            )

    # ── 01 QC ─────────────────────────────────────────────────────────────────
    if not _skip("qc"):
        from phageflow.modules.qc import run as qc_run
        with _track("qc"):
            r1_qc, r2_qc = qc_run(
                cfg, sample_id=sample_id, r1=r1, r2=r2, force=force,
            )
    else:
        r1_qc = cfg.results("01_qc") / f"{sample_id}_R1.fastq.gz"
        r2_qc = cfg.results("01_qc") / f"{sample_id}_R2.fastq.gz"

    # ── 02 Host removal ───────────────────────────────────────────────────────
    if not _skip("host-removal"):
        from phageflow.modules.host_removal import run as hr_run
        _require(r1_qc, "host-removal")
        with _track("host-removal"):
            r1_hr, r2_hr, s1 = hr_run(
                cfg, sample_id=sample_id,
                r1=r1_qc, r2=r2_qc,
                force=force,
                host_file=host_file,
                accessions=accessions,
                sample_mode=mode,
            )
    else:
        r1_hr = cfg.results("02_host_removal") / f"{sample_id}_R1.fastq.gz"
        r2_hr = cfg.results("02_host_removal") / f"{sample_id}_R2.fastq.gz"
        s1    = cfg.results("02_host_removal") / f"{sample_id}_singletons.fastq.gz"

    # ── 03 Assembly ───────────────────────────────────────────────────────────
    if not _skip("assembly"):
        from phageflow.modules.assembly import run as asm_run
        _require(r1_hr, "assembly")
        with _track("assembly"):
            contigs = asm_run(
                cfg, sample_id=sample_id,
                r1=r1_hr, r2=r2_hr,
                s1=s1 if s1.exists() and s1.stat().st_size > 0 else None,
                force=force,
            )
    else:
        contigs = cfg.results("03_assembly") / f"{sample_id}_contigs.fasta"

    # ── 04 Coverage ─────────────────────────────────────────────────────────────
    if not _skip("coverage"):
        from phageflow.modules.coverage import run as cov_run
        with _track("coverage", fatal=False):
            cov_run(
                cfg, sample_id=sample_id,
                r1=r1_hr, r2=r2_hr,
                contigs=contigs,
                force=force,
            )

    # ── RS Genome-rescue signals ──────────────────────────────────────────────
    # Orthogonal completeness / packaging evidence (DTR·ITR termini, GC-skew,
    # assembly-graph circularity, coverage CV, packaging terminus, PE linkage),
    # combined via a calibrated noisy-OR and reconciled into fragment groups.
    # Non-fatal and self-skipping: when contigs or the SPAdes graph are absent
    # (e.g. --from-module beyond assembly) it degrades gracefully. Disable with
    # ``run --no-rescue``.
    if rescue and not _skip("rescue"):
        if Path(contigs).exists():
            from phageflow.modules.rescue_signals import run as rescue_run
            with _track("rescue", fatal=False):
                rescue_run(cfg, sample_id=sample_id, force=force)
        else:
            log_info(f"  [rescue] contigs absent for {sample_id} — skipping rescue signals")
            _status.mark(cfg.reports_dir, sample_id, "rescue", "skipped",
                         notes="contigs not found")

    # ── 04 Viral ID ───────────────────────────────────────────────────────────
    if not _skip("viral-id"):
        from phageflow.modules.viral_id import run as vid_run
        _require(contigs, "viral-id")
        with _track("viral-id"):
            virus_fna, _ = vid_run(
                cfg, sample_id=sample_id, contigs=contigs, force=force,
            )
    else:
        virus_fna = cfg.results("05_viral_id") / f"{sample_id}_virus.fna"

    # ── 05 Quality ────────────────────────────────────────────────────────────
    if not _skip("quality"):
        from phageflow.modules.quality import run as qual_run
        _require(virus_fna, "quality")
        with _track("quality"):
            ann_ready, _ = qual_run(
                cfg, sample_id=sample_id, virus_fna=virus_fna, force=force,
            )
    else:
        ann_ready = (
            cfg.results("06_quality") / sample_id / "annotation_ready" / "phages"
        )

    # Candidates for per-genome modules
    candidates = sorted(ann_ready.glob("*.fasta")) if ann_ready.exists() else []
    # Optional quality-tier filter (--tiers): annotate and run downstream only on
    # candidates of the chosen Module 06 tiers (e.g. complete, or complete+HQ).
    if tiers and candidates:
        tier_of = _candidate_tiers(cfg, sample_id)
        kept = [g for g in candidates if tier_of.get(g.stem, "") in tiers]
        n_drop = len(candidates) - len(kept)
        if n_drop:
            log_info(f"  [{sample_id}] tier filter ({', '.join(sorted(tiers))}): "
                     f"{len(kept)}/{len(candidates)} candidate(s) kept, "
                     f"{n_drop} skipped")
        candidates = kept
    if not candidates:
        log_warn(f"  [{sample_id}] No annotation_ready candidates — skipping per-candidate modules")
        for module in ("annotate", "resistance", "lifestyle", "taxonomy",
                       "counterdefense", "rbp", "compare", "host-prediction",
                       "therapeutic"):
            if not _skip(module):
                _status.mark(cfg.reports_dir, sample_id, module, "skipped",
                             notes="no annotation_ready candidates")
        return

    log_info(f"  [{sample_id}] {len(candidates)} candidate(s) → annotate → … → therapeutic")

    # Several candidates would otherwise print one full panel each, per module —
    # dozens of boxes. Switch modules 07–14 to one concise line per candidate
    # (a single header printed here per module), unless the user forced --full.
    n_cand = len(candidates)
    set_compact(n_cand > 1 and not full)
    set_summary(n_cand > _SUMMARY_MIN_CANDIDATES and not full)

    def _module_header(title: str) -> None:
        if is_compact():
            log_module_header(f"{title} ({n_cand} candidates)")

    def _heartbeat(title: str, genomes):
        """Yield candidates; in summary mode print ~12 coarse progress lines so a
        long per-candidate module (annotation) shows it is advancing — with
        elapsed time and a running ETA — without one line per candidate. A no-op
        outside summary mode."""
        if not is_summary():
            yield from genomes
            return
        total = len(genomes)
        step = max(1, total // 12)
        t0 = time.monotonic()
        for i, genome in enumerate(genomes, 1):
            yield genome
            if i == total or i % step == 0:
                elapsed = time.monotonic() - t0
                eta = (elapsed / i) * (total - i)
                tail = "" if i == total else f" · ~{_fmt_dur(eta)} left"
                log_info(f"  {title}: {i}/{total} ({i * 100 // total}%) · "
                         f"{_fmt_dur(elapsed)} elapsed{tail}")

    def _module_done(label: str) -> None:
        """One compact completion line per per-candidate module in summary mode,
        so modules 08–14 are not silent on a many-candidate sample (the detail
        is in the final summary table and the per-module TSVs). No-op otherwise —
        small runs already print one OK line per candidate."""
        if is_summary():
            log_ok(f"  [{label}] {n_cand} candidate(s) processed")

    # ── 06 Annotate (per candidate) ───────────────────────────────────────────
    if not _skip("annotate"):
        from phageflow.modules.annotate import run as ann_run
        _module_header("Module 07 — annotation")
        failed: list[str] = []
        jobs, per_job = _resolve_annotate_jobs(cfg, len(candidates))
        with _track("annotate"):
            if jobs <= 1:
                # Serial path (single candidate, or annotate.jobs=1): unchanged.
                for genome in _heartbeat("Module 07 — annotation", candidates):
                    try:
                        ann_run(cfg, sample_id=sample_id, genome=genome, force=force)
                    except Exception as e:
                        failed.append(genome.stem)
                        log_warn(f"  [annotate] {genome.stem}: {e} — continuing")
            else:
                # Concurrent path: each Pharokka reloads its DBs, so overlapping
                # a few candidates hides that fixed startup. Output per candidate
                # is identical — only the live progress widget is suppressed (one
                # rich Live slot) and completion lines arrive as each finishes.
                from concurrent.futures import ThreadPoolExecutor, as_completed
                log_info(f"  Annotating {len(candidates)} candidate(s) "
                         f"{jobs}-way parallel ({per_job} threads each)")
                total, t0, done = len(candidates), time.monotonic(), 0
                step = max(1, total // 12)
                with ThreadPoolExecutor(max_workers=jobs) as ex:
                    futs = {
                        ex.submit(ann_run, cfg, sample_id=sample_id, genome=g,
                                  force=force, threads=per_job,
                                  live_progress=False): g
                        for g in candidates
                    }
                    for fut in as_completed(futs):
                        g = futs[fut]
                        try:
                            fut.result()
                        except Exception as e:
                            failed.append(g.stem)
                            log_warn(f"  [annotate] {g.stem}: {e} — continuing")
                        done += 1
                        if is_summary() and (done == total or done % step == 0):
                            elapsed = time.monotonic() - t0
                            eta = (elapsed / done) * (total - done)
                            tail = "" if done == total else f" · ~{_fmt_dur(eta)} left"
                            log_info(f"  Module 07 — annotation: {done}/{total} "
                                     f"({done * 100 // total}%) · "
                                     f"{_fmt_dur(elapsed)} elapsed{tail}")
            if failed and len(failed) == len(candidates):
                raise RuntimeError(f"annotation failed for all {len(failed)} candidate(s)")
        if failed:
            _status.mark(cfg.reports_dir, sample_id, "annotate", "completed",
                         notes=f"failed: {', '.join(failed)}")

    # ── 07 Resistance (per candidate) ─────────────────────────────────────────
    if not _skip("resistance"):
        from phageflow.modules.resistance import run as res_run
        _module_header("Module 08 — resistance screening")
        with _track("resistance", fatal=False):
            for genome in candidates:
                try:
                    res_run(
                        cfg, sample_id=sample_id,
                        candidate_id=genome.stem,
                        force=force,
                    )
                except Exception as e:
                    log_warn(f"  [resistance] {genome.stem}: {e} — continuing")
        _module_done("resistance")

    # ── 08 Lifestyle (per candidate) ──────────────────────────────────────────
    if not _skip("lifestyle"):
        from phageflow.modules.lifestyle import run as life_run
        _module_header("Module 09 — lifestyle prediction")
        with _track("lifestyle", fatal=False):
            for genome in candidates:
                try:
                    life_run(cfg, sample_id=sample_id, genome=genome, force=force)
                except Exception as e:
                    log_warn(f"  [lifestyle] {genome.stem}: {e} — continuing")
        _module_done("lifestyle")

    # ── 09 Taxonomy (per candidate) ───────────────────────────────────────────
    if not _skip("taxonomy"):
        from phageflow.modules.taxonomy import run as tax_run
        _module_header("Module 10 — taxonomy")
        with _track("taxonomy", fatal=False):
            for genome in candidates:
                try:
                    tax_run(cfg, sample_id=sample_id, genome=genome, force=force)
                except Exception as e:
                    log_warn(f"  [taxonomy] {genome.stem}: {e} — continuing")
        _module_done("taxonomy")

    # ── 10 Counter-defense arsenal (per candidate) ─────────────────────────────
    if not _skip("counterdefense"):
        from phageflow.modules.counterdefense import run as cdef_run
        _module_header("Module 11 — counter-defense arsenal")
        with _track("counterdefense", fatal=False):
            for genome in candidates:
                try:
                    cdef_run(cfg, sample_id=sample_id, genome=genome, force=force)
                except Exception as e:
                    log_warn(f"  [counterdefense] {genome.stem}: {e} — continuing")
        _module_done("counterdefense")

    # ── 11 RBP + depolymerase detection (per candidate) ────────────────────────
    if not _skip("rbp"):
        from phageflow.modules.rbp import run as rbp_run
        _module_header("Module 12 — RBP + depolymerase")
        with _track("rbp", fatal=False):
            for genome in candidates:
                try:
                    rbp_run(cfg, sample_id=sample_id, genome=genome, force=force)
                except Exception as e:
                    log_warn(f"  [rbp] {genome.stem}: {e} — continuing")
        _module_done("rbp")

    # ── 13 Comparative genomics (run-level: all candidates at once) ────────────
    if not _skip("compare"):
        from phageflow.modules.compare import run as cmp_run
        with _track("compare", fatal=False):
            try:
                cmp_run(cfg, sample_id=sample_id, genomes=candidates, force=force)
            except Exception as e:
                log_warn(f"  [compare] {sample_id}: {e} — continuing")

    # ── 15 Host prediction (run-level: all candidates at once) ─────────────────
    # CRISPR spacer matching (SpacePHARER). Self-skips when the tool or the
    # spacer DB is absent, so it never breaks a run; feeds Module 14.
    if not _skip("host-prediction"):
        from phageflow.modules.host_prediction import run as hostpred_run
        with _track("host-prediction", fatal=False):
            try:
                hostpred_run(cfg, sample_id=sample_id, genomes=candidates, force=force)
            except Exception as e:
                log_warn(f"  [host-prediction] {sample_id}: {e} — continuing")

    # ── 14 Genome synthesis (per candidate; recovery class + feature report) ──
    if not _skip("therapeutic"):
        from phageflow.modules.therapeutic import (
            print_batch_summary as ther_summary, run as ther_run,
        )
        _module_header("Module 14 — genome synthesis")
        with _track("therapeutic", fatal=False):
            for genome in candidates:
                try:
                    ther_run(cfg, sample_id=sample_id, genome=genome, force=force)
                except Exception as e:
                    log_warn(f"  [therapeutic] {genome.stem}: {e} — continuing")
        # In summary mode the per-candidate lines are suppressed; print one
        # aggregated class/lifestyle/feature breakdown instead of a bare count.
        if is_summary():
            ther_summary(cfg, sample_id)
        else:
            _module_done("therapeutic")

    # ── Run-level candidates manifest (read-only synthesis; never fatal) ───────
    try:
        from phageflow.modules.manifest import build as build_manifest
        build_manifest(cfg, sample_id=sample_id, candidates=candidates)
    except Exception as e:
        log_warn(f"  [manifest] {sample_id}: {e} — continuing")

    # ── Final per-candidate output bundle (read-only; never fatal) ─────────────
    try:
        from phageflow.modules.bundle import run as build_bundle
        build_bundle(cfg, sample_id=sample_id, candidates=candidates, force=force)
    except Exception as e:
        log_warn(f"  [bundle] {sample_id}: {e} — continuing")

    # ── Per-sample mini-summary (read-only; never fatal) ───────────────────────
    try:
        from phageflow.modules.sample_summary import summarize
        summarize(cfg, sample_id, candidates,
                  host_label=_host_label(host_file, accessions))
    except Exception as e:
        log_warn(f"  [summary] {sample_id}: {e} — continuing")

    # Leave global console state as we found it, so the run-level summary and any
    # following sample are not affected by this sample's compact/summary setting.
    set_compact(False)
    set_summary(False)
