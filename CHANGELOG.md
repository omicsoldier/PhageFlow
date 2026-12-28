# Changelog

All notable changes to PhageFlow are documented here.
This project adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Removed (dead code)
- **Config options no module ever read** are gone from the dataclasses and the
  bundled config: `assembly.iterative_refinement` (its comment pointed at an
  `assembly-refine` command that does not exist), `checkv.min_gene_density`, and
  the whole `envs:` block / `EnvConfig` (the conda environment name — modules
  call tools on `PATH`). A user config that still carries these keys keeps
  loading; they are ignored (regression test added).
- **`logger.panel_width()`** — a wrapper returning `console.width` that nothing
  but its own test called.

### Fixed
- **File descriptors leaked on the error path** in four places: `stdout=open(...)`
  passed straight into `subprocess.run` (mash dist, minimap2 PAF in Module 06) and
  files opened inside list comprehensions (host-reference list, accessions file in
  Module 02). All now use `with` blocks, so a failing subprocess cannot leak the
  handle.
- **CI smoke-checked only 13 of 25 CLI commands.** The hard-coded list in
  `tests.yml` had gone stale, leaving every module added since (`bench`, `bundle`,
  `compare`, `counterdefense`, `doctor`, `lifestyle`, `manifest`, `provenance`,
  `rbp`, `rescue-signals`, `taxonomy`, `therapeutic`) unchecked. The list is now
  derived from the CLI itself, so it cannot go stale again.

### Changed
- **Kraken2 host-removal confidence lowered 0.5 → 0.1 (now configurable).** The
  Kraken2 host-removal pass (used when no host reference is given) was
  hard-coded to `--confidence 0.5 --minimum-hit-groups 3`. That is so strict
  that even a bacteria-rich soil metagenome classified only ~0.01% of reads, so
  host removal removed essentially nothing. A confidence sweep on that sample
  showed 26.3% classified at 0.0, 4.3% at 0.1, 0.06% at 0.3 and 0.00% at 0.5 —
  i.e. 0.5 suppressed classification by three orders of magnitude. The default
  is now `--confidence 0.1 --minimum-hit-groups 2` (the usual host-depletion
  setting: removes real host while sparing divergent phage reads with only
  incidental k-mer matches), and both are exposed as
  `host_removal.kraken2_confidence` / `kraken2_min_hit_groups`. Raise toward 0.5
  to protect phage reads at the cost of leaving host in; lower to 0.0 for
  aggressive depletion. geNomad/CheckV still filter viral contigs downstream, so
  this does not change which phages are called — only how much host is removed
  before assembly. Added tests.

### Added
- **Module 15 — CRISPR spacer host prediction (SpacePHARER).** Adds a
  *computational* host prediction, the one therapy-relevant axis the pipeline
  did not compute (Module 14 could only say host range "requires experimental
  confirmation"). It matches prokaryotic CRISPR spacers (the Dion et al. 2021
  catalogue, `spacers_dion_et_al_2021`, carrying host taxonomy — the CRISPROpenDB
  data) against each candidate's ORFs with SpacePHARER (Zhang et al. 2021,
  *Bioinformatics* 37:3364) at a controlled FDR. **No new dependency burden:**
  SpacePHARER embeds the MMseqs2 core already required via Pharokka and installs
  from bioconda as one leaf binary with no Python deps (`conda install -c
  bioconda spacepharer`); the spacer catalogue is fetched with
  `phageflow download-databases --spacepharer`. The module is **run-level** (all
  of a sample's candidates at once, like Module 13), runs after comparative
  genomics and feeds Module 14 (which now surfaces the predicted host as a genome
  feature), and **self-skips cleanly** when the tool or the DB is absent, so an
  existing run is never broken. New `phageflow host-prediction` subcommand,
  `--from-module host-prediction`, `download-databases --spacepharer`, a `doctor`
  entry, config under `host_prediction:` (`enabled`, `fdr`) + `databases.spacepharer`.
  Outputs `{sample}_host_prediction.tsv` + `host_prediction_aggregate.tsv`
  (predicted host taxonomy, combined score, spacer-hit count per candidate).
  Still a prediction — spacer matching has high precision but partial coverage;
  confirm host range experimentally. Added tests.
- **Per-candidate relative abundance (RPKM/TPM-style) in the manifest.** The
  run-level `candidates_manifest.tsv` now carries `mean_depth`,
  `rel_abundance_pct` and `rel_abundance_tpm` for every candidate. Mean read
  depth (already computed by Modules 04/06, no re-mapping) is proportional to
  reads-per-base, so normalising it across a sample's candidates gives a
  length-corrected relative abundance: `rel_abundance_pct` = depth ÷ Σ depth ×
  100, and `rel_abundance_tpm` the same on the TPM scale (× 1e6, summing to
  1e6). This quantifies which recovered phages dominate a virome vs which are
  minor — e.g. ranking the many ds6 candidates by prevalence. Candidates with
  no coverage data are left blank. The per-sample digest table gains an
  `abund%` column. Pure computation over existing data — no new dependency.
  Added tests.
- **Module 13 over-completeness diagnostic for fragment groups.** When several
  candidates reconcile into one genome, their summed CheckV completeness should
  be ≈100%; a value far above that means the fragments *over-cover* the
  reference (they overlap) rather than tiling it. Each fragment group is now
  classified by a **redundancy factor** (combined completeness ÷ 100 ≈
  genome-equivalents) and, when the optional skani/Pyskani ANI matrix is
  available, by the **median pairwise ANI** among members: ANI ≥ 95% ⇒ redundant
  copies of one strain, lower ANI ⇒ a mix of strains/sub-populations — telling a
  genuinely fragmented single genome from overlapping/mixed-strain assemblies
  (e.g. the ds6 group of 16 fragments summing to ~1078%). Written to
  `compare_fragments.tsv` as `group_redundancy` / `group_median_ani` /
  `group_interpretation` and shown in the console panel. Pure computation over
  existing data — no new dependency; the ANI refinement degrades silently when
  Pyskani is absent. Added tests.
- **`phageflow run --metaviral` — optional third assembler (metaviralSPAdes).**
  `spades.py --metaviral` (Antipov et al. 2020, *Bioinformatics* 36:4126) is
  specialised for recovering full-length viral genomes from metagenomes, so its
  contigs complement the general SPAdes + MEGAHIT pool on fragmented viromes
  (e.g. the N50≈439 bp, 128k-contig ds6 assembly). It uses the **same SPAdes
  binary — no new dependency**, is **off by default**, and is additive: its
  contigs join the SPAdes+MEGAHIT pool before the cd-hit-est NR dedup, and a
  run that finds no viral component is logged and ignored (never fatal). Enable
  per-run with `--metaviral` or persistently with `assembly.metaviral: true`.
  Module 03 reports the metaviral contig count in the completion panel and adds
  `metaviral_ok` / `n_metaviral` columns to `assembly_summary.tsv`. Added tests.
- **`phageflow run --mode {auto,isolate,metagenome}` — explicit sample type.**
  Until now the pipeline inferred "purified isolate" vs "metagenome" implicitly
  from whether a host reference was given (`--host-file`/`--accessions` ⇒
  bwa-mem2 ⇒ isolate; otherwise Kraken2 ⇒ metagenome), which mis-treated a
  **purified isolate with no host reference** as a metagenome (coverage
  validation suppressed, geNomad left on `auto`). `--mode` makes the choice
  explicit and coherent across modules: `isolate` ⇒ full-strength Module 06
  coverage validation and geNomad `auto`; `metagenome` ⇒ subsampled coverage and
  geNomad `metagenome` calibration (unless a composition is pinned in config).
  `auto` (default) reproduces the previous inference, so nothing changes unless
  the flag is passed. The resolved type is recorded as a `sample_mode` column in
  `host_removal_summary.tsv` and honoured by Module 06. Added tests.

### Fixed
- **Single-contig genome plots no longer silently fail for small phages.**
  `pharokka_plotter.py` crashes on genomes it cannot build a circular map for —
  e.g. `np.quantile` over an empty gene-length list when the contig has no
  plottable CDS (common for tiny Microviridae/CRESS), which left candidates such
  as ds6_017/018/023 with a WARN and no figure. Module 07 now falls back to the
  linear pyGenomeViz renderer (built from the same Pharokka GBK) when the
  circular plotter produces no PNG, so every single-contig candidate still gets a
  plot; the circular failure is demoted to a detail line. Added tests.

### Changed
- **Module 14 (genome synthesis) no longer prints one line per candidate in
  summary mode.** For a many-candidate metagenome nearly every candidate is
  `partial` (expected for short-read fragments), which flooded the console with
  dozens of near-identical WARN lines. Those per-candidate completions are now
  suppressed in summary mode and replaced by a single **aggregated panel**
  (`therapeutic.print_batch_summary`): recovery-class and lifestyle breakdowns,
  how many candidates are unclassified (possible novel phage), and how many
  carry each notable feature (AMR / virulence / toxin-antitoxin / defense /
  anti-defense / depolymerase). Smaller runs keep the per-candidate lines.
- **The final output bundle now prints a completion panel** instead of a bare
  `N bundle(s) under …` line: candidate count, a per-quality-tier breakdown,
  reconciled genome groups (count each as ONE phage), the viral-survey headline
  when present, and the paths to the bundles, `00_SUMMARY/`, reconciled genomes
  and the Bandage assembly graph. Added tests.

### Added
- **Informational viral survey after host removal (Module 02).** A second,
  optional Kraken2 pass with a **viral-specific** database (RefSeq viral)
  classifies the reads retained after host removal, estimating how much of the
  non-host fraction matches *known* viruses vs is unknown (potential novel
  phage, recovered downstream by geNomad/CheckV). It is strictly read-only — it
  never filters or rewrites reads — and self-skips when no viral DB is
  configured or kraken2 is unavailable, so existing installs are unaffected.
  Results are shown in a completion panel, persisted to
  `reports/02_host_removal/{sample}/{sample}_viral_survey.tsv`, and summarised in
  the bundle's `00_SUMMARY/SUMMARY.md`. On by default (`host_removal.viral_survey`);
  the DB is `databases.kraken2_viral`.
- **`download-databases --kraken2-viral`** fetches the newest viral Kraken2
  build (`kraken/k2_viral_YYYYMMDD.tar.gz`, ~1 GB) from the public S3 index with
  a pinned fallback, validates `hash.k2d`, and records it under
  `databases.kraken2_viral`. Included in `--all`, and surfaced as a row in
  `phageflow doctor`. Added `test_viral_survey.py` and CLI/config tests.
- **`--tiers` filter to restrict annotation and downstream work by Module 06
  quality tier (`cli.py`, `modules/runner.py`).** By default every candidate is
  annotated (`--tiers all`). Passing e.g. `--tiers complete`, `--tiers complete,hq`
  or `--tiers hq` limits Module 07 (annotation) and everything downstream to
  candidates whose tier matches, reading the tier from
  `reports/06_quality/{sample}/rename_map.tsv`. Accepts canonical names
  (`complete`, `high-quality`, `medium-quality`, `large-nd`, `bin-rescue`) and
  short aliases (`hq`, `mq`, `large`, `bin`); an unknown tier aborts with a clear
  error before any work starts. Skipped candidates are reported in a log line.
  Added `parse_tiers` / `_candidate_tiers` and tests.

### Fixed
- **Kraken2-mode host removal no longer reports a misleading `0 → N` with
  `phage=N/A host=N/A` (`modules/host_removal.py`).** The completion panel's
  "reads in" total was derived only from the Kraken2 report's `root` row, but a
  sample where Kraken2 classifies nothing has no `root` row, so the total stayed
  0 while the retained count was in the millions — printing e.g.
  `Read pairs : 0 → 3,325,912  phage=N/A host=N/A`, which reads like a failure.
  The total is now computed as `unclassified + root` via a new pure
  `_count_kraken2_reads` helper, so a 100 %-unclassified sample reports
  `N → N  phage=100% host=0%` (all read pairs retained as non-host), explained by
  the existing high-unclassified-fraction warning. Added `test_host_removal_kraken2.py`.
- **Coverage validation no longer aborts on multi-contig candidates
  (`modules/quality.py`).** The Module 06 read-recruitment coverage step wrote
  every contig of a candidate under the bare candidate id, so a multi-contig
  candidate (e.g. a bin-rescue bin) emitted several records with the same name.
  That produced duplicate `@SQ` entries, which made `samtools view/sort` exit 1
  (`Duplicate entry ... in sam header`) and skipped coverage/integrity validation
  for *all* candidates in the sample. The combined reference now gives each
  contig a unique name (`{cand}__c{n}` for multi-contig candidates, bare id
  otherwise) via a new `_write_combined_reference` helper, and per-candidate
  depth is aggregated back through the returned name→candidate map. Added 3 tests.
- **MEGAHIT no longer aborts on 300 bp reads (`modules/assembly.py`).** For PE300
  input the k-mer selector extended the MEGAHIT `--k-list` up to 281, but
  MEGAHIT's hard maximum is k=255, so MEGAHIT exited with status 1 on every PE300
  dataset and the assembly silently fell back to SPAdes-only. `_kmers_for_read_length`
  now caps emitted MEGAHIT k-mers at 255 (effective max 241, the proven PE250
  value), restoring the two-assembler union on 300 bp data. Added `test_assembly_kmers.py`.
- **Small identical genomes no longer slip through Module 06 dereplication
  (`modules/quality.py`).** With Pyskani present, `_dereplicate` ran skani over
  all candidates; skani under-samples markers on very short genomes, so an
  identical ~6.5 kb Inovirus pair (uisek04_002 / uisek04_003, ANI 100%) was left
  split and only caught downstream at Module 13. The skani pass is now reinforced
  with a minimap2 alignment pass over the small-genome subset (`< 20 kb`), and
  the two clusterings are merged via a new pure `_merge_clusterings` helper. The
  merge is monotonic (it only joins clusters, never splits them), so it collapses
  the small-genome redundancy skani misses without regressing skani's
  large-genome result. Added 4 merge-clustering tests.

### Added
- **PhageRBPdetect RBP HMMs installable in one command (`cli.py`).**
  `phageflow download-databases --phagerbpdetect` (and `--all`) now fetches the
  PhageRBPdetect HMM profile set (Boeckaerts et al. 2022, *Viruses* 14:1329; 92
  profiles, ~12 MB, from the versioned GitHub repo) and auto-writes
  `rbp.hmm_db` to the user config, activating the optional profile-based RBP
  evidence in Module 12. It reuses `hmmsearch` (already required by Module 11 /
  dbAPIS), so it adds **no new tool or environment**; `phageflow doctor` now
  reports PhageRBPdetect status.

### Changed
- **Module 13 console panel no longer prints one line per candidate
  (`modules/compare.py`).** The species-level groups panel enumerated every
  group, so a virome where most candidates are distinct (e.g. 73 → 73 singleton
  groups) printed dozens of lines. It now enumerates only multi-candidate
  groups (the redundancy / cocktail-relevant ones, capped at 10 with a "+N
  more"), and collapses the singletons into a single count. The full assignment
  is unchanged in `compare_clusters.tsv`. Added a panel test.
- **Docs: README output tree + `results.md` updated.** The README `final/`
  structure now shows the quality-tier subfolders, `00_SUMMARY/` and
  `reconciled_genomes/` and the `{candidate_id}-{taxon}` naming, the key-files
  table and the `annotate:` config table gain the new artifacts and the
  `plots` / `jobs` settings; `results.md` records the SRA metagenome datasets
  (ds4 / ds5) used to develop and validate metagenome mode.
- **Final bundle now carries run-level provenance and reconciled-genome groups
  (`modules/bundle.py`).** Previously a reader of `final/` could not tell which
  candidates were fragments of one genome, nor find the run summary (it was
  console-only). Three additions, all computed already and surfaced where they
  are useful (MIUViG-style hand-off; Roux et al. 2019):
  (1) `final/{sample}/00_SUMMARY/` with a generated `SUMMARY.md` (candidate
  table + a genome-groups section) and copies of `candidates_manifest.tsv` and
  Module 13's `compare_fragments.tsv` / `compare_clusters.tsv` /
  similarity matrix; (2) each candidate's `candidate.json` and `REPORT.md` now
  record its reconciliation group (e.g. "fragment of genome G1 with …"), so
  co-linear fragments are not mistaken for separate phages; (3)
  `final/{sample}/reconciled_genomes/G*_fragments.fasta` gathers each group's
  member contigs as **separate records** — never concatenated into one
  sequence, since the fragments are unordered and unoriented (INSDC deposits a
  split genome as separate contigs; long-read/hybrid closes it — Elek et al.
  2023, Nayfach et al. 2021) — with a `README.txt` stating the caveat. Added
  `_read_fragment_groups`, `_write_run_summary`, `_write_reconciled_genomes`
  and tests.
- **Final bundles are grouped by Module 06 quality tier
  (`modules/bundle.py`).** Each candidate's folder now sits inside a numbered
  tier subfolder — `final/{sample}/1_complete/`, `2_high-quality/`,
  `3_medium-quality/`, `4_large-nd/`, `5_bin-rescue/` (unrecognised/missing
  tier → `9_other/`) — instead of all candidates sharing one flat directory.
  The numeric prefix keeps a file browser's alphabetical sort in quality order
  (a bare tier name would list `large-nd` before `medium-quality`). The
  per-candidate folder inside keeps its `{candidate_id}-{taxon}` name, and the
  shared `assembly_graph/` stays at the sample root. Tier comes from the
  manifest `tier` column (falling back to `checkv_quality`). Added `_tier_dir`
  and tests.
- **Module 07 annotation now runs candidates concurrently
  (`modules/annotate.py`, `modules/runner.py`, `utils/config.py`).** Each
  Pharokka invocation reloads its databases, so the per-candidate cost is
  dominated by fixed startup — on a many-candidate virome this serial tail is
  the single largest chunk of a run (≈45% on a 9-candidate metagenome). The
  runner now annotates several candidates at once through a thread pool, which
  overlaps that startup and cuts module-07 wall-clock roughly linearly. A new
  `annotate.jobs` setting controls it: `auto` (default) scales with the thread
  budget, capped at 3; an integer forces that many jobs; `1` keeps the serial
  path. The per-candidate thread budget is split across jobs so N concurrent
  Pharokka runs do not oversubscribe the CPU, and the only cost is one database
  copy in RAM per job. Per-candidate output is **byte-for-byte identical** to the
  serial path — same gene caller (PHANOTATE single / prodigal-gv meta), genetic
  code, dnaapler probe and locus tags; only the live progress widget is
  suppressed while parallel (one rich `Live` slot) and completion lines arrive
  as each candidate finishes. The shared `annotation_summary.tsv` write and the
  in-process pyGenomeViz plot (matplotlib is not thread-safe) are serialized
  with locks. Added tests for job resolution, thread-share pass-through,
  concurrent-write safety and the parallel runner path.
- **Final bundle folders are now named `{candidate_id}-{taxon}`
  (`modules/bundle.py`).** Each candidate's folder under `final/{sample}/`
  previously carried only the bare candidate id, so a virome's final output
  was a wall of opaque `{sample}_NNN` directories. The folder now appends a
  short taxon tag taken by descending rank precedence — taxmyPHAGE genus →
  taxmyPHAGE family → geNomad family, falling back to `unclassified` when none
  is assigned — e.g. `gut03_001-Taipeivirus`. A single hyphen marks the
  id/taxon boundary (ids and slugs only ever contain word chars and
  underscores, so `-` is never ambiguous). The id stays first so folders
  keep sorting by candidate quality order, and rank words (`sp.`/`phage`) are
  dropped from the tag. Only `final/` (the shipped bundle) is affected; the
  working candidate files keep their ids. Added `_taxon_slug` and tests.
- **Genome plots in Module 07 are gated by quality on many-candidate runs
  (`modules/annotate.py`, `utils/config.py`).** The per-candidate genome plot
  (pharokka circular / pyGenomeViz linear) is single-threaded and ran for every
  candidate, adding a long serial tail on a virome (~dozens of plots). A new
  `annotate.plots` setting controls it: `auto` (default) draws all plots on a
  small isolate run but only complete/high-quality candidates on a
  many-candidate / metagenomic run (`is_summary()`); `all`/`none` force either
  extreme; `top` always restricts to top-quality. An unknown tier (e.g. a
  standalone annotate run with no `rename_map.tsv`) always plots, so plots are
  never silently dropped. Annotation data (GBK/GFF/TSV) is unaffected — only the
  PNG/plot is skipped. Added `test_annotate_plots.py`.
- **Mode-aware read-recruitment coverage in Module 06 (`modules/quality.py`).**
  The Step-6 coverage validation mapped the full post-host-removal read set back
  to every candidate and raised breadth/CV "genome integrity" warnings. That is
  sound for a purified isolate (bwa-mem2 host removal: ~uniform depth, ~100%
  breadth expected) but misleading and slow for a metagenome/virome (Kraken2
  host removal), where each candidate is one of hundreds of genomes at differing
  abundance — depth tracks abundance, CV is legitimately uneven, so the warnings
  are false positives and the full mapping costs ~hours. Module 06 now infers the
  sample type from the authoritative `host_removal_summary.tsv` (`mode` column)
  and, in metagenomic mode, maps only a `_METAGENOME_COV_SAMPLE` (1.5M)-pair
  `seqtk` subsample and records breadth/depth/CV **without** raising the integrity
  warnings. Purified isolate mode is unchanged (full read set, both warnings).
  No new tool (seqtk is already a host-removal dependency) and no behavioural
  change for isolate runs. Added `test_quality_coverage_mode.py`.
- **Module 06 completion panel groups annotation-ready candidates by recovery
  class (`modules/quality.py`).** The panel previously printed one `✓ <id>` line
  per candidate — dozens of lines for a virome. It now groups candidates by
  recovery class in descending quality (Complete → High-quality →
  Medium-quality → Large → Bin-rescue), one line per non-empty class with a count
  and up to 6 representative ids (`… +N more` for the rest). Candidates are
  already numbered in this quality order, so the grouping both lists them
  best-first and makes each class explicit. The per-candidate detail stays in
  `rename_map.tsv` and `candidates_manifest.tsv`. Added
  `test_quality_candidate_groups.py`.
- **Summary console tier for many-candidate samples (`utils/logger.py`,
  `modules/runner.py`).** Compact mode still printed one OK line per candidate
  for each of modules 07–14, so a virome with dozens of candidates emitted
  hundreds of lines. A new summary tier (`set_summary`/`is_summary`) collapses the
  routine per-candidate OK line to a hidden `log_detail` line while keeping WARN
  completions visible; the runner enables it automatically above
  `_SUMMARY_MIN_CANDIDATES` (12) candidates unless `--full` is passed, and drives
  a coarse progress heartbeat for the slow annotation module so it still shows it
  is advancing. Small isolate runs stay below the threshold and keep the readable
  one-line-per-candidate output. All per-candidate detail remains in the report
  TSVs and the final Resumen table; `-v` restores the per-candidate lines.
  - No per-candidate progress widget in summary mode (`utils/logger.py`,
    `modules/annotate.py`, `modules/resistance.py`): a live Rich progress bar
    cannot animate under `tee` (non-TTY) and left one blank line per candidate —
    dozens of blank lines between heartbeats. Modules now build their bar via a
    new `make_progress()` factory that returns a no-op in summary mode, so a
    many-candidate run prints no blank-line noise; single/few-candidate runs keep
    the animated bar unchanged.
  - The annotation heartbeat now reports percent complete, elapsed time and a
    running ETA (e.g. `Module 07 — annotation: 21/58 (36%) · 42m elapsed · ~1h18m
    left`) and updates ~12 times instead of ~8, so the long module no longer
    looks stalled.
  - One compact completion line per per-candidate module in summary mode
    (`modules/runner.py`): modules 08–14 are no longer silent (or near-silent)
    on a many-candidate sample — each prints `[<module>] N candidate(s)
    processed` after its loop instead of nothing or one line per candidate. The
    per-candidate content stays in the final summary table and the per-module
    TSVs.
  - The final output bundle (`modules/bundle.py`) no longer prints one line per
    candidate in summary mode — the per-candidate line routes to detail (`-v`)
    and only the `N bundle(s) under …` total remains.
- **Console output fully in English; panels/tables use the full terminal width
  (`utils/logger.py`, `modules/sample_summary.py`, 11 module panels).** The
  per-sample summary table (columns, header and fragment notes) was the last
  Spanish console text and is now English. Completion panels no longer hard-code
  `width=120`; the shared Rich console takes the terminal width (120-column floor
  so a piped log stays readable, 200-column cap; `COLUMNS` overrides), and panels
  inherit it via the new `panel_width()`.
- **Quieter console in modules 04/06/07 on many-candidate samples
  (`modules/coverage.py`, `modules/quality.py`, `modules/annotate.py`).** Viromes
  produce thousands of contigs and dozens of candidates, which flooded the
  console: Module 04 printed one line per ultra-high-coverage contig, Module 06
  two lines per candidate (depth/CV + "uniform coverage OK"), and Module 07 ~8
  tool-status lines per candidate ([Pharokka] mode/OK/CDS, circular map, PNG, CDS
  report). These per-item lines now go through `log_detail` (shown only at
  VERBOSE / `-v`) — at NORMAL the summary panels and WARN lines still appear, and
  Module 07 shows just its live per-candidate progress bar plus one summary line.
  The summary counts, warnings and all TSV/report outputs are unchanged. A
  single-candidate run keeps its full per-step lines.
- **Removed the unused legacy therapeutic exclusion toggles
  (`utils/config.py`, `config/default_config.yaml`).** `temperate_fails`,
  `amr_fails` and `virulence_fails` were read into `TherapeuticConfig` but never
  used — Module 14 reports lifestyle / AMR / virulence as descriptive genome
  features, not pass/fail gates. Dropped the fields, their config parsing and the
  default-config entries. The config parser ignores unknown keys, so an existing
  config.yaml that still lists them keeps loading unchanged.
- **Less redundant per-candidate console output in modules 07/09/10
  (`modules/annotate.py`, `modules/lifestyle.py`, `modules/taxonomy.py`).** Each
  candidate previously printed its CDS counts, PhaStyle call/probability or
  taxonomy genus/species twice — once in a per-tool line and again in the
  per-candidate completion line. The per-tool success lines no longer repeat
  those values: the `[CDS report]` line now shows only the output path, and the
  PhaStyle/taxmyPHAGE success lines are dropped in favour of the completion
  line (failure/"no usable result" warnings are unchanged). No behavioural or
  output-file change.
- **ANI-based dereplication at MIUViG vOTU thresholds (`modules/quality.py`,
  `modules/ani.py`).** Module 06 now dereplicates annotation-ready candidates
  with skani ANI + aligned fraction (via the optional Pyskani binding) at the
  species-level vOTU thresholds (95% ANI over 85% aligned fraction), and the
  cluster representative is the most complete then longest candidate (dRep-style
  selection). Because skani's whole-genome ANI/AF are invariant to a circular
  genome assembled at a different start position or strand, this collapses
  SPAdes-vs-MEGAHIT reconstructions of one genome that the previous
  linear-containment check reported as two separate candidates (e.g. a 6.5 kb
  circular *Inoviridae* phage, ANI 100%). When Pyskani is unavailable the
  minimap2 (small-genome) fallback now **sums coverage across alignment blocks**
  before thresholding, so circular rotations split into multiple blocks are
  still recognised. No new required dependency (skani/Pyskani optional; blastn/
  minimap2 fallback). References: Roux et al. 2019 (MIUViG, Nat Biotechnol
  37:29); Nayfach et al. 2021 (CheckV, Nat Biotechnol 39:578); Olm et al. 2017
  (dRep, ISME J 11:2864); Shaw & Yu 2023 (skani, Nat Methods 20:1661). Added 18
  dereplication/ANI tests.

### Added
- **Ensemble completeness wired into the run-level manifest
  (`modules/manifest.py`, `modules/quality.py`).** The manifest now carries
  `ensemble_completeness` and `ensemble_agreement` columns per candidate,
  fusing CheckV completeness, the rescue calibrated probability (looked up by
  the candidate's representative contig from `<sample>_rescue_scored.tsv`) and
  geNomad's virus score via `rescue.ensemble`. To make the geNomad signal
  reachable downstream, `virus_score` is now persisted as a column in
  `rename_map.tsv`. All inputs are optional: with only CheckV present the
  agreement reads `single`; with none, both columns are left blank. Added
  2 manifest tests.
- **Four bioinformatic methodological novelties (one feature set).** Each is
  pure-Python (standard library; Pyskani optional), tested, and builds on the
  existing rescue/compare infrastructure without new required dependencies:
  1. **Genome resolution synthesis (`rescue/resolve.py`).** Combines
     assembly-graph circularity (`gfa`), paired-end fragment reconciliation
     (`reconcile`) and per-contig rescue scores into explicit *molecules*, so a
     sample's *N contigs* are reported as the genomes they actually represent —
     one circular/complete genome, a multi-fragment molecule of linked contigs,
     or unresolved fragments — each contig assigned to exactly one molecule
     (no double counting). Wired into the rescue step as
     `<sample>_resolution.tsv` plus a headline in the completion panel and
     summary TSV. Gurobi-free counterpart to the Phables resolution step
     (Mallawaarachchi et al. 2023, Bioinformatics 39:btad586).
  2. **Ensemble calibrated completeness (`rescue/ensemble.py`).** Fuses two
     *independent* completeness estimators — CheckV (alignment-based) and the
     rescue calibrated probability (reference-free) — in log-odds space
     (logarithmic opinion pool), tempered by geNomad's virus score, reporting
     an agreement flag. Available as a library function (CheckV 2021; geNomad
     2024).
  3. **Split-conformal completeness prediction (`rescue/conformal.py`).** Adds a
     distribution-free guarantee on top of the calibrated probability: a
     class-conditional (Mondrian) conformal prediction set over
     {complete, incomplete} with ≈1−α coverage per class — a singleton for a
     confident call, both labels for an abstention, neither for an outlier. A
     `conformal_set` column is now written in the rescue scored TSV (Vovk et al.
     2005; Angelopoulos & Bates 2023).
  4. **Alignment-free ANI channel for Module 13 (`modules/ani.py`).** Optional
     skani ANI via the pure-Python Pyskani binding, written as
     `compare_ani_matrix.tsv` alongside the blastn VIRIDIC-style matrix; skipped
     cleanly when Pyskani is absent (new optional `ani` extra). skani: Shaw & Yu
     2023, Nat Methods 20:1661; Pyskani: Larralde 2025, NAR Genom Bioinform
     7:lqaf095.
  Added 32 unit tests (ensemble, conformal, resolve, ani).
- **Package import smoke test (`tests/test_package_imports.py`).** Discovers
  every submodule under `phageflow/` with `pkgutil.walk_packages` and imports
  it, so a module that fails to import on a clean checkout — or a new module not
  wired into the conda recipe's `test.imports` — is caught automatically. Also
  completed `conda-recipe/meta.yaml` `test.imports` to cover every current
  module (incl. `bundle`, `rescue_signals`, `read_composition`,
  `sample_summary`) and the `rescue` / `bench` subpackages. Repository hygiene:
  verified no build/cache artifacts are tracked (`.gitignore` already covers
  them), versions are in sync across `__init__.py` / `pyproject.toml` /
  `conda-recipe`, and no dead code (vulture-clean at ≥80% confidence).
- **`phageflow doctor` — one-command install/config verification for any
  machine (`cli.py`).** Checks every external tool the pipeline calls (grouped
  by module, with version) and every reference database path, resolved exactly
  as a real run would on that machine (`--config`/`--project` > user config >
  `$PHAGEFLOW_DB` > bundled defaults). Required tools are distinguished from
  optional ones (fastqc, multiqc, mash, minimap2, kraken2, taxmyphage,
  hmmsearch, dnaapler, PhaStyle/prokbert); missing optional tools and databases
  are reported but never fail the check. Exit status is non-zero only when a
  **required** tool is missing, so `doctor` can gate a run or CI
  (`phageflow doctor && phageflow run ...`). README gains a "Verify the install"
  section. Added 3 unit tests.
- **Read-level taxonomic composition surfaced from the Kraken2 host-removal
  report (`modules/read_composition.py`).** When host removal runs in Kraken2
  mode, Kraken2 already classifies every input read, but that full profile was
  only used to drive extraction and a sub-sampled contamination screen. The new
  **read-only, never-fatal** parser reads the existing
  `<sample>_k2.report` (no new tool, DB or extra Kraken2 run) and persists a
  `<sample>_read_composition.tsv` with the super-kingdom breakdown
  (unclassified / Viruses / Bacteria / Eukaryota / Archaea) and the top species,
  plus headline QC metrics — chiefly the **viral read fraction** (a pre-assembly
  indicator of how phage-rich the library is) and the bacterial read fraction.
  The viral read fraction and bacterial read % are added to
  `host_removal_summary.tsv`, and a one-line composition summary is printed
  (demoted to detail in compact mode). This characterises each library
  independently of assembly outcome, so a single complete genome and a set of
  incomplete fragments can be read against the composition of their source
  reads. Added 9 unit tests.
- **Per-sample mini-summary at the end of each `phageflow run` sample
  (`modules/sample_summary.py`).** A single compact Rich panel digests how the
  sample was processed (host-removal mode) and what was recovered — a per-candidate
  table (length, completeness, topology, tier, taxonomy, lifestyle) read from the
  run-level manifest — instead of scrolling back through every module. It is
  **fragment-aware**: a lone genome reported as several candidates is flagged as
  such, from Module 13 redundancy clusters *and* from genome-rescue reconciliation
  groups that link more than one contig ("posibles partes de un mismo genoma"),
  so "5 candidates" is not mistaken for "5 distinct genomes". Read-only and never
  fatal. Added 7 unit tests.
- **Genome-rescue signals now run by default in `phageflow run`
  (`modules/runner.py`).** The orthogonal completeness/packaging evidence
  previously reached only through the separate `phageflow rescue-signals`
  command (DTR/ITR termini, GC-skew, assembly-graph circularity, coverage CV,
  packaging terminus, PE fragment linkage → calibrated noisy-OR confidence +
  fragment reconciliation) is now a first-class pipeline step (`rescue`),
  executed after coverage (module 04) on every run. It reuses the contigs and
  the retained SPAdes `.gfa` from assembly and the coverage TSV/BAM from module
  04, writing its per-contig signals, calibrated scores, fragment links,
  reconciliation groups and packaging classes under
  `reports/rescue_signals/<sample>/`. The step is **non-fatal** and
  self-skipping (degrades gracefully when the graph, coverage or BAM are absent,
  e.g. on `--from-module` past assembly), is selectable for resume via
  `--from-module rescue`, and can be turned off with a new `run --no-rescue`
  flag. Added 1 runner stub + existing CLI-choice parity test now covers it.
- **Benchmark figures — publication-ready calibration plots
  (`bench/figures.py`, `phageflow bench --figures`).** `render_figures()` reads
  the benchmark's `benchmark_scores.tsv` and `benchmark_calibration_curve.tsv`
  and renders four PNGs into `<report>/figures/`: a **reliability diagram**
  (raw vs calibrated, point area ∝ bin count), an **ROC curve** with AUROC, a
  **confidence-by-truth** distribution (complete vs not), and the **adopted
  isotonic calibration curve**. Plotting uses the matplotlib Agg backend (no
  display needed) and is wired into `phageflow bench` behind a
  `--figures/--no-figures` flag (default on, non-fatal if plotting fails). Added
  2 unit tests.
- **Isotonic calibration layer — calibrated completeness probability
  (`rescue/calibration.py`).** The raw noisy-OR confidence *ranks* completeness
  well (benchmark AUROC ≈ 0.91) but is not a probability: on the 12-genome ×
  5-seed assembly benchmark (n = 528, 67 complete) the supporting-signal floor
  reads 0.30 where only ~2 % are truly complete, while ≥ 0.9 is ~100 %. A
  monotone isotonic curve fit on that benchmark now maps the raw score to a
  calibrated probability, reported as a new **`calibrated_confidence`** column in
  the per-contig rescue scores (`write_scores_tsv`) and in the benchmark's
  `benchmark_scores.tsv` — the raw confidence and the completeness class are left
  unchanged. `phageflow bench` also writes a clean, directly-adoptable
  `benchmark_calibration_curve.tsv` (one anchor per distinct raw score, weighted
  pool-adjacent-violators), and `rescue.calibration.load_curve()` re-adopts it
  after a larger or real-data run. Added 7 unit tests.
- **Benchmark calibration set — expanded panel + seed replicates
  (`bench/harness.py`, `phageflow bench --replicates`).** The ground-truth panel
  grows from 5 to **12 genomes** spanning ~5–60 kb across both topologies and all
  packaging types, including two **circular genomes with no terminal repeat**
  (`mv_circular`, `circ_large`) that force graph-circularity to carry
  completeness on its own. `run_benchmark(..., replicates=N)` (CLI
  `--replicates`) runs N independent draws over seeds `base..base+N-1`, each
  re-synthesising the panel and re-simulating reads, and **pools** them into one
  calibration set — turning a handful of positives into a set large enough to
  fit a reliability curve without overfitting. Every `benchmark_scores.tsv` row
  now records its `seed`, and per-seed work is isolated in its own subdirectory.
  Added 2 unit tests.

### Changed
- **Repository hygiene / docs accuracy pass.** Audited the tree after the
  novelty merges: no dead code (vulture-clean at ≥80% confidence; the remaining
  low-confidence hits are pytest fixtures and dataclass fields), no stray
  `print`/`breakpoint`/`pdb`/TODO, no tracked build or cache artifacts, versions
  in sync, CI green. Fixed two accuracy gaps the wiring left: the
  `rescue_signals` module docstring now lists the `_resolution.tsv` output and
  the calibrated-probability/conformal columns of the scored TSV, and
  `environment.yml` documents the optional `ani` extra (skani/Pyskani).
- **Completed the bioinformatic reframe across the remaining modules
  (`modules/lifestyle.py`, `rbp.py`, `compare.py`, `counterdefense.py`,
  `resistance.py`, `runner.py`).** The Module 14/08 reframe left therapeutic /
  biosafety framing in modules it did not touch; this aligns their docstrings
  and console labels with the bioinformatic framing. Lifestyle is described as a
  genome *feature*, not a biosafety selection gate; the resistance completion
  panel label "Biosafety flag" becomes "AMR/VF present" (matching the renamed
  `amr_vf_present` field); depolymerases/RBPs and anti-CRISPR are framed as
  functional / host-range characterisation rather than therapeutic traits; and a
  stale "resistance module (07)" cross-reference is corrected to module 08.
  Language/docstring only — no behaviour change; 289 passed, ruff clean.
- **Module 14 reframed from a therapeutic scorecard to bioinformatic genome
  synthesis (`modules/therapeutic.py`, `cli.py`, `modules/runner.py`,
  `modules/manifest.py`, `modules/bundle.py`).** The module no longer issues a
  PASS / REVIEW / FAIL therapeutic verdict. It now aggregates the upstream
  evidence (CheckV completeness + topology, lifestyle, gene content, taxonomy)
  into a **genome-recovery class** — `complete` (≥ `min_completeness` and a
  closed topology: circular / DTR / ITR), `draft` (≥ `min_completeness` but
  open), `partial` (< `min_completeness`), or `unknown` (no completeness
  estimate) — plus a descriptive `features` string. Lifestyle, AMR, virulence
  and defence content are reported as **features, never as pass/fail gates**,
  so a single sample may resolve as one complete genome or as several partial
  fragments without being judged "unsuitable". The manifest column
  `therapeutic_verdict` is renamed `genome_class`; the bundle report line
  "Therapeutic verdict" becomes "Genome class". Internal identifiers (step
  directory `14_therapeutic`, CLI command `therapeutic`, config key) are kept
  for back-compat. The legacy `temperate_fails` / `amr_fails` /
  `virulence_fails` config toggles are retained but unused.
- **Module 08 reframed from a biosafety gate to a functional gene screen
  (`modules/resistance.py`).** The resistance summary reports gene *content*
  (AMR / virulence / toxin–antitoxin presence) as a neutral `amr_vf_present`
  flag instead of a `biosafety_flag`; wording no longer frames any gene as
  disqualifying "before therapeutic use" but as a note in genome
  characterisation.
- Reframe is semantics- and language-only; tests updated to the new
  `genome_class` / `features` contract (test_parsers, test_manifest,
  test_bundle). 268 passed, ruff clean.
- **Quieter console for multi-candidate samples (`modules/annotate.py`).** The
  per-candidate descriptive lines of Module 07 (genome stats, genetic code, the
  `[1/2]`/`[2/2]` plan) are now demoted to VERBOSE in compact mode (several
  candidates), so the annotation step collapses to one line per candidate at the
  default verbosity. A single-candidate run keeps the full lines; nothing is lost
  (detail prints at `-v` and lives in the per-candidate reports).

### Fixed
- **Pharokka `--dnaapler` reorientation no longer logs as an error on genome
  fragments (`modules/annotate.py`).** On a single-contig fragment with no
  terminase anchor, `dnaapler phage` exits non-zero and aborts Pharokka; the
  pipeline already retried without reorientation, but surfaced the fully-handled
  condition as two alarming `WARN` lines (including a full command dump). The
  single-contig path now *probes* `--dnaapler` with `check=False` (so the
  expected non-zero exit neither raises nor prints a generic `WARN`; the detail
  stays in the Pharokka log) and, when it is not applicable, emits a single
  calm `INFO` note before annotating without reorientation. Functional behaviour
  is unchanged — the genome is still annotated; only the log noise is removed.
  Tests updated to drive the probe via return codes.
- **Graph-circularity signal resurrected (`rescue/gfa.py`, `rescue/signals.py`,
  `modules/rescue_signals.py`, `modules/assembly.py`).** The `graph_circular`
  rescue signal never fired — in the benchmark *or the production pipeline* —
  because of two latent bugs the faithful benchmark exposed: (1) the code looked
  for `assembly_graph.gfa`, a filename modern SPAdes no longer writes (it emits
  `assembly_graph_with_scaffolds.gfa` / `assembly_graph_after_simplification.gfa`),
  so the graph was silently absent, and Module 03's cleanup even deleted the
  real files; (2) circularity was tested only as a single-segment self-loop or
  branch-free cycle, which a real circular genome — a multi-segment contig whose
  collapsed terminal repeat leaves a spur — never satisfies. Now `resolve_gfa()`
  finds the graph SPAdes actually wrote (preferring the `_with_scaffolds` graph,
  which carries `P` path lines), and circularity is decided on the **contig's
  own path** (`parse_paths` + `path_circular`): a contig is circular when a link
  closes its path walk back to its start, matched by contig name — handling
  multi-segment contigs that no length match could. Falls back to the previous
  segment matching when a graph has no path lines. Added 5 unit tests.

### Added
- **Benchmark score report now records which signals fired.**
  `benchmark_scores.tsv` gains six columns — `terminal_repeat`, `graph_circular`,
  `has_terminus`, `coverage_cv`, `n_signals`, `signals` — so a per-contig
  confidence can be read back to the exact evidence that produced it (e.g.
  whether a complete circular genome scored via graph topology or terminal
  redundancy). Makes the calibration auditable instead of a bare number.
- **Low-coverage assembly fallback (`bench/assemble.py`).** At low fold coverage
  SPAdes auto-selects a k set whose largest k has too-thin per-k-mer depth to fit
  its coverage model ("Invalid kmer coverage histogram", OS return 64), dropping
  the whole assembly. `assemble()` now retries with a smaller top-k ladder
  (`21,33` → `21`) so low-coverage libraries assemble into fragments — the
  negative examples the calibration needs — rather than being skipped. Explicit
  `kmers=` disables the fallback. Added 4 unit tests.
- **Faithful benchmark — all six rescue signals exercised from real evidence
  (`bench/mapreads.py`, `bench/truth.py`).** In *assembly* mode the benchmark no
  longer measured only the sequence-level signals: the graph-circular, terminus
  and coverage-CV signals never fired, so a complete circular genome could score
  like a fragment. Now (1) circular genomes are simulated from an origin-spanning
  template (`simulation_template`) so SPAdes closes them and `graph_circular`
  fires; and (2) the simulated reads are realigned to the assembled contigs
  (bwa-mem2 → sorted BAM) and the **terminus τ** and **coverage-CV** signals are
  derived from that BAM via the *same* `terminus_and_packaging` /
  CoverM-layout-coverage path the pipeline uses on real data (Module 04 +
  Module RS) — no ground-truth leakage. The aligner is detected and skippable
  (no new hard dependency, no dedicated env): without bwa-mem2/samtools the run
  proceeds with those read-level signals reported absent. The command builders
  and the depth→coverage aggregation are unit-tested; the harness still only
  **measures** the score — priors unchanged. Added 7 unit tests.
- **`phageflow bench` — end-to-end rescue benchmark runner.** Drives the harness
  from a single command: synthesises the ground-truth panel, and in *assembly*
  mode simulates Illumina reads per genome (InSilicoSeq preferred, else ART —
  `bench/simreads.py`) and assembles them with SPAdes (`bench/assemble.py`),
  scores the resulting contigs with the rescue subsystem, labels each contig by
  the fraction of its source genome it covers, and writes a calibration report
  (`benchmark_scores.tsv`, `benchmark_calibration.tsv`, `benchmark_reliability.tsv`,
  `benchmark_isotonic.tsv`). With no simulator/assembler installed it falls back
  to deterministic fragmentation, so the command runs anywhere; `--mode` forces
  either path. The read simulators and SPAdes are detected and skippable (no new
  hard dependency, no dedicated env); the command builders and the orchestrator
  (fragment mode) are covered by unit tests. The harness only **measures** the
  score — the noisy-OR priors are unchanged pending an adopted calibration run.
  Added 5 unit tests.
- **Rescue benchmark harness — dependency-free scaffold (`phageflow/bench/`).**
  The pure-Python core of the planned calibration/validation benchmark for the
  genome-rescue subsystem: synthetic ground-truth genomes with a controllable
  two-domain GC skew and optional direct terminal repeat (`truth.py`); a
  fragmenter that cuts a genome into contigs with known completeness labels
  (`fragment.py`); a read-start (SAM) simulator reproducing `cos`/`pac`/flat
  packaging signatures without an aligner (`simulate.py`); and calibration
  metrics — Brier score, AUROC (ties averaged), reliability-diagram bins, and a
  pool-adjacent-violators isotonic recalibration map (`metrics.py`) — tied to the
  rescue score via `evaluate.py`. The whole loop (synthesize → fragment →
  simulate → score → evaluate) runs in CI with no external tool. The harness only
  **measures** the score; the per-signal priors stay unchanged until a real
  calibration run (victus-side: read simulation, assembly, comparator runs
  against metaviralSPAdes + CheckV, Phables optional) replaces them. Added 15
  unit tests.
- **Packaging-strategy classification (genome rescue, descriptive).** The
  read-start pileup already computed for the terminus τ signal is reused — in the
  **same single BAM pass** — to classify each contig's DNA-packaging strategy
  short-read-only: **`cos`** (significant start peak on both strands flanking one
  junction — cohesive ends), **`pac`** (peak on a single strand — directional /
  headful pac-site packaging), **`undetermined`** (no significant terminus), with
  a sequence direct terminal repeat overriding to **`DTR`** (terminally redundant
  / T7-like). Written to a new `{sample}_packaging.tsv` (final class + `read_class`
  + `terminal_repeat` + per-strand τ/position, fully auditable). It is
  **descriptive**: it does **not** feed the noisy-OR confidence, and the
  `rescue_signals.tsv` / `rescue_scored.tsv` tables are byte-identical to before
  (the terminus statistic is refactored to share the pileup pass with no change
  in output). Thresholds and the cohesive-end co-location window are v0 heuristics
  to be calibrated by the planned benchmark. New `packaging_classes`,
  `terminus_and_packaging` and `final_packaging_class` in
  `phageflow/rescue/packaging.py`; added 6 unit tests (all on synthetic SAM).
- **geNomad family recovered for ssDNA / novel genomes (Modules 09, 10, 14).**
  taxmyPHAGE only classifies dsDNA phages with a close ICTV relative, so ssDNA
  families and truly novel genomes were left with no family-level call at all.
  The lenient family geNomad already assigns (Module 05) is now carried through
  `rename_map.tsv` and reused by two downstream modules via a shared reader
  (`quality.read_candidate_genomad_family`):
  - **Module 10 (taxonomy)** backfills the family column from geNomad when
    taxmyPHAGE resolves none (`novel_genus`), recording the provenance in a new
    `family_source` column (`taxmyphage` / `genomad`); the genus/species status
    is unchanged — the geNomad family is informative only.
  - **Module 09 (lifestyle)** classifies **Inoviridae** (ssDNA filamentous) as a
    new **`chronic`** lifecycle — progeny are extruded without lysing the host,
    so the genome is neither lytic nor temperate. The call overrides the PhaStyle
    score (which cannot represent ssDNA chronic phages) and is recorded with a
    `genomad_family` column.
  - **Module 14 (therapeutic)** treats a `chronic` lifestyle as a hard exclusion
    (`FAIL`) for lytic therapy, independent of the temperate toggle.
  Added 6 unit tests.
- **Rescue-confidence score + fragment reconciliation (genome rescue).** The six
  orthogonal rescue signals are integrated per contig with a transparent
  **noisy-OR** (`confidence = 1 - Π(1 - pᵢ)`; literature-informed per-signal
  strengths — DTR 0.85, graph-circular/ITR 0.70, terminus 0.60, GC-skew/coverage
  0.30) into a confidence and a completeness class (`complete`/`high-quality`/
  `partial`/`fragment`), gated so weak supporting signals alone cannot call a
  contig complete; written to `{sample}_rescue_scored.tsv` with rationale
  (`phageflow/rescue/score.py`). Contigs linked by paired-end reads are grouped
  into candidate genomes with **networkx** — connected components resolved to
  `circular`/`linear`/`pair`/`branching` with a support-based confidence,
  Gurobi-free (the optimiser-free counterpart to Phables' graph step); written
  to `{sample}_reconciliation.tsv` (`phageflow/rescue/reconcile.py`). Adds
  **networkx>=3.0** (pure-Python, main environment — no dedicated env) to
  `environment.yml`, `pyproject.toml` and the conda recipe; imported lazily so
  the rest of the subsystem stays importable during upgrades. The per-signal
  strengths and thresholds are priors to be calibrated by the planned
  simulation benchmark. Added 15 unit tests.
- **Read-level rescue signals — packaging termini + paired-end fragment linkage.**
  Module 04 now persists the alignment CoverM already computes
  (`--bam-file-cache-directory`, then sorted + indexed with `samtools` — no
  second mapping; best-effort and non-fatal when `samtools` is absent). On top
  of it, `rescue-signals` adds two read-level signals, still dependency-free
  (SAM streamed through `samtools view` and parsed with the standard library):
  a **PhageTerm-style read-start/terminus pileup** (τ = top start position vs the
  uniform expectation; Garneau et al. 2017) reported per contig as new
  `terminus_tau`/`has_terminus` columns, and **paired-end fragment linkage**
  (read pairs bridging two contigs) written to `{sample}_fragment_links.tsv` as
  raw evidence for fragment reconciliation. New `phageflow/rescue/packaging.py`
  (+ 13 unit tests, all on synthetic SAM); `--bam` option on `rescue-signals`.
- **Genome-rescue signals v0 (`phageflow rescue-signals`)** — the native
  measurement layer of PhageFlow's packaging-aware multi-evidence genome-rescue
  methodology for short-read-only assemblies. For every contig it reports four
  **orthogonal** completeness/circularity signals, all computed in pure Python
  with no new dependency and no dedicated environment (no Gurobi): terminal
  redundancy (DTR/ITR) of the sequence, cumulative GC-skew two-domain coherence,
  assembly-graph circularity parsed from the SPAdes `assembly_graph.gfa`
  (self-loops and simple cycles, Gurobi-free), and coverage uniformity (CV)
  reused from Module 04. New `phageflow/rescue/` package (`termini`, `skew`,
  `gfa`, `signals`) + `phageflow/modules/rescue_signals.py` + `rescue-signals`
  CLI command; writes a per-contig TSV (the paper's Figure-1 table) and a
  summary. The module is read-only with respect to the pipeline — it consumes
  the assembly (03) and coverage (04) outputs and never alters the contig set.
  Added 22 unit tests. Calibrated scoring and fragment reconciliation follow in
  subsequent releases.

### Removed
- **VirSorter2 removed from Module 05 — geNomad is now the sole viral identifier.**
  VS2 required a dedicated conda environment (against the project's single-env
  policy) and, as a confirming-vote-only step, never added or removed contigs
  from the geNomad-defined set — so it did nothing for the pipeline's actual
  objective (high-quality genome *recovery*). `viral_confidence` is now derived
  from the geNomad score tier (main → `high`, rescued → `medium`). Removed the
  `_run_and_parse_virsorter2` / `_parse_virsorter2_scores` / `_apply_consensus`
  code, the `vs2_called`/`vs2_score`/`vs2_group` metadata columns and the
  `n_vs2_*` summary fields, the `VirSorter2Config` dataclass and the
  `virsorter2:` config block.
- **Phold removed from the entire pipeline — Module 07 is now Pharokka-only.**
  Phold's ProstT5 3Di-token inference step segfaults (SIGSEGV) on the current
  bleeding-edge PyTorch/transformers stack (torch 2.12 / transformers 4.57) on
  **both CPU and GPU**, with and without `--finetune`, so Tier 2 contributed
  nothing but crashes. The **Pharokka GBK is now the canonical annotation
  output** consumed by Modules 08/09/11/12, and the single-contig circular plot
  is produced by **`pharokka_plotter.py`** (pyCirclize, PNG) instead of
  `phold plot`; multi-contig plotting (pyGenomeViz) is unchanged. Removed the
  Phold run step, Foldseek-safe contig aliasing, the Tier-2 delta/confidence
  logic, the `phold` database, the `annotate.phold_*` config options, the
  `--phold` download flag and the Phold tool/package provenance entries.
- **Module 08 ACR / defense / toxin-antitoxin are now PHROG-keyword
  approximations** (previously Phold Foldseek structural sub-databases): they are
  derived from Pharokka's PHROG host-takeover category and product keywords and
  reported at LOW confidence. AMR (CARD) and virulence (VFDB) are unaffected
  (Pharokka sequence search) and the biosafety flag is unchanged. This is a
  deliberate sensitivity trade-off to avoid a dedicated environment; the
  dedicated-tool references (AcrFinder, DefenseFinder, NetFlax) are noted in the
  README.

### Fixed
- **`phageflow bench` assembly mode failed with SPAdes exit 64 on simulated
  reads.** SPAdes' BayesHammer error-correction fits a k-mer coverage model that
  rejects the near-uniform histogram of simulated reads ("Invalid kmer coverage
  histogram"), so every assembly aborted and only the handful of genomes that
  slipped through survived — all complete, leaving no negatives (AUROC
  undefined). The benchmark assembler now passes `--only-assembler` (correction
  is unnecessary for the near error-free benchmark reads) and lets SPAdes
  auto-select k (a fixed k=127 exceeds the ~126 bp reads some simulators emit).
  Also fixes the coverage→read-count conversion, which delivered only half the
  requested fold coverage and starved low-coverage assemblies.
- **Pharokka aborted (0 CDS) on genome fragments because `--dnaapler` failed**:
  in single-contig mode Module 07 passed `--dnaapler`, which runs
  `dnaapler phage` to reorient the genome to the terminase large subunit. On a
  candidate that is a *fragment* of a genome (no terminase anchor), dnaapler
  exits non-zero and aborts Pharokka entirely — yielding 0 CDS and cascading to
  empty lifestyle/counter-defense/RBP results (observed on a sample whose phage
  assembled into several fragments: 3 of 5 candidates annotated nothing).
  Reorientation is cosmetic, so Pharokka single-contig now **retries once
  without `--dnaapler`** when the reoriented run fails, preserving the
  annotation. Meta mode (multi-contig) is unchanged (it never used --dnaapler).
  Added tests for the retry, the success-no-retry and meta paths.

### Changed
- **`download-databases --kraken2` now resolves the newest Standard-16 build
  automatically.** The build date was hard-coded (`k2_standard_16_GB_20260226`),
  which goes stale and eventually 404s as the AWS index rotates. It is now
  resolved at download time from the public S3 bucket listing (newest
  `k2_standard_16_GB_YYYYMMDD.tar.gz`), with a pinned fallback
  (`20261022`) used only when the listing cannot be read. README clarifies that
  Standard-16 (capped 16 GB) is recommended because Kraken2 loads the whole
  database into RAM.
- **Output folder structure reorganised into `work/` + `reports/` + `final/`**:
  the heavy intermediate tree (previously `results/`) is now named **`work/`**,
  and `final/` (the curated `phageflow bundle` hand-off) is a top-level sibling
  of `work/` and `reports/` under the `-o` base directory instead of being
  buried inside the intermediates. This also **fixes the double-nesting**
  (`results/results/…`) that occurred when `-o` was pointed at a path already
  ending in `results` — `_load` now normalises `-o …/work`, `-o …/results` and
  `-o …/reports` to their parent so the base is never nested twice. All pipeline
  **logs are consolidated under `reports/logs/<sample>/`** (one `*.log` per
  module, `<candidate>_<module>.log` for per-candidate modules, including the
  Pharokka/Phold/plot logs) instead of being scattered across the per-step
  report folders. The `dirs:` config block accepts a new `work:` key; the legacy
  `results:` key is still honoured. Config exposes `cfg.work_dir`,
  `cfg.final_dir`, `cfg.logs_dir()` and `cfg.log_file()`; the internal
  `cfg.results()` API is unchanged (it now points at `work/`), so module code
  needed no churn. `.gitignore` now ignores `work/` and `final/`.
- **Compact per-candidate console output for multi-candidate samples**: when a
  sample has several annotation-ready candidates, modules 07–14 previously
  printed a full bordered Rich panel *per candidate* — dozens of boxes scrolling
  past in one console. They now print **one concise OK/WARN line per candidate**
  under a single per-module header (e.g. `OK  SAMPLE_002  LYTIC  PhaStyle=…`),
  with the full panels reserved for single-candidate runs and the standalone
  module commands. This is automatic when a sample has >1 candidate; pass
  `phageflow run --full` to force the full panels. Safety warnings are still
  collected and shown, and the per-candidate TSVs / `final/` bundle are
  unchanged — only the console rendering is condensed. Implemented via
  `logger.set_compact` / `log_completion`; added a test module.
- **De-duplicated the five per-candidate CLI commands** (`lifestyle`,
  `taxonomy`, `counterdefense`, `rbp`, `therapeutic`): they had byte-identical
  option blocks and bodies, differing only in the module imported — the kind of
  copy-paste that let `resistance` silently drift to a different flag. They now
  share a `candidate_genome_options` decorator (mirroring the existing
  `common_options`) and a `_dispatch_candidate` helper, so the `--sample-id` /
  `--genome` contract lives in one place. No behavior change; added a
  parametrized test locking the shared contract.

### Added
- **Fragment reconciliation in Module 13 (`compare`)**: short reads cannot
  assemble across repeats longer than the insert size, so one genome can shatter
  into several non-overlapping contigs that each become a distinct "candidate"
  (observed on uce04: a single ~158 kb Ackermannviridae recovered as three
  co-linear fragments summing to 95.8% completeness at ~250×, plus a second
  lower-abundance population at ~22×). `compare` now cross-references CheckV's
  per-contig closest-reference length (`aai_expected_length`) with read depth and
  groups candidates that are (a) mutually dissimilar, (b) mapped to a reference
  of the same length and (c) at a compatible coverage — reporting them as ONE
  fragmented genome with combined completeness instead of N phages, and warning
  that long-read/hybrid sequencing is needed to close it. Writes
  `compare_fragments.tsv` (per-candidate `fragment_group` + combined
  completeness) and a summary panel. Advisory, reuses existing CheckV output (no
  new dependency), never fatal; thresholds overridable via `cfg.compare.*`
  (`frag_len_tol` 0.15, `frag_cov_ratio` 4.0, `frag_complete_max` 90.0). Evidence:
  Nayfach et al. 2021 (*Nat Biotechnol* 39:578), Elek et al. 2023 (*Microb
  Genom* 9:001065), Adler et al. 2022 (*Environ Microbiol* 24:2136). Added a
  test suite covering the compatibility predicate, coverage-tier splitting,
  length-only fallback, redundancy exclusion, file loading and TSV output.
- **`phageflow bundle` — final per-candidate output folder**: a new command
  (also run automatically at the end of `phageflow run`) that gathers each
  candidate's artifacts — scattered across `results/07_annotation/…` and
  `reports/08–14/…` — into one curated folder per phage,
  `final/{sample}/{display_name}__{candidate_id}/`, with `sequence/`,
  `annotation/` (GBK, GFF, proteins, per-CDS predictions), `plots/` (circular
  genome map), `reports/` (the per-candidate summaries), a human-readable
  `REPORT.md` and a machine-readable `candidate.json`. The folder is named after
  the manifest `display_name`, so taxonomy carries into the final layout. By
  default artifacts are hard-linked (symlink fallback) so the bundle adds no
  disk footprint; `--copy` makes a self-contained, portable copy. It reads
  existing outputs only and never fails the pipeline — a skipped module simply
  leaves its files out. Added a test suite covering naming, linking vs copying,
  idempotency, missing-module tolerance and the CLI guard.

### Changed
- **`resistance` (Module 08) now accepts `--genome` like every other
  per-candidate module**: previously it was the lone characterization command
  that required `--candidate-id`, so the natural
  `phageflow resistance --genome .../annotation_ready/phages/<cand>.fasta`
  failed with `Error: No such option: '--genome'`. It now takes `--genome`
  (candidate ID and sample ID derived from the path, as in modules 09–14) and
  keeps `--candidate-id` as a legacy alternative; exactly one of the two is
  required. Added a CLI test covering the help text and the neither/both error
  paths.

### Fixed
- **Module 09 never retried a failed lifestyle prediction (harmonisation)**:
  lifestyle gated its re-run on the summary file merely *existing*, unlike the
  other characterisation modules (10–12) which use `summary_is_final`. So if
  PhaStyle failed (e.g. `accelerate` not yet installed) and no annotation was
  present, the provisional `UNCERTAIN` summary was written and a later plain
  re-run skipped it forever — the result only recovered with `--force`. Module
  09 now records a `status` (`ok` / `no_predictor`) and uses the same
  `summary_is_final` contract, so once PhaStyle is set up (or Module 07 has run)
  a normal re-run recomputes it. `no_predictor` is a retryable status.
- Pipeline ordering harmonised: the "no candidates" skip-marking loop in the
  runner listed `therapeutic` before `compare`, the reverse of the real
  execution order and `_MODULE_ORDER` (compare = Module 13, therapeutic = 14);
  reordered for consistency (cosmetic — it only marks skipped status).
- **dbAPIS download served an HTML page, breaking Module 11**: the hard-coded
  `https://bcb.unl.edu/dbAPIS/downloads/dbAPIS.hmm` location now returns an HTML
  page, which was saved verbatim as a 30 KB `dbAPIS.hmm`; `hmmsearch` then
  aborted with `Format tag is '<!DOCTYPE': unrecognized` on every counter-defense
  run. `download-databases --dbapis` now pulls the versioned GitHub archive
  (`azureycy/dbAPIS/.../data_download/dbAPIS.hmm.zip`), checks the ZIP magic,
  extracts it (safely), verifies the extracted profile starts with the `HMMER`
  tag, and also fetches the family metadata TSV for richer reporting — so a bad
  download fails the dbAPIS step cleanly (and is reported in the summary) instead
  of writing a broken path that only surfaces at Module 11 run time. Added a CLI
  test for the HTML-response case.
- **Module 10 reported a new species as an assigned one**: when taxmyPHAGE places
  a genome in a *known genus* but it is a *new species*, it writes the Species
  column as `"<Genus> new_name"` (classify.py `current_genus_new_species`) — a
  novelty placeholder, not an ICTV species name. PhageFlow reported it verbatim
  (`Species: Taipeivirus new_name`) with status `ok`, so a novel species looked
  fully classified and the "possible novel phage" caution never fired. The
  `<Genus> new_name` / `new_name` species placeholder is now cleared and the
  status is `novel_species` (genus known, species new). Observed on `uce01_001`
  (genus *Taipeivirus*). Added a regression test on the real summary format.
- **`download-databases` is now resilient (one failure no longer aborts `--all`)**:
  every database was downloaded in a single flat sequence where any failure — a
  dead mirror, a transient network error, a missing helper tool — raised and
  aborted the whole command, discarding the paths of every database already
  downloaded (the config was only written at the very end). A `--all` run could
  therefore lose tens of GB of successful downloads to one bad step, and write no
  config. Each database now runs in its own guard: failures are collected and
  reported in a closing summary (with a retry hint), the run continues, and the
  config is written from whatever succeeded — so re-running only needs to fetch
  what is still missing. Added `accelerate` detection to the PhaStyle setup path
  and CLI-level tests for the partial-failure and no-selection cases.
- **PhaStyle (Module 09) needs `accelerate` — now checked and documented**: on a
  fresh install PhaStyle got through tokenization and then crashed at
  `TrainingArguments` with `ImportError: … requires accelerate>=0.26.0` (exit 1),
  because transformers builds training args through `accelerate` on a PyTorch
  backend and `pip install --no-deps prokbert` does not pull it. Module 09 now
  checks for `accelerate` up front (status `missing_accelerate`, degrading to
  integrase-only with a clear hint) instead of failing mid-run; `accelerate
  >=0.26.0` is added to `environment.yml`, the conda recipe and the README
  Module 09 setup, and `download-databases --phastyle` warns when it is absent.

### Removed
- **PhaBOX2 / PhaTYP removed entirely (Module 09)**: the PhaBOX2 integration for
  lifestyle prediction is gone — dropped the `phabox2 contig` subprocess call,
  the `lifestyle.phatyp` / `lifestyle.phatyp_db` config keys, the `--phabox2`
  download flag, the `phabox2` provenance probe and the `$PHAGEFLOW_DB`
  `phabox_db_v2_2/` fallback. Rationale: PhaBOX2's bundled dependencies are
  mutually incompatible with the rest of the environment — its Diamond database
  needs an older Diamond, and its transformers/datasets/Keras pins conflict with
  Phold (transformers ≥4.34) and taxmyPHAGE (numpy <2), so no single environment
  could run PhaBOX2, Phold and taxmyPHAGE together without breaking one of them.

### Added
- **PhaStyle replaces PhaBOX2/PhaTYP for lifestyle (Module 09)**: lifestyle is
  now predicted with **PhaStyle** (Ligeti et al. 2024, *Front Microbiol*
  14:1331233), a fine-tuned **ProkBERT** genomic language model that handles both
  complete and fragmented contigs and runs as a plain Python subprocess — no
  Diamond DB, no conflicting pins. The call is combined with integrase evidence
  from the Pharokka/Phold "integration and excision" annotations into a single
  consensus (temperate when an integrase is present or a high-confidence
  temperate call; lytic on a high-confidence lytic call; otherwise uncertain).
  New config: `lifestyle.phastyle`, `phastyle_path`, `phastyle_model`,
  `phastyle_batch_size`, `min_confidence` (0.7). Needs `prokbert==0.0.48` and
  `transformers >=4.56,<5` (installed with `pip install --no-deps`); auto-skips
  to integrase-only evidence when either is missing. The subprocess runs with
  `USE_TF=0 USE_TORCH=1` so a TensorFlow/Keras-3 install in the same environment
  does not break the transformers import. Model note: PhaStyle is CC BY-NC-ND 4.0
  (academic use).

### Fixed
- **Module 09/11/12 found no predicted proteins (silent, wrong results)**:
  modules 11 (counterdefense) and 12 (rbp) looked for the amino-acid FASTA at
  `pharokka/<candidate>.faa`, a name Pharokka only writes in *protein* mode. In
  the genome mode PhageFlow runs, the FASTA is named after the gene caller
  (`phanotate.faa`, or `prodigal-gv.faa` in meta mode), so both modules silently
  found nothing and reported an empty arsenal / no RBPs for every candidate. Added
  the shared `tools.find_annotation_proteins` (tries the real gene-caller names,
  falls back to Phold's `<prefix>_aa.fasta`) and routed both modules through it.
- **missing-prerequisite summaries were never retried**: a module that recorded a
  missing tool / unconfigured DB / un-run upstream / error wrote a summary file,
  and the "skip if the summary exists" check then meant a plain re-run kept
  reporting the old failure even after the user installed the tool or downloaded
  the database — only `--force` recovered. Added `tsv.summary_is_final` /
  `RETRYABLE_STATUSES`: such summaries are recomputed automatically while a real
  result stays cached (Modules 10, 11, 12).
- **Module 10 (taxonomy) — taxmyPHAGE integration**, verified against the
  taxmyPHAGE 0.3.x source:
  - `--force` re-runs produced no classification: taxmyPHAGE skips any genome
    whose `Results_per_genome/<id>` exists and then writes an empty summary, so
    `-f` is now always passed (PhageFlow's own check decides whether to re-run)
    and a stale `Summary_taxonomy.tsv` is removed first.
  - a non-zero exit was reported as "unclassified"; it is now `error`, because
    taxmyPHAGE reports "no close ICTV relative" *inside* a normal summary, so a
    crash is a real failure, not a biological call.
  - the full lineage (`Full_taxonomy` column) was never parsed (the code looked
    for "full classification"); placeholder ranks (`Unknown`, `Not Defined Yet`,
    `New_genus`, `New_species`) were reported as real taxa — they now map to ""
    with novelty carried by `status` (`ok` / `novel_species` / `novel_genus`).
  - a fragmented candidate is classified per record; the longest record's row is
    now used instead of the first.
- **Module 14 (therapeutic) gave a stale verdict and a false novelty caution**:
  it cached its own summary, so the verdict went stale after any upstream module
  was re-run — the cache is dropped (the scorecard is a cheap re-synthesis). A
  blank genus from a *failed or absent* taxonomy was reported as "review
  (possible novel phage)"; a failed/missing taxonomy aggregate is now "unknown"
  (no novelty claim), and placeholder genera in older aggregates are normalised
  via `taxonomy.clean_rank`. The manifest reads taxmyPHAGE ranks through the same
  helper, so a candidate is never named "New_genus sp. …".
- **Module 13 (compare) representative pick**: ties used only the FASTA-header
  `length` tag, which bin-rescue candidates lack; the real summed sequence length
  is now used. Fixed two stale "Module 09" references to taxonomy (now Module 10).
- **log ordering**: `tools.run_silent` / `run_cmd` now flush the `$ cmd` header
  before the subprocess writes, so module logs no longer show the command *after*
  its own output.

### Dependencies
- Pinned `numpy >=1.24,<2` (taxmyPHAGE requires numpy 1.x) and added
  `transformers >=4.56,<5` across `environment.yml`, `pyproject.toml` and the
  conda recipe. Added the previously missing `mmseqs2 =15.6f452` (needed by
  Pharokka), `taxmyphage >=0.3` and `hmmer >=3.3` to `conda-recipe/meta.yaml`,
  plus import smoke-tests for the characterisation modules.

### Fixed (bibliographic)
- **citation depuration (bibliographic)**: corrected inaccurate references found
  during a reference audit; documentation-only, no behaviour change.
  - `taxonomy.py`: taxmyPHAGE citation had a placeholder volume (`PHAGE 6:xxx`)
    → `Millard et al. 2025, PHAGE 6:5` (doi:10.1089/phage.2024.0050).
  - `resistance.py` / README: anti-CRISPR references cited `Pawluk et al. 2016,
    Science 351:aad8405`, which is not a real locator → unified to the correct
    `Pawluk et al. 2016, Cell 167:1829`.
  - `assembly.py` / `host_removal.py` / `quality.py` / README: `Antipov et al.
    2016, Bioinformatics 32:i60 — plasmidSPAdes` was both mis-paginated
    (plasmidSPAdes is *Bioinformatics* 32(22):3380) **and** mis-attributed — the
    pipeline runs standard/meta SPAdes, not plasmidSPAdes. Replaced with the
    SPAdes citation (`Bankevich et al. 2012, J Comput Biol 19:455`); removed the
    irrelevant tool cite from the circular-rotation dereplication docstring and
    the redundant plasmidSPAdes entry from the README bibliography.
  - `rbp.py` / README: `Boeckaerts et al. 2022, Sci Rep 12:1676` does not exist
    (Sci Rep is vol. 11, 2021) → the host-specificity claim is `Boeckaerts et al.
    2021, Sci Rep 11:1467`.
  - README references: added the previously missing taxMyPhage (Millard 2025) and
    Boeckaerts 2021 entries for the tools cited inline.
- **genetic-code documentation (bibliographic)**: comments and log messages
  described genetic code 15 as "TGA=Trp". NCBI translation table 15 reassigns
  **TAG→Gln**; TGA→Trp is table 4. Both codes occur in CrAss-like phages
  (Yutin et al. 2021, *Nat Commun* 12:1044; code 15 experimentally validated by
  Peters et al. 2022). Corrected across `viral_id.py` and `annotate.py`. The
  pipeline already propagated geNomad's per-contig prediction, so only the
  documentation/log wording changed — no behaviour change.

### Performance
- `annotate._count_noncds_gbk`: replaced four full-text `re.findall(...,
  MULTILINE)` scans + a whole-file `read_text()` with a single streaming pass
  that matches the first whitespace-delimited token of each indented line.
  Same counts, one pass instead of four, and no longer loads the whole GenBank
  file into memory. Added a direct regression test. (The compute-bound stages —
  geNomad, CheckV, SPAdes, Pharokka/Phold and the all-vs-all `blastn` — were
  already threaded via `--threads`/`-num_threads`, so this is the main
  remaining Python-level hot spot.)

### Removed
- **annotate — Phynteny (Tier 3) removed completely**: the synteny-based third
  tier is dropped from the annotation cascade, which is now a two-tier
  Pharokka → Phold pipeline. Removed `_run_phynteny`/`_parse_phynteny`, the
  `annotate.phynteny` / `annotate.phynteny_model` config options, the
  `t3_phynteny_category` delta-report column, the `tier3_upgraded` /
  `tier3_delta_source` summary columns and `improved_at_tier = 3`, the
  `phynteny` provenance probe, and the associated tests. Rationale: the Tier-3
  upgrade rate was marginal and the extra dependency/model added install
  friction without materially improving annotation on the target genomes.
- Dead code: unused `Config.logs()` method and the unused `warnings` parameter /
  `active_warnings` list in `counterdefense._print_panel` (the module emits no
  panel warnings). No functional change.

### Changed
- **console verbosity control**: new global `-q/--quiet` and `--verbose` flags.
  NORMAL (default) shows step rules, INFO, OK, WARN, ERROR; QUIET shows only
  warnings/errors; VERBOSE adds per-item detail. Repetitive per-item lines (e.g.
  one line per resistance/ACR hit) now go through `log_detail` and are hidden at
  NORMAL — the Rich summary panels still list them — so the console no longer
  saturates on candidates with many hits. Warnings and errors always print.
- **short custom sample IDs**: `run --sample-id uce01` sets a short, meaningful
  sample prefix (single-sample runs) instead of the long FASTQ-derived name
  (`1_S1_L001`), keeping console output and file paths compact.
- **stable, taxonomy-free candidate IDs (breaking)**: candidate identifiers are
  now the short `{sample}_{NNN}` (e.g. `uce01_001`; drafts stay
  `{sample}_draft_{NNN}`) and no longer carry the geNomad family
  (`Ackermannviridae_candidate_001`). The ID is the
  primary key used as the directory/file stem across every module, so decoupling
  it from the provisional geNomad classification means it never becomes
  misleading if the family is revised and it stays constant across
  `--from-module` resumes. The geNomad family still drives the biological
  co-binning in Module 06 and is preserved as a `genomad_family` column in
  `rename_map.tsv`. **Migration**: results produced before this change keep their
  old names; re-run from `quality` (`--from-module quality --force`) to adopt the
  new scheme, or keep the old results as-is.

### Added
- **run-level candidates manifest (`reports/candidates_manifest.tsv`)**: a new
  final synthesis step joins each candidate's stable ID with its geNomad family
  (Module 05/06), authoritative taxmyPHAGE genus/species (Module 10), lifestyle
  (Module 09) and therapeutic verdict (Module 14). The candidate's name
  **evolves and is tracked**: a `provisional_name` from geNomad alone
  (`Ackermannviridae phage …`) and a final `display_name` upgraded to the
  taxmyPHAGE rank when available (`Taipeivirus sp. …`), with `name_source`
  (taxmyphage_genus > taxmyphage_family > genomad_family > unclassified) and a
  `name_changed` flag. Read-only and never fatal — columns for skipped/absent
  modules are left blank.
  For samples that recover **several phages**, the manifest also carries a
  content fingerprint (`genome_sha1`) giving each phage a stable identity
  independent of the `_NNN` ordering or how many candidates share the sample,
  and folds in the Module 13 clustering (`species_cluster`, `is_representative`,
  `n_redundant_with`) so distinct vs redundant phages are obvious at a glance
  (one representative per species for cocktail design).
- **`phageflow manifest` command**: (re)builds the manifest from existing module
  reports for one sample (`--sample-id`) or all samples. Convenient when testing
  modules individually — refresh the manifest after any module without re-running
  the whole pipeline.
- **optional databases wired into `download-databases`**: the setup command now
  fetches the **taxmyPHAGE** ICTV database (Module 10, `--taxmyphage`), the
  **dbAPIS** anti-defense HMM profiles (Module 11, `--dbapis`) and sets up
  **PhaStyle** for lifestyle (Module 09, `--phastyle`: clones the repo and
  snapshots the ProkBERT model), writing each into its own config section
  (`taxonomy.db`, `counterdefense.db`, `lifestyle.phastyle_path` /
  `lifestyle.phastyle_model`). `--all` now covers taxmyPHAGE, dbAPIS and
  PhaStyle. The databases also resolve from `$PHAGEFLOW_DB` (sub-dirs
  `taxmyphage_db/`, `dbapis/dbAPIS.hmm`, `PhaStyle/`) when a config file does not
  set them, so a bioconda install configured only with `$PHAGEFLOW_DB` finds
  every database. Explicit config paths still win.
- **consensus viral identification (Module 05, optional)**: geNomad calls can now
  be cross-checked against **VirSorter2** (Guo et al. 2021, *Microbiome* 9:37), an
  orthogonal random-forest classifier, to assign a per-contig `viral_confidence`
  (high / medium / low; `genomad_only` when VirSorter2 is not run). geNomad still
  defines the viral set — VirSorter2 is a confirming vote that never adds or
  removes contigs — so the step reduces false positives without destabilising
  downstream naming. Off by default (`virsorter2.enabled: false`) and
  auto-skipped when the `virsorter` tool or its database are absent, so stock
  installs are unaffected. Adds `viral_confidence`, `vs2_called`, `vs2_score`,
  `vs2_group` to the per-contig metadata and per-tier counts (+ `n_vs2_only`) to
  the run summary. Configured under the new `virsorter2:` section.
- **inter-candidate comparative genomics (Module 13)**: new `phageflow compare`
  command and final, run-level pipeline stage for PhageFlow's multi-phage
  recovery use-case. Computes a **VIRIDIC-style intergenomic-similarity matrix**
  between a sample's own candidates with `blastn` (alignment fraction × ANI over
  de-overlapped aligned regions; Moraru et al. 2020) and clusters them by single
  linkage at the ICTV species (95%) and genus (70%) thresholds, flagging a
  representative per species group so **cocktail design uses one phage per group**
  instead of near-duplicates. Reuses the `blastn` already required by Module 06
  (no new dependency); auto-skipped with fewer than two candidates or without
  BLAST+. `--from-module compare` and the status tracker include it. Outputs
  `reports/13_compare/{sample}/compare_{clusters,similarity_matrix}.tsv` and a
  run-level `compare_summary.tsv`.
- **receptor-binding proteins & depolymerases (Module 12)**: new `phageflow rbp`
  command and pipeline stage that classifies the candidate's annotated proteins
  into **RBPs** (tail fibres/spikes, baseplate — strain-level host specificity;
  Boeckaerts et al. 2022) and **depolymerases** (capsule/biofilm-degrading
  tailspike enzymes — a therapeutic trait against encapsulated pathogens such as
  *Klebsiella*). Reuses the structure-informed Phold annotations (falling back to
  Pharokka) with function-signature rules, so it needs **no new heavy
  dependency** and always runs once a genome is annotated; depolymerase calls
  require an unambiguous enzymatic signature (or a weak term in a tail/structural
  context) to keep precision high. An optional PhageRBPdetect-style HMM set
  (`rbp.hmm_db`) adds profile RBP evidence via `hmmsearch`. Runs after
  `counterdefense`; `--from-module rbp` and the status tracker include it.
  Outputs `reports/12_rbp/rbp_aggregate.tsv`, and `has_depolymerase` is surfaced
  as a positive note in the therapeutic scorecard.
- **counter-defense arsenal (Module 11)**: new `phageflow counterdefense` command
  and pipeline stage predicting the phage's **anti-defense** arsenal — the proteins
  it uses to neutralise host anti-phage systems (restriction-modification,
  CRISPR-Cas, BREX, CBASS, Pycsar, Thoeris …), a direct predictor of host range.
  Searches the candidate's Pharokka proteins against the **dbAPIS** families
  (Yan et al. 2024, *Nucleic Acids Res* 52:D419) with HMMER (`hmmsearch`) and
  reports the families present and the host systems they antagonise. Complements
  the host-facing `resistance` screen (07) with the phage's offensive capability.
  Optional and auto-skipped when `hmmsearch` or the dbAPIS database is absent;
  never fatal. Runs after `taxonomy`; `--from-module counterdefense` and the
  status tracker include it. Outputs `reports/11_counterdefense/counterdefense_aggregate.tsv`,
  and the arsenal size is surfaced as a positive note in the therapeutic scorecard.
- **therapeutic suitability scorecard (Module 14)**: new `phageflow therapeutic`
  command and final pipeline stage that synthesises the signals already computed
  (lifestyle, resistance, quality/CheckV completeness, taxonomy) into a single
  auditable **PASS / REVIEW / FAIL** verdict per candidate, with the reasons for
  every flag. Encodes the standard genome-based exclusion criteria for phage-
  therapy candidates — strictly lytic, no AMR genes, no virulence factors, and a
  complete, placeable genome. Adds **no new external tools or databases** (reads
  the run-level aggregates and the candidate FASTA header), so it always runs.
  Thresholds configurable under `therapeutic:` (`min_completeness`,
  `temperate_fails`, `amr_fails`, `virulence_fails`). Runs last (after `rbp`);
  `--from-module therapeutic` and the status tracker include it. Outputs
  `reports/14_therapeutic/therapeutic_aggregate.tsv`.
- **taxonomy (Module 10)**: new `phageflow taxonomy` command and pipeline stage
  assigning each dsDNA candidate to ICTV **genus/species** with taxmyPHAGE
  (Millard et al. 2025) — complementing geNomad's lenient family-level call. Runs
  after `lifestyle`; `--from-module taxonomy` and the status tracker include it.
  Optional and auto-skipped when `taxmyphage`/its database are absent; ssDNA and
  no-relative genomes report unclassified (never fatal). Outputs
  `reports/10_taxonomy/taxonomy_aggregate.tsv`.
- **lifestyle (Module 09)**: new `phageflow lifestyle` command and pipeline stage
  predicting lytic vs temperate lifestyle per candidate — a phage-therapy biosafety
  criterion. Combines PhaTYP/PhaBOX2 (Shang et al. 2023) and Pharokka integrase
  annotations into a consensus call with `temperate_flag`. Runs after
  `resistance`; `--from-module lifestyle`
  and the per-sample status tracker include it. Outputs
  `reports/09_lifestyle/lifestyle_aggregate.tsv`.
- **provenance**: `phageflow run` now writes `reports/provenance.tsv` recording
  PhageFlow / Python / platform, the version of every external tool, and the
  reference-database paths and versions, for reproducible reporting
  (Roux et al. 2019 MIUViG). New `phageflow provenance` command regenerates it
  on demand.
- **security**: NCBI `datasets` ZIP archives are now extracted through
  `safe_extract_zip()`, which rejects members with path-traversal (`../`) or
  absolute paths before writing (parity with the Kraken2 tarball `filter="data"`).

### Removed
- Dead code: `logger.log_header()`, `logger.setup_file_log()` (an unused stub),
  and the unused `version_flag` parameter of `tools.check_tool()`.
  `tools.get_tool_version()` is now used (powers the provenance report) and
  distinguishes "not found" from "unknown".

### Fixed
- **MMseqs2 ↔ Pharokka incompatibility (annotation produced 0 CDS)**: the conda
  environment left MMseqs2 unpinned, so fresh installs pulled MMseqs2 20.x, whose
  `release.<hash>` version string Pharokka's dependency checker cannot parse — it
  aborted with an `UnboundLocalError` before annotating, yielding 0 CDS and
  cascading into empty resistance / RBP / lifestyle results while the pipeline
  still reported success. Pinned `mmseqs2=15.6f452` in `environment.yml` (a
  version Pharokka ≥1.9 parses) and renumbered the `environment.yml` module
  comments to the final 01–14 scheme.
- **therapeutic taxonomy gate (false "unclassified")**: Module 14 compared the
  taxonomy status against `"classified"`, a value the taxonomy module never
  writes (it emits `ok` / `missing_*` / `error`). A candidate validly placed to
  family but without a genus was flagged "taxonomically unclassified" and
  downgraded PASS → REVIEW. The gate now checks `status == "ok"`.
- **VirSorter2 consensus vs geNomad proviruses**: `_apply_consensus` and the
  `n_vs2_only` tally keyed off the exact geNomad `seq_name`, so (with provirus
  detection enabled) integrated proviruses named `<contig>|provirus_x_y` never
  matched VirSorter2's whole-contig score — they were denied confirmation and
  miscounted as VS2-only. Proviruses are now matched to their parent contig's
  VirSorter2 score. Default runs (`disable_find_proviruses: true`) are unaffected.
- **quality → annotate (CrAss-like genetic code)**: annotation-ready candidate
  FASTA headers written by `quality` were missing the `[genetic_code=N]` tag that
  `annotate` reads to set Pharokka `--coding_table`. CrAss-like phages (code 15,
  TGA=Trp) therefore silently fell back to code 11 and were mis-annotated. The tag
  is now written for single-contig candidates and bin-rescue members, so the
  genetic code detected in Module 05 actually reaches Pharokka.
- **coverage (breadth never computed)**: the module documented a per-contig
  breadth metric and a `min_breadth` threshold, but breadth was never calculated
  and `n_low_breadth` was always 0. Contig lengths are now read from the FASTA,
  breadth = covered_bases / length is computed, and contigs below 80% breadth are
  counted and warned about.
- **annotate / resistance**: outputs are now scoped by sample
  (`results/07_annotation/{sample}/{candidate}/`, same for `08_resistance`).
  Candidate IDs are numbered per sample, so in multi-sample runs
  `X_candidate_001` of the second sample overwrote — or, because of the
  skip-if-exists logic, silently reused — the first sample's annotation.
  Aggregate TSVs are keyed by (sample, candidate). `resistance` still reads
  the old layout.
- **viral-id**: geNomad is run with `--min-score = min(min_score, rescue_min_score)`.
  Previously geNomad dropped every contig below 0.7, so the 0.4–0.7 rescue tier
  could never contain anything.
- **viral-id**: genetic-code fallback from `virus_genes.tsv` read a non-existent
  column and split contig names on `|`, so it never matched.
- **coverage**: CoverM "Trimmed Mean" column was parsed as "Mean" (suffix match),
  so mean coverage was actually the trimmed mean and trimmed mean was always 0.
- **qc**: `est_coverage_50kb` in `qc_summary.tsv` was always empty (wrong key).
- **host-removal**: shell pipelines (bwa-mem2 | samtools …, read merging) now
  run with `bash -o pipefail` and quoted paths. A crash of bwa-mem2/seqtk was
  previously ignored and left truncated FASTQs that the next run skipped as done;
  paths with spaces broke the commands.
- **host-removal**: Kraken2 failures are no longer ignored (`check=False` removed).
- **host-removal**: Level B post-filter downloads reference genomes only for
  species-rank taxa (it used every taxon under Bacteria, e.g. whole phyla);
  Level A reports contaminants at genus rank using Kraken2 rank codes.
- **host-removal**: a missing Kraken2 DB raised `SystemExit`, which aborted the
  whole multi-sample `run` instead of failing one sample.
- **quality**: read-recruitment pipeline also uses `pipefail`; file handle leak fixed.
- **cli**: R2 discovery replaced *every* "R1" in the filename, so SRA
  accessions such as `SRR1234_R1` looked for `SRR2234_R2`. Only the mate token
  is replaced now.
- **cli**: removed `safety` and `report` commands, which imported modules that
  do not exist; `--from-module` choices now match the runner
  (`coverage` and `resistance` added, `safety`/`report` removed — they silently
  restarted the pipeline from `qc`).
- **cli**: `-o` is optional with `--project` (the documented
  `phageflow run --project DIR` failed with "missing option -o").
- **config**: `PHAGEFLOW_DB` was always overridden by the bundled config's
  relative database paths, so it never took effect; precedence now follows the
  README. Empty/`null` YAML sections no longer crash. Relative paths are resolved
  from the project root consistently (also for `kraken2`). CheckV version
  directory under `PHAGEFLOW_DB` is auto-detected.
- **download-databases**: Kraken2 tarball extracted with `filter="data"` (PEP 706).
- **assembly**: singletons are also given to MEGAHIT (`-r`), as documented;
  MEGAHIT honours `assembly.min_length`; progress labels no longer claim
  `--isolate`/`--no-mercy` modes that are not used.
- **release workflow**: the YAML was invalid (unindented code fences inside the
  release body), so the workflow could never run.

### Changed / performance
- **final module numbering (01–14) — pipeline reordered**. `coverage` is promoted
  from the `03b` sub-step to a full stage (**04**), shifting viral-id→05,
  quality→06, annotate→07, resistance→08, lifestyle→09, taxonomy→10,
  counterdefense→11, rbp→12. `compare` stays **13**, and the therapeutic
  scorecard becomes the **final** stage (**14**), so the decision layer runs
  *after* comparative genomics and can use its representative-per-cluster output.
  This renames `results/NN_*` and `reports/NN_*` directories and the
  `--from-module` values accordingly; CLI command names are unchanged. Done as
  part of finalising the module set before release.
- **leaner required-tool set — heavy/optional tools no longer block a run**.
  Module 01 (QC) now hard-requires only `fastp`; FastQC and MultiQC produce
  supplementary reports and are skipped with a warning when absent. Module 03
  (assembly) now hard-requires only MEGAHIT + `cd-hit-est`; SPAdes is used as
  the second assembler when installed and otherwise the run proceeds with
  MEGAHIT alone (the union/dereplication step already supports a single
  assembler). Behaviour is unchanged when all tools are present. This lets a
  minimal install run the backbone without pulling SPAdes or the QC reporters.
- **lifestyle (Module 09): BACPHLIP removed entirely; PhaTYP is the sole
  predictor.** BACPHLIP's pinned scikit-learn 0.23.1 (Python 3.6–3.8) cannot be
  installed into the Python 3.11 environment without breaking it, and isolating
  it in a dedicated env was not wanted. Dropped `_run_bacphlip`/`_parse_bacphlip`,
  the `lifestyle.bacphlip` config option, the `bacphlip` provenance probe, the
  `bacphlip_call`/`bacphlip_prob` summary columns, and the associated test.
  PhaTYP (PhaBOX2) is now installed into the main environment from bioconda
  (`conda install -c conda-forge -c bioconda phabox` + DB, `lifestyle.phatyp_db`;
  PhaBOX2 is not on PyPI) and reuses the PyTorch stack already present for Phold. Module 09 still falls back to the Pharokka integrase marker
  when PhaTYP is unavailable.
- **internal: shared TSV + helper layer (no behaviour change)**. The per-candidate
  summary writer and the keyed aggregate read-modify-write that each of the seven
  per-candidate modules (resistance, lifestyle, taxonomy, counterdefense, rbp,
  therapeutic) and the run-level `compare` module had re-implemented are now a
  single pair of helpers in `phageflow/utils/tsv.py` (`write_row_tsv`,
  `upsert_aggregate`). FASTA `[key=value]` header parsing (`fasta_header_tags`),
  HMM database resolution (`resolve_hmm`) and sequence counting (`count_fasta`)
  are consolidated in `phageflow/utils/tools.py`; the duplicate copies in the
  modules were removed. Outputs are byte-for-byte identical.
- **viral-id / coverage**: the assembly contigs FASTA was scanned twice per run
  (once for a log line, once for a metric). Each module now scans it once and
  reuses the result — `viral-id` passes the input count into result processing,
  and `coverage` builds the contig-length map a single time for both the count
  log and breadth. Removes a redundant full-file pass on large assemblies.

### Changed / workflow
- `phageflow run` writes `reports/pipeline_status.tsv` (running / completed /
  failed / skipped per sample and module); `phageflow status` accepts `-o`/`--reports-dir`.
- `phageflow run` exits non-zero when any sample fails; duplicate sample IDs are
  rejected up front; resuming with `--from-module` checks that required inputs exist.
- QC uses the fastp JSON as completion marker and deletes partial outputs on failure.
- New pytest suite (`tests/`) and ruff config; CI runs lint, YAML validation,
  tests on Python 3.10–3.12, all CLI `--help` pages and a wheel build.
- Release workflow verifies that the tag matches `__init__.py`, `pyproject.toml`
  and the conda recipe, and retries the tarball download instead of a fixed sleep.
- `environment.yml` minimum versions aligned with `conda-recipe/meta.yaml`.

## [1.0.0] - 2026-06-01

First production release. Complete 7-module pipeline validated end-to-end on
purified phage, virome, and metagenome datasets, including a multi-phage
recovery (4 distinct genomes from a single K. pneumoniae sample) on an HPC cluster.

### Pipeline
- **01 qc**: fastp + FastQC + MultiQC, read-length auto-detection (PE150/250/300)
- **02 host-removal**: bwa-mem2, Kraken2, and pass-through modes
- **03 assembly**: SPAdes + MEGAHIT + cd-hit-est, k-mer range by read length
- **03b coverage**: CoverM per-contig profiling
- **04 viral-id**: geNomad with 3 kb rescue tier, CrAss-like genetic-code detection
- **05 quality**: CheckV tiers, blastn/minimap2 dereplication, circular-rotation detection
- **06 annotate**: Pharokka + Phold two-tier cascade (--hyps strategy)
- **07 resistance**: dual-evidence AMR/VFDB + ACR + DefenseFinder + NetFlax
- **runner**: full pipeline with --from-module resume and per-sample error handling

### Infrastructure
- `phageflow download-databases`: one-command setup for CheckV, geNomad, Pharokka,
  Phold (incl. GPU structure DB), and Kraken2 standard-16GB; writes user config
- Config hierarchy: CLI > project > ~/.config/phageflow/ > bundled; `PHAGEFLOW_DB` env var
- Available on Bioconda: `conda install -c bioconda phageflow`

### Robustness fixes since initial bioconda submission
- CLI now loads user config from ~/.config/phageflow/config.yaml
- geNomad nested database path (genomad_db/genomad_db) resolved automatically
- Phold GPU database built during download-databases
- Phold auto-retries on CPU when Foldseek GPU search fails (no-GPU clusters)
- Phold falls back to Pharokka GBK for tiny/divergent genomes with no structural hits
