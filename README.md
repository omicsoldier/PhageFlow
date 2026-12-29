<div align="center">

# 🧬 PhageFlow

### Modular bacteriophage genomics pipeline
#### Complete & high-quality viral genome recovery from Illumina paired-end sequencing

[![Python](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Version](https://img.shields.io/badge/version-1.0.0-green.svg)](CHANGELOG.md)
[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg)](https://anaconda.org/bioconda/phageflow)
[![Platform](https://img.shields.io/badge/platform-linux-lightgrey.svg)](#requirements)

*From raw reads to annotated, biosafety-screened phage genomes — in eight composable steps.*

</div>

---

## 🔬 Pipeline at a glance

| # | Step | Command | Key tools |
|:-:|------|---------|-----------|
| 01 | Quality control | `qc` | fastp (FastQC · MultiQC optional) |
| 02 | Host removal | `host-removal` | bwa-mem2 / Kraken2 |
| 03 | Assembly | `assembly` | SPAdes · MEGAHIT · cd-hit-est |
| 04 | Coverage profiling | `coverage` | CoverM |
| RS | Genome-rescue signals | `rescue` *(default; `rescue-signals` standalone)* | native (DTR/ITR · GC-skew · graph · CV · packaging · PE linkage) |
| 05 | Viral identification | `viral-id` | geNomad |
| 06 | Quality & selection | `quality` | CheckV |
| 07 | Annotation | `annotate` | Pharokka (PHROGs) |
| 08 | Resistance & biosafety | `resistance` | CARD · VFDB · PHROG (ACR/defense/TA) |
| 09 | Lifestyle prediction | `lifestyle` | PhaStyle (ProkBERT) · integrase marker |
| 10 | ICTV taxonomy | `taxonomy` | taxmyPHAGE |
| 11 | Counter-defense arsenal | `counterdefense` | dbAPIS · HMMER |
| 12 | RBP & depolymerases | `rbp` | Pharokka signatures (+ optional HMMs) |
| 13 | Comparative genomics | `compare` | blastn (VIRIDIC-style, no new tools) |
| 15 | Host prediction | `host-prediction` | SpacePHARER CRISPR spacers (optional, self-skips) |
| 14 | Genome synthesis | `therapeutic` | recovery class + feature report (final, no new tools) |
| ⬇ | Final output bundle | `bundle` | one curated folder per phage (no new tools) |

> Run end-to-end with `phageflow run`, or invoke any step on its own. Each step is
> independently re-runnable (`--force`) and resumable (`--from-module`). A full
> `run` ends by writing `final/{sample}/` — candidates grouped by quality tier in
> `{candidate_id}-{taxon}/` folders (sequence, annotation, plots, reports), plus a
> `00_SUMMARY/` and `reconciled_genomes/`; regenerate it any time with
> `phageflow bundle --sample-id <sample> -o <out>`.

---

## Authors

| Name | Affiliation |
|------|-------------|
| Fausto Cabezas-Mera | Universidad Tecnológica Metropolitana, Santiago, Chile |
| Estefania Tisalema-Guanopatin | Universidad Tecnológica Metropolitana, Santiago, Chile |
| Dayra Valle | Universidad Internacional SEK, Quito, Ecuador |
| Antonella Nole | Universidad Internacional SEK, Quito, Ecuador |
| Katty Coral Carrillo | Universidad Internacional SEK, Quito, Ecuador |

---

## Table of Contents

1. [Pipeline at a glance](#-pipeline-at-a-glance)
2. [Overview](#overview)
3. [Pipeline Architecture](#pipeline-architecture)
4. [Requirements](#requirements)
5. [Installation](#installation)
6. [Database Setup](#database-setup)
7. [Quick Start](#quick-start)
8. [Module Reference](#module-reference)
9. [Configuration Reference](#configuration-reference)
10. [Output Structure](#output-structure)
11. [CLI Reference](#cli-reference)
12. [Scientific Basis](#scientific-basis)
13. [References](#references)
14. [License](#license)

---

## Overview

PhageFlow recovers complete and high-quality (HQ) phage genomes from Illumina paired-end sequencing. It supports **purified phage preparations**, **mixed virome samples**, and **environmental metagenomes**. No prior knowledge of sample composition is required — PhageFlow makes no assumptions about the non-host fraction until viral identification (Module 05).

**Design principles:**

- **Composition-agnostic**: modules 01–03 do not assume the input is viral
- **Modularity**: each module is independently re-runnable (`--force`) or resumable (`--from-module`)
- **Reproducibility**: all parameters controlled by a single `config/config.yaml`
- **Evidence-based**: all methodological decisions documented with primary literature
- **Read-length aware**: auto-detects PE150/PE250/PE300 and adjusts QC and assembly parameters

**Supported sample types:**

| Sample type | Host removal mode | Notes |
|-------------|-------------------|-------|
| Purified phage (single host) | bwa-mem2 + accessions | Recommended; most accurate |
| Purified phage (multiple hosts) | bwa-mem2 + multiple accessions | Concatenated reference |
| Virome / enriched preparation | Kraken2 | No host genome required |
| Environmental metagenome | Kraken2 | unclassified + viral reads retained |
| No host removal needed | pass-through | Reads forwarded directly to assembly |

---

## Pipeline Architecture

The pipeline moves through four phases — from raw reads to characterised genomes.
Each box is one re-runnable step; see [Module Reference](#module-reference) for the
full methodology and parameters behind each.

```
  INPUT ·· Illumina PE150 / PE250 / PE300 reads
    │
    ▼  ── READ PROCESSING ──────────────────────────────────────────────
    │    01   qc            trim + quality filter      fastp · FastQC · MultiQC
    │    02   host-removal  remove host reads          bwa-mem2 / Kraken2
    │
    ▼  ── ASSEMBLY ─────────────────────────────────────────────────────
    │    03   assembly      de novo contigs            SPAdes · MEGAHIT · cd-hit
    │    04   coverage      per-contig depth metrics   CoverM
    │    RS   rescue        completeness/packaging     DTR·ITR·skew·graph·CV·τ·PE
    │
    ▼  ── VIRAL GENOME RECOVERY ────────────────────────────────────────
    │    05   viral-id      classify viral contigs     geNomad
    │    06   quality       CheckV tiers + dereplicate  CheckV
    │
    ▼  ── CHARACTERISATION ·· per candidate genome ─────────────────────
    │    07   annotate      genes + function           Pharokka (PHROGs)
    │    08   resistance    AMR · virulence · defense   → biosafety_flag
    │    09   lifestyle     lytic vs temperate         PhaStyle · integrase
    │    10   taxonomy      ICTV genus / species       taxmyPHAGE
    │    11   counterdefense anti-defense arsenal      dbAPIS · HMMER
    │    12   rbp           RBPs + depolymerases       Pharokka signatures
    │
    ▼  ── COMPARATIVE & DECISION ───────────────────────────────────────
    │    13   compare         inter-candidate similarity blastn → redundancy clusters
    │    15   host-prediction CRISPR spacer matching    SpacePHARER → predicted host
    │    14   therapeutic     genome synthesis          synthesis → recovery class
    ▼
  OUTPUT ·· annotated, biosafety-screened phage genomes + genome-recovery synthesis
           + cocktail-ready redundancy clustering + CRISPR-based host prediction
```

**Composition-agnostic by design:** steps 01–03 make no assumption that the input
is viral — the non-host fraction is only interpreted as viral from step 05 onward.

---

## Requirements

### Hardware

| Resource | Minimum | Recommended |
|----------|---------|-------------|
| CPU | 8 cores | 24+ cores |
| RAM | 32 GB | 64 GB |
| GPU | — | NVIDIA GPU (optional, accelerates PhaStyle / ProkBERT in Module 09) |
| Storage | 100 GB | 250 GB (databases ~60 GB) |

### Software

- Linux (Ubuntu 20.04+)
- conda / mamba ≥ 23.x
- CUDA ≥ 11.8 (optional, accelerates PhaStyle / ProkBERT; the pipeline otherwise runs on CPU)

---

## Installation

### Recommended: Bioconda

PhageFlow and all its dependencies install in one command from Bioconda:

```bash
# Into a fresh environment (recommended)
conda create -n phageflow -c conda-forge -c bioconda phageflow
conda activate phageflow

# Or with mamba (faster solver)
mamba create -n phageflow -c conda-forge -c bioconda phageflow
conda activate phageflow

# Verify
phageflow --version
```

This pulls in every tool the pipeline needs (fastp, bwa-mem2, SPAdes, MEGAHIT,
geNomad, CheckV, Pharokka, and the rest) at compatible versions.

### Alternative: from source (development)

```bash
git clone https://github.com/omicsoldier/PhageFlow.git
cd PhageFlow

# Create environment with all tools
mamba env create -f environment.yml
conda activate phageflow

# Install PhageFlow in editable mode (with test/lint tools)
pip install -e ".[dev]"

# Verify
phageflow --version

# Run the unit tests and linter (no bioinformatics tools or databases needed)
pytest
ruff check phageflow tests
```

Releases: bump the version in `phageflow/__init__.py`, `pyproject.toml` and
`conda-recipe/meta.yaml`, then push a `vX.Y.Z` tag. The release workflow refuses
to publish if the three versions do not match the tag.

> **Note on dependencies**: RGI is incompatible with the phageflow environment
> (Python 3.11 + samtools ≥1.23 conflict). PhageFlow uses Pharokka's built-in
> CARD and VFDB databases instead.

### Extra step for Module 09 (PhaStyle lifestyle)

The conda/Bioconda install pulls in everything **except** `prokbert`, which must
be installed **without its dependencies** (its metadata would otherwise pull
`torchvision` and replace the CUDA PyTorch build in the environment). After activating
the environment:

```bash
pip install --no-deps prokbert==0.0.48
pip install 'accelerate>=0.26.0'
```

That is the only pip step the pipeline needs beyond conda. If you skip it,
Module 09 still runs — it falls back to the integrase marker alone and prints a
one-line hint telling you these two commands. `accelerate` is in
`environment.yml` and the conda recipe, so a fresh `environment.yml` install only
needs the `prokbert` line.

---

## Database Setup

PhageFlow needs several reference databases. The easiest way to install them is the
built-in `download-databases` command, which fetches each one from its official source
and writes the resolved paths to `~/.config/phageflow/config.yaml` so the pipeline finds
them automatically.

### One-command setup (recommended)

```bash
# Download everything (~35 GB total) — CheckV, geNomad, Pharokka, Kraken2,
# taxmyPHAGE, dbAPIS, PhageRBPdetect and PhaStyle
phageflow download-databases --all -o ~/phageflow_databases
```

This writes `~/.config/phageflow/config.yaml` with the database locations, so subsequent
`phageflow run` calls require no extra configuration.

### Individual databases

Download only what you need:

```bash
phageflow download-databases --checkv --genomad -o ~/phageflow_databases
phageflow download-databases --pharokka -o ~/phageflow_databases
phageflow download-databases --kraken2 -o ~/phageflow_databases
```

| Flag | Database | Size | Source |
|------|----------|------|--------|
| `--checkv` | CheckV | ~2 GB | CheckV portal |
| `--genomad` | geNomad | ~7 GB | geNomad release |
| `--pharokka` | Pharokka | ~2 GB | Pharokka databases |
| `--kraken2` | Kraken2 standard-16GB | ~16 GB | AWS genome-idx |
| `--kraken2-viral` | Kraken2 viral DB (Module 02 viral survey) | ~1 GB | AWS genome-idx |
| `--taxmyphage` | taxmyPHAGE ICTV DB (Module 10) | ~2–6 GB | `taxmyphage install` |
| `--dbapis` | dbAPIS anti-defense HMMs (Module 11) | ~30 MB | GitHub (azureycy/dbAPIS) |
| `--phagerbpdetect` | PhageRBPdetect RBP HMMs (Module 12) | ~12 MB | GitHub (dimiboeckaerts/PhageRBPdetection) |
| `--phastyle` | PhaStyle repo + ProkBERT model (Module 09) | ~100 MB | GitHub + Hugging Face |
| `--all` | All of the above | ~35 GB | — |

### Configuration priority

Database paths are resolved in this order (highest first):

1. CLI flag: `phageflow -c /path/config.yaml`
2. Project config: `./config/config.yaml`
3. User config: `~/.config/phageflow/config.yaml` (written by `download-databases`)
4. Environment variable: `PHAGEFLOW_DB=/path/to/databases`
5. Bundled defaults

`PHAGEFLOW_DB` must contain the layout created by `download-databases`
(`checkv_db/checkv-db-vX.Y`, `genomad_db`, `pharokka_db`, `k2_db`,
and optionally `k2_viral_db`, `taxmyphage_db`, `dbapis/dbAPIS.hmm`,
`phagerbpdetect/RBPdetect_phageRBPs.hmm`, `PhaStyle`).
Keys missing from a project/user config fall back to `PHAGEFLOW_DB`.

### Manual setup (alternative)

If you prefer to manage databases yourself, install each one and set its path in
`config/config.yaml` under `databases:`:

```bash
checkv download_database  databases/checkv_db
genomad download-database databases/genomad_db
install_databases.py -o   databases/pharokka_db
```

For Kraken2, `phageflow download-databases --kraken2` fetches the **newest
Standard-16 build automatically** (resolved from the AWS index at download time,
so it never pins a stale date) and wires `databases.kraken2` for you.
Alternatively, download any pre-built index manually from
[https://benlangmead.github.io/aws-indexes/k2](https://benlangmead.github.io/aws-indexes/k2)
and set `databases.kraken2` in config.yaml. Standard-16 (capped at 16 GB) is
recommended: Kraken2 loads the whole database into RAM, so the full ~80 GB
Standard will not fit a typical workstation.

**Viral survey (optional).** `phageflow download-databases --kraken2-viral`
fetches the small (~1 GB) viral-specific Kraken2 index and wires
`databases.kraken2_viral`. When set, Module 02 runs an **informational** second
Kraken2 pass over the reads retained after host removal, reporting how much of
the non-host fraction matches *known* viruses vs is unknown (potential novel
phage). It never filters reads and self-skips when the DB is absent; turn it off
with `host_removal.viral_survey: false`. A low known-viral fraction is expected
for novel-phage libraries — those reads are recovered downstream by
geNomad/CheckV.

### Verify the install (`phageflow doctor`)

After installing the environment and downloading databases, confirm the machine
is correctly set up with one command:

```bash
phageflow doctor
```

It checks, for the **same configuration a real run would see on this machine**
(resolved via `--config`/`--project` > user config > `$PHAGEFLOW_DB` > bundled
defaults):

- every external tool the pipeline calls, grouped by module (with version), and
- every reference database path.

Required tools print `✓` / `✗ required`; optional ones (fastqc, multiqc, mash,
minimap2, kraken2, taxmyphage, hmmsearch, dnaapler, PhaStyle) print `– optional`
and never fail the check. The exit status is **non-zero only if a required tool
is missing**, so `doctor` can gate a run or CI:

```bash
phageflow doctor && phageflow run --project myproject --accessions GCF_XXXXXXXX.X
```

Point it at a specific project or config to verify that machine's database
locations:

```bash
phageflow doctor --project myproject
phageflow doctor -c /path/to/config.yaml
```

---

## Quick Start

### Set up databases (first time only)

```bash
phageflow download-databases --all -o ~/phageflow_databases
phageflow doctor            # confirm tools + databases are all reachable
```

### Run the full pipeline

```bash
# Purified phage — bwa-mem2 with NCBI accession (recommended)
phageflow run \
    --r1 raw/sample_R1.fastq.gz \
    --r2 raw/sample_R2.fastq.gz \
    --accessions GCF_000005845.2 \
    -o output/

# Multiple host accessions
phageflow run \
    --r1 raw/sample_R1.fastq.gz \
    --r2 raw/sample_R2.fastq.gz \
    --accessions GCF_000005845.2,GCF_000013425.1 \
    -o output/

# Virome / metagenome — Kraken2 mode (no accession needed)
phageflow run \
    --r1 raw/sample_R1.fastq.gz \
    --r2 raw/sample_R2.fastq.gz \
    -o output/

# Purified isolate WITHOUT a host reference — force isolate treatment
# (full-strength coverage validation; geNomad auto) instead of metagenome mode
phageflow run \
    --r1 raw/sample_R1.fastq.gz \
    --r2 raw/sample_R2.fastq.gz \
    --mode isolate \
    -o output/

# Resume from a specific module
phageflow run \
    --r1 raw/sample_R1.fastq.gz \
    --r2 raw/sample_R2.fastq.gz \
    --accessions GCF_000005845.2 \
    -o output/ \
    --from-module quality

# Check progress (reads output/reports/pipeline_status.tsv)
phageflow status -o output/
```

`phageflow run` exits with a non-zero status if any sample failed, so it can be
chained in SLURM/Make/CI scripts. With `--project DIR`, `-o` defaults to `DIR`.

When a sample has several candidates, the per-candidate modules (07–14) print
**one concise line per candidate** instead of a full panel each, so the console
stays readable; pass `--full` to restore the complete per-candidate panels.

### Run individual modules

```bash
phageflow qc \
    --r1 raw/sample_R1.fastq.gz --r2 raw/sample_R2.fastq.gz \
    -o output/

phageflow host-removal \
    --r1 output/work/01_qc/sample_R1.fastq.gz \
    --r2 output/work/01_qc/sample_R2.fastq.gz \
    --accessions GCF_000005845.2 \
    -o output/

phageflow assembly \
    --r1 output/work/02_host_removal/sample_R1.fastq.gz \
    --r2 output/work/02_host_removal/sample_R2.fastq.gz \
    --s1 output/work/02_host_removal/sample_singletons.fastq.gz \
    -o output/

phageflow coverage \
    --r1 output/work/02_host_removal/sample_R1.fastq.gz \
    --r2 output/work/02_host_removal/sample_R2.fastq.gz \
    --contigs output/work/03_assembly/sample_contigs.fasta \
    -o output/

phageflow viral-id \
    --contigs output/work/03_assembly/sample_contigs.fasta \
    -o output/

phageflow quality \
    --virus-fna output/work/05_viral_id/sample_virus.fna \
    -o output/

phageflow annotate \
    --genome output/work/06_quality/sample/annotation_ready/phages/sample_001.fasta \
    -o output/

phageflow resistance \
    --genome output/work/06_quality/sample/annotation_ready/phages/sample_001.fasta \
    -o output/

# Modules 09–14 share one contract: --genome <candidate FASTA> (sample-id is
# inferred from the path). lifestyle shown; taxonomy / counterdefense / rbp /
# therapeutic are identical.
phageflow lifestyle \
    --genome output/work/06_quality/sample/annotation_ready/phages/sample_001.fasta \
    -o output/

# Collect every candidate's final outputs into one folder per phage
phageflow bundle --sample-id sample -o output/
```

---

## Module Reference

### Module 01: Quality Control

**Command**: `phageflow qc` | **Tools**: fastp · FastQC · MultiQC

Adapter trimming, quality filtering, PE overlap correction, poly-X removal, and low-complexity filtering. Automatically detects read length (PE150/250/300) and adjusts parameters accordingly.

#### Read-length adaptive parameters

| Parameter | PE150 | PE250 | PE300 | Rationale |
|-----------|-------|-------|-------|-----------|
| `length_required` | 50 bp | 75 bp | 100 bp | ~1/3 read length minimum post-trim |
| `overlap_len_require` | 15 bp | 30 bp | 50 bp | Proportional to expected overlap |
| `cut_right_window_size` | 4 bp | 6 bp | 8 bp | Smooths quality variation in longer reads |

#### Fixed parameters

| Parameter | Value | Rationale |
|-----------|-------|-----------|
| `average_qual` | Q20 | MIUViG minimum (Roux et al. 2019) |
| `qualified_quality_phred` | Q25 | 99.7% per-base accuracy |
| `unqualified_percent_limit` | 15% | Lenient to retain divergent-phage reads |
| `low_complexity_filter` | enabled | Removes homopolymers (Roux et al. 2019 MIUViG §2.1) |
| `complexity_threshold` | 20% | Conservative filter |
| `trim_poly_x` | enabled | NovaSeq/NextSeq 2-color poly-G artefacts |

> **Duplication note**: high duplication (>50%) is expected in purified phage preparations
> at high coverage. Reads are NOT deduplicated (Head et al. 2014, Biotechniques 56:61).

---

### Module 02: Host Read Removal

**Command**: `phageflow host-removal` | **Tools**: bwa-mem2 · samtools ≥1.15 OR Kraken2 · seqtk

#### bwa-mem2 mode (recommended)

Permissive alignment parameters for divergent host strain detection:

```
bwa-mem2 mem -A 1 -B 2 -O 2,2 -M | samtools view -bF 2304 | samtools sort -n |
samtools fastq -f 4 -F 256 -1 R1_out -2 R2_out -s singletons
```

`-A 1 -B 2 -O 2,2`: lower mismatch/gap penalties capture divergent host strains
that default parameters would miss (Schmieder & Edwards 2011, Bioinformatics 27:863).

Singletons (one mate maps to host, one does not) are retained → passed to SPAdes `--s1`.
These bridge terminal repeat junctions (DTR/ITR) in circular viral genomes.

Host references: NCBI accession (`--accessions`), local FASTA (`--host-file`), or both.

#### Kraken2 mode (alternative)

Used when no host genome is available. Retains unclassified + viral reads (taxid 10239).
Default parameters: `--confidence 0.1 --minimum-hit-groups 2`, configurable via
`host_removal.kraken2_confidence` / `kraken2_min_hit_groups`. Higher confidence
classifies fewer reads and leaves more host in (0.5 removes almost nothing on
RefSeq-poor communities such as soil). 0.1 is the usual host-depletion setting; for
bacteria-dominated samples (soil, wastewater) with host-heavy assemblies, lower to
0.05; raise toward 0.3 to favour phage retention. Phanta, a phage-inclusive Kraken2
profiler, defaults to 0.1 (Pinto et al. 2024, Nat Biotechnol 42:651-662); see also
Wood et al. 2019 (Genome Biol 20:257) and Nephele WGSA2 (NIAID). Pairs are classified
and retained/removed together (`--paired`), so output R1/R2 stay mate-synchronised.

#### Level A contamination check

Post-bwa-mem2 diagnostic: 50,000 phage reads classified by Kraken2.
Warns if bacterial fraction > `contamination_warn_pct` (default 5%). No reads removed.

---

### Module 03: De Novo Assembly

**Command**: `phageflow assembly` | **Tools**: SPAdes · MEGAHIT · cd-hit-est

Dual-assembler strategy. SPAdes and MEGAHIT use different graph algorithms and produce
complementary contig sets. Their union is deduplicated with cd-hit-est.

#### SPAdes

Standard mode (no `--isolate`, no `--meta`) — balanced for both pure and mixed samples.
`--isolate` is not used because it discards low-coverage contigs, which would miss
minority phages in mixed preparations.
Singletons passed via `--s1` (DTR/ITR boundary recovery).

#### MEGAHIT

`--min-count 2` filters sequencing errors. `--no-mercy` is NOT used — mercy k-mers
retain divergent viral sequences at low coverage (Li et al. 2015).

#### metaviralSPAdes (optional third assembler)

Off by default. Enable with `phageflow run --metaviral` or `assembly.metaviral: true`.
`spades.py --metaviral` (Antipov et al. 2020) is specialised for recovering
full-length viral genomes from metagenomes, so its contigs complement the
general SPAdes + MEGAHIT pool on fragmented viromes. It reuses the **same SPAdes
binary — no extra dependency**. Its contigs are added to the pool before the
cd-hit-est NR step; a run that finds no viral component is logged and skipped
(never fatal).

#### k-mer range auto-selection

| Read length | SPAdes k-max | MEGAHIT k-max |
|-------------|-------------|---------------|
| PE150 | 127 (v4.x limit) | 127 |
| PE250 | 127 | 241 |
| PE300 | 127 | 281 |

SPAdes v4.x hard limit: k ≤ 127. MEGAHIT supports k up to 255.
k_max < read_length (Bankevich et al. 2012; Li et al. 2015).

---

### Module 04: Coverage Profiling

**Command**: `phageflow coverage` | **Tools**: CoverM

Per-contig coverage metrics before viral identification. Diagnostic only — no contigs removed.

| Metric | Description |
|--------|-------------|
| `mean` | Average depth across all positions |
| `trimmed_mean` | 5–95% trimmed mean (robust to terminal repeat depth artefacts) |
| `covered_bases` | Positions covered at ≥1x |
| `variance` | Depth variance (CV = std/mean) |

| Threshold | Value | Action |
|-----------|-------|--------|
| Low coverage | mean < 5x | WARN — possible assembly artefact |
| Ultra-high coverage | mean > 1000x | WARN — possible concatemer |
| Uneven depth | CV > 2.0 AND mean > 10x | WARN — possible chimera |

---

### Module 05: Viral Identification

**Command**: `phageflow viral-id` | **Tools**: geNomad

#### Score thresholds

| Tier | Score | Length | Action |
|------|-------|--------|--------|
| main | ≥ 0.7 | any | Viral (97% precision at this threshold) |
| rescued | 0.4–0.7 | ≥ 3 kb | Novel lineage rescue (captures Microviridae/Inoviridae) |
| discarded | < 0.4 | — | Not viral |

Rescue threshold reduced to 3 kb (from 10 kb) to capture complete Microviridae
(3–6 kb) and Inoviridae (6–9 kb) genomes (Roux et al. 2019 MIUViG).

#### geNomad parameters

| Parameter | Value | Rationale |
|-----------|-------|-----------|
| `composition` | auto | Auto-detects sample composition (Camargo et al. 2023) |
| `sensitivity` | 4.2 | Maximum MMseqs2 sensitivity for hallmark detection |
| `lenient_taxonomy` | true | Resolves classification below ICTV species boundary |
| `disable_find_proviruses` | true | Post-host-removal contigs: provirus detection → false positives |
| `min_score` | 0.7 | ~97% precision (Camargo et al. 2023, Suppl Fig 2) |

#### Confidence tier

geNomad is the sole viral identifier. Each call carries a `viral_confidence`
derived from its geNomad score tier:

| Confidence | Condition |
|------------|-----------|
| **high** | geNomad main-tier (score ≥ `min_score`) |
| **medium** | geNomad rescued-tier (borderline) |

The `viral_confidence` column is written to `{sample}_metadata.tsv`, and the run
summary reports the per-tier counts (`n_conf_high`, `n_conf_medium`). geNomad
(Camargo et al. 2023) is the current field standard; VirSorter2 was removed as a
consensus vote because it requires a dedicated conda environment and does not
improve genome *recovery* (the pipeline's objective) — it only re-confirms
identification.

---

### Module 06: Genome Quality Assessment

**Command**: `phageflow quality` | **Tools**: CheckV · blastn · minimap2

#### Quality tiers

| Tier | Criterion | Output |
|------|-----------|--------|
| Complete | CheckV DTR/ITR detected | annotation_ready/ |
| High-quality | completeness ≥ 90% | annotation_ready/ |
| Medium-quality | completeness ≥ 50% (MIUViG standard) | annotation_ready/ |
| large-ND | ND, length ≥ 20 kb, ≥1 viral gene | annotation_ready/ |
| lq-draft | length ≥ 10 kb, ≥1 viral gene | drafts/ or bin-rescue |
| bin-rescue | LQ drafts, same taxon, combined ≥ 30 kb | annotation_ready/ |
| discarded | length < 1.5 kb or no viral genes | — |

#### Dereplication strategy

- **Large genomes (≥ 20 kb)**: blastn all-vs-all (ANI ≥ 95%, coverage ≥ 80%).
  Detects non-overlapping fragments of the same genome that mash misses
  (k-mer content is disjoint between non-overlapping regions).
- **Circular rotation detection**: cumulative multi-hit blastn coverage ≥ 90% at
  pident ≥ 95%. Catches SPAdes/MEGAHIT assemblies of the same circular genome
  with different start positions.
- **Small genomes (< 20 kb)**: minimap2 asm5 all-vs-all (identity ≥ 95%, coverage ≥ 80%).
  mash is unreliable for small genomes (sparse sketch).

Threshold: 95% ANI = ICTV species boundary (Turner et al. 2021, Arch Virol 166:2633).

#### Topology resolution

CheckV termini_type takes precedence over geNomad topology:
CheckV confirms DTR/ITR in the actual assembled sequence (≥20 bp repeat), whereas
geNomad predicts topology from sequence composition.

---

### Module 07: Functional Annotation

**Command**: `phageflow annotate` | **Tools**: Pharokka · dnaapler

#### Pharokka (sequence-based)

- Gene calling: PHANOTATE (single-contig) or prodigal-gv (multi-contig)
- Database search: MMseqs2 + PyHMMER vs PHROGs
- Reorientation: dnaapler (single-contig only — finds terL, sets canonical origin)
- Genetic code: read from genome FASTA header `[genetic_code=N]` (set by Module 05)
  CrAss-like phages use code 15 (TGA=Trp); passed as `--coding_table` to Pharokka

The Pharokka GBK is the canonical annotation output consumed by every
downstream module (08/09/11/12). Structure-based re-annotation (Phold/ProstT5 +
Foldseek) was removed: the ProstT5 inference step is incompatible with the
current bleeding-edge PyTorch/transformers stack (SIGSEGV on both CPU and GPU),
and Pharokka's PHROG annotation is a complete, citable basis on its own
(Bouras et al. 2023).

#### Visualisation

| Genome type | Plot tool | Output |
|-------------|-----------|--------|
| Single-contig (circular/complete) | `pharokka_plotter.py` (pyCirclize) | Circular map, PNG |
| Multi-contig (fragmented) | pyGenomeViz | Linear multi-track, PNG + SVG |

---

### Module 08: Resistance and Biosafety Screening

**Command**: `phageflow resistance` | **Tools**: none (parses Pharokka outputs)

No additional tools required. Parses existing annotation outputs from Module 07.

#### Data sources

| Category | Source | Method |
|----------|--------|--------|
| AMR (CARD) | Pharokka merged TSV | MMseqs2 sequence search |
| Virulence (VFDB) | Pharokka merged TSV | MMseqs2 sequence search |
| Anti-CRISPR (ACR) | Pharokka PHROG annotation | host-takeover category + product keywords |
| Defense / anti-defense | Pharokka PHROG annotation | host-takeover category + product keywords |
| Toxin-antitoxin | Pharokka PHROG annotation | product keywords (toxin / antitoxin / addiction) |

#### Confidence levels

| Level | Criterion |
|-------|-----------|
| MEDIUM | Pharokka CARD/VFDB sequence hit (AMR, virulence) |
| LOW | PHROG keyword match (ACR, defense, toxin-antitoxin) |

`biosafety_flag: YES` is raised only for AMR or virulence hits. ACR, defense, and
toxin-antitoxin are informational (relevant for phage-host interaction interpretation)
and come from Pharokka's PHROG functional classification rather than a dedicated
structural search — lower sensitivity than Foldseek/DefenseFinder/NetFlax, which
would each require a dedicated environment. AcrFinder (Yi et al. 2020), DefenseFinder
(Tesson et al. 2022) and NetFlax (Ernits et al. 2023) are the dedicated-tool
references for those signals.

---

### Module 09: Lifestyle Prediction (lytic vs temperate)

**Command**: `phageflow lifestyle` | **Tools**: PhaStyle / ProkBERT (+ Pharokka integrase marker)

Predicts whether each annotation-ready candidate is **virulent (lytic)** or
**temperate (lysogenic)** — a primary candidate-selection and biosafety criterion
for phage therapy, since temperate phages can integrate and mobilise host genes
(including AMR/virulence) by transduction. Run on genomes already confirmed viral
by Modules 05–06, because these classifiers assume a phage genome as input.

#### Evidence (consensus of two lines)

| Source | Method | Reference |
|--------|--------|-----------|
| PhaStyle | Fine-tuned ProkBERT genomic language model on the nucleotide sequence (512-nt segments, aggregated per contig); works on complete and fragmented contigs; uses the GPU when available | Ligeti et al. 2024, Front Microbiol 14:1331233 |
| Integrase | PHROG "integration and excision" category, integrases, excisionases and site-specific recombinases in the Pharokka annotation | Bouras et al. 2023 |

A candidate is called **temperate** when PhaStyle calls it temperate with high
confidence (`min_confidence`, default 0.7) or an integrase is annotated; **lytic**
when PhaStyle calls it virulent with high confidence and no integrase; otherwise
**uncertain**. Homologous-recombination enzymes (e.g. T4 UvsX, RecT) are *not*
treated as lysogeny markers, since they occur in strictly lytic phages. `temperate_flag: YES` whenever any
temperate evidence is present (conservative biosafety stance).

**Chronic (filamentous) lifecycle.** Inoviridae are ssDNA filamentous phages
that extrude progeny continuously **without lysing the host** — neither lytic nor
lysogenic. PhaStyle and taxmyPHAGE do not classify ssDNA, so this is detected
from the geNomad family (Module 05, carried in `rename_map.tsv`): a candidate
whose geNomad family is **Inoviridae** is called **`chronic`** regardless of the
PhaStyle score, and the family is recorded in a `genomad_family` column. Module 14
reports the chronic call as a genome feature (not a pass/fail criterion).

> These are **predictions** — confirm lysogeny experimentally (e.g. induction
> assays) before any downstream use.

PhaStyle runs in the main phageflow environment (no separate env). Setup:

```bash
pip install --no-deps prokbert==0.0.48
pip install 'accelerate>=0.26.0'
phageflow download-databases --phastyle -o ~/phageflow_databases
```

`--no-deps` matters: prokbert's metadata would otherwise pull `torchvision` and
can replace the CUDA PyTorch build in the environment. PhaStyle needs **prokbert 0.0.48**
(later releases dropped an import PhaStyle's script relies on),
**transformers 4.56–4.x** (transformers 5 removed `Trainer(tokenizer=…)`, which
PhaStyle passes) and **accelerate ≥0.26** (PhaStyle builds a transformers
`TrainingArguments`, which needs it with a PyTorch backend; `prokbert --no-deps`
does not pull it, so it is installed separately). PhageFlow launches it with `USE_TF=0`, so a TensorFlow/Keras 3
install (pulled in by geNomad) cannot break it. PhaStyle is licensed CC BY-NC-ND
4.0 (non-commercial/academic use).

It must only be run on confirmed phage genomes (classifiers mis-call bacterial
chromosomes as temperate), which is why it sits after viral identification and
quality tiering. When PhaStyle is not configured, Module 09 falls back to the
integrase marker alone.

---

ACR-specific thresholds (fident ≥ 20%, qcov ≥ 35%): anti-CRISPR proteins are among
the most sequence-divergent phage proteins; structural homology at low sequence
identity is biologically meaningful (Pawluk et al. 2016, Cell 167:1829).

---

### Module 10: ICTV Taxonomy (genus / species)

**Command**: `phageflow taxonomy` | **Tools**: taxmyPHAGE (optional; MASH + BLASTn)

geNomad (Module 05) assigns a lenient lineage only down to ~family. taxmyPHAGE
resolves each **dsDNA** candidate to **genus** and **species** against the ICTV
reference set — the resolution expected for genome deposition and publication.

- MASH screen finds the closest ICTV-classified relatives, then BLASTn
  intergenomic similarity applies the ICTV genus (70%) and species (95%)
  demarcation thresholds (Millard et al. 2025). The 95% species boundary matches
  the ANI threshold PhageFlow already uses for dereplication in Module 06.
- Optional and **auto-skipped** when `taxmyphage` is not installed or no database
  is configured. Install with `conda install -c bioconda taxmyphage && taxmyphage install`,
  then point `taxonomy.db` at the database.
- **dsDNA only**: ssDNA families (Microviridae, Inoviridae) and genomes with no
  close ICTV relative are reported unclassified by taxmyPHAGE — never a pipeline
  failure.
- **geNomad family fallback.** When taxmyPHAGE resolves no family (a `novel_genus`
  call — ssDNA families, or no close ICTV relative), the family-level call from
  geNomad (Module 05) is used instead, so the scorecard and manifest still carry a
  family. The provenance is recorded in a `family_source` column
  (`taxmyphage` / `genomad` / blank); the genus/species status is never changed —
  the geNomad family is informative only.
- Per-candidate `taxonomy_summary.tsv` + run-level `taxonomy_aggregate.tsv`
  (realm → species, family source, full classification, message).

### Module 11: Counter-Defense Arsenal (anti-defense)

**Command**: `phageflow counterdefense` | **Tools**: HMMER (`hmmsearch`) + dbAPIS (optional)

Bacteria defend themselves with an expanding set of anti-phage systems
(restriction-modification, CRISPR-Cas, BREX, CBASS, Pycsar, Thoeris, Gabija …);
phages carry **anti-defense** proteins that neutralise them. The arsenal a phage
encodes is a direct predictor of **which hosts it can productively infect** — a
first-order question for therapy. Where Module 08 screens for traits that make a
phage *unsafe*, this module screens for its *offensive* capability against host
immunity.

- Searches the candidate's predicted proteins (Pharokka `.faa` from Module 07)
  against the **dbAPIS** anti-prokaryotic immune-system families with
  `hmmsearch` (Yan et al. 2024, *Nucleic Acids Res* 52:D419).
- Reports, per candidate, the anti-defense families present and — when the
  dbAPIS family metadata is available next to the HMM file — the host immune
  systems each one antagonises.
- Optional and **auto-skipped** when `hmmsearch` is absent or no dbAPIS database
  is configured (`counterdefense.db`). Install dbAPIS with
  `phageflow download-databases --dbapis` (fetched from the versioned GitHub
  archive, `azureycy/dbAPIS`). Never fails the pipeline.
- Per-candidate `counterdefense_summary.tsv` + run-level
  `counterdefense_aggregate.tsv` (families, systems targeted). The arsenal size
  is surfaced as a genome feature in the Module 14 synthesis.

> A larger arsenal suggests a broader host range; confirm infectivity
> experimentally (host-range assays).

### Module 12: Receptor-Binding Proteins & Depolymerases

**Command**: `phageflow rbp` | **Tools**: none required (optional HMMER + PhageRBPdetect HMMs)

The tip of the phage tail decides **which host it adsorbs to and how it breaches
the surface** — the two most therapy-relevant structural traits:

- **Receptor-binding proteins (RBPs)** — tail fibres, tailspikes, baseplate
  components — set strain-level host specificity (Boeckaerts et al. 2021,
  *Sci Rep* 11:1467).
- **Depolymerases** — usually tailspike enzymes with a polysaccharide
  lyase/hydrolase domain — degrade capsule, exopolysaccharide and biofilm, a
  prized trait against encapsulated pathogens such as *Klebsiella pneumoniae*
  (Latka et al. 2017; Pires et al. 2016).

- Reuses the Pharokka PHROG annotations from Module 07
  and classifies each CDS by protein-function
  signature, so it needs **no new heavy dependency** and always runs once a
  genome is annotated. Depolymerase calls require an unambiguous enzymatic
  signature, or a weak enzymatic term fused to a tail/structural context, to
  keep precision high.
- An optional HMM set (**PhageRBPdetect**, Boeckaerts et al. 2022) adds
  sequence-profile RBP evidence through `hmmsearch`. Install it with
  `phageflow download-databases --phagerbpdetect` (or `--all`), which fetches the
  92-profile HMM file and points `rbp.hmm_db` at it. `hmmsearch` is already a
  dependency (Module 11), so this needs **no new tool or environment**; the step
  is skipped silently when `rbp.hmm_db` is unset.
- Per-candidate `rbp_summary.tsv` + run-level `rbp_aggregate.tsv` (RBP /
  depolymerase counts, `has_depolymerase`, loci). The depolymerase flag is
  surfaced as a genome feature in the Module 14 synthesis.

> Predictions from annotation; confirm depolymerase activity and host range with
> capsule-degradation and host-range assays.

### Module 13: Inter-Candidate Comparative Genomics

**Command**: `phageflow compare` | **Tools**: blastn (already required by Module 06)

PhageFlow's distinguishing use-case is recovering **several phage genomes from a
single sample**. Once each is characterised, the decision question becomes: are
two candidates near-identical (**redundant** in a cocktail) or genuinely distinct
(**complementary**)? This run-level stage answers it for the sample's own
candidates.

- Computes a VIRIDIC-style **intergenomic-similarity matrix** between candidates
  with `blastn` (alignment fraction × ANI over aligned regions, de-overlapped on
  query coordinates; Moraru et al. 2020, *Viruses* 12:1268) and clusters them by
  single linkage at the ICTV **species (95%)** and **genus (70%)** thresholds.
- Each species-level cluster gets one **representative** (most complete, then
  longest); the rest are flagged redundant — so a cocktail uses one phage per
  group rather than near-duplicates.
- Run-level (one pass over all candidates), **auto-skipped** with fewer than two
  candidates or no BLAST+. Reuses the `blastn` from Module 06, so **no new
  dependency**.
- Outputs `compare_similarity_matrix.tsv` (pairwise %), `compare_clusters.tsv`
  (per-candidate species/genus cluster + representative flag) and a run-level
  `compare_summary.tsv` (candidates / distinct groups / redundant per sample).

**Fragment reconciliation.** Redundancy is only half the story: short reads
cannot assemble across repeats longer than the insert size, so a *single* genome
often shatters into several **non-overlapping** contigs that each look like a
separate candidate. This stage cross-references CheckV's per-contig
closest-reference length (`aai_expected_length`) with read depth and groups
candidates that (a) are mutually dissimilar, (b) map to a reference of the **same
length**, and (c) share a **compatible coverage** — reporting them as *one*
fragmented genome with combined completeness, not N phages. It writes
`compare_fragments.tsv` (per-candidate `fragment_group` + combined completeness)
and warns when a genome is split, recommending long-read/hybrid sequencing to
close it. Advisory, reuses existing CheckV output (**no new dependency**), never
fatal. Evidence: Nayfach et al. 2021, *Nat Biotechnol* 39:578 (CheckV); Elek et
al. 2023, *Microb Genom* 9:001065 (HYPPA — DTRs/structure lost in short-read &
naive hybrid assemblies); Adler et al. 2022, *Environ Microbiol* 24:2136
(microdiversity fragments assemblies).

**Over-completeness diagnostic.** Truly co-linear (non-overlapping) fragments of
one genome sum to ≈100% completeness. When a group's **combined completeness far
exceeds 100%** (e.g. 16 fragments summing to ~1078% on the ds6 virome) the
members *over-cover* the reference — they overlap in genome space rather than
tiling it. Each group is classified by a **redundancy factor** (combined
completeness ÷ 100 ≈ genome-equivalents) and, when the optional skani/Pyskani ANI
matrix is present, by the **median pairwise ANI** among members: ANI ≥ 95% ⇒
*redundant copies of one strain* (should collapse), lower ANI ⇒ *a mix of
strains / sub-populations* — distinct from a single genome merely broken at
repeats. The verdict is written to `compare_fragments.tsv`
(`group_redundancy`, `group_median_ani`, `group_interpretation`) and shown in
the console panel. Pure computation over data already produced — no new
dependency; the ANI refinement is skipped silently when Pyskani is absent.

> Scope: compares candidates **to each other** for redundancy/cocktail design
> and reconciles assembly fragments of one genome. For publication-grade ICTV
> placement against reference phages, use Module 10 (taxmyPHAGE).

### Module 15: CRISPR Spacer Host Prediction

**Command**: `phageflow host-prediction` | **Tools**: SpacePHARER (optional) | **DB**: `databases.spacepharer`

The one therapy-relevant axis the pipeline did not compute was **host range** —
Module 14 could only say it "requires experimental confirmation". This module
adds a *computational* host prediction by matching prokaryotic CRISPR spacers
against each candidate's ORFs with
[SpacePHARER](https://github.com/soedinglab/spacepharer) (Zhang et al. 2021,
*Bioinformatics* 37:3364), which adapts the MMseqs2 search core to short spacer
sequences and aggregates spacer hits into phage–host matches at a controlled
false-discovery rate.

- **No new dependency burden**: SpacePHARER embeds the MMseqs2 core (already a
  PhageFlow dependency via Pharokka) and installs from bioconda as one leaf
  binary with no Python deps — `conda install -c bioconda spacepharer`.
- The spacer catalogue (`spacers_dion_et_al_2021`, the CRISPROpenDB data carrying
  host taxonomy) is fetched with `phageflow download-databases --spacepharer`.
- **Run-level** (all of a sample's candidates at once, like Module 13) and
  **self-skips cleanly** when the tool or the DB is absent — it never breaks a
  run. It runs after comparative genomics and feeds Module 14, which surfaces the
  predicted host as a genome feature.
- The S_comb false-discovery-rate cut-off is set under `host_prediction:` (`fdr`,
  default `0.05`); disable with `host_prediction.enabled: false`.
- Per-sample `{sample}_host_prediction.tsv` + run-level
  `host_prediction_aggregate.tsv` (predicted host taxonomy, combined score,
  spacer-hit count per candidate).

> **Prediction, not a verdict.** Spacer matching has high precision but partial
> coverage — only a fraction of phages carry a spacer hit. For isolates with a
> known propagation host it is independent confirmation; for metagenomic
> candidates it is a lead. Confirm host range experimentally.

---

### Module 14: Genome Synthesis

**Command**: `phageflow therapeutic` | **Tools**: none (synthesis of upstream results)

The characterisation modules each answer one question; this **final** module
consolidates them into a single, auditable per-candidate synthesis of **what was
recovered and how it is characterised**. It adds no new tools or databases — it
reads the run-level aggregate tables and the candidate FASTA header, so it is
instant and always available.

Its headline is a **genome-recovery class** — a bioinformatic statement about the
assembly, not a therapeutic or clinical judgement:

| Class | Meaning |
|-------|---------|
| `complete` | completeness ≥ threshold **and** a closed topology (circular / DTR / ITR, or CheckV "Complete") — essentially a whole genome |
| `draft` | completeness ≥ threshold but not closed (linear / unknown ends) |
| `partial` | completeness below the threshold — a genome fragment |
| `unknown` | completeness could not be estimated |

Everything else — lifestyle (lytic / temperate / chronic), AMR / virulence /
toxin-antitoxin / defense-gene counts, anti-defense arsenal, depolymerases and
taxonomy — is reported **descriptively** as genome features, never as pass/fail
criteria.

- Adds **no new dependency** — reads the run-level aggregates and the candidate
  FASTA header, so it is instant and runs **last**, after host prediction. When
  Module 15 ran, the predicted host is surfaced among the genome features.
- The completeness cutoff for the complete/draft vs partial split is set under
  `therapeutic:` (`min_completeness`).
- Per-candidate `therapeutic_summary.tsv` + run-level `therapeutic_aggregate.tsv`
  (recovery class, genome features, counts).

> **Bioinformatic summary, not a clinical decision.** Lifestyle and host range
> must still be confirmed experimentally before any downstream use.

---

## Configuration Reference

### QC (`qc:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `average_qual` | 20 | Read-level mean Q floor (MIUViG minimum) |
| `qualified_quality_phred` | 25 | Per-base Q threshold |
| `unqualified_percent_limit` | 15 | Max % low-Q bases per read |
| `length_required` | 50 | Minimum post-trim length (PE150 default; auto-adjusted) |
| `cut_right_window_size` | 4 | Sliding-window size (auto-adjusted by read length) |
| `cut_right_mean_quality` | 25 | Sliding-window quality floor |
| `correction` | true | PE overlap correction |
| `overlap_len_require` | 15 | Min overlap for PE correction (auto-adjusted) |
| `low_complexity_filter` | true | Homopolymer filter |
| `complexity_threshold` | 20 | Minimum complexity (%) |
| `trim_poly_x` | true | Poly-X tail removal |
| `poly_x_min_len` | 10 | Min poly-X length to trigger |
| `n_base_limit` | 5 | Max N calls per read |

### Assembly (`assembly:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `kmers` | `"21,33,55,77,99,127"` | Base k-mer list (SPAdes max=127; MEGAHIT extended automatically) |
| `min_length` | 200 | Minimum contig length (bp) for NR pool |
| `metaviral` | `false` | Add metaviralSPAdes as a 3rd assembler (also `run --metaviral`); same SPAdes binary, no new dependency |

### Viral Identification (`genomad:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `min_score` | 0.7 | Primary viral score threshold (~97% precision) |
| `rescue_min_score` | 0.4 | Lower threshold for rescue tier |
| `rescue_min_length_bp` | 3000 | Minimum length for rescue (captures Microviridae) |
| `sensitivity` | 4.2 | MMseqs2 sensitivity (maximum) |
| `enable_score_calibration` | true | Score calibration by sample composition |
| `composition` | auto | Auto-detects composition (Camargo et al. 2023) |
| `lenient_taxonomy` | true | Resolve below family rank |
| `disable_find_proviruses` | true | Skip provirus detection on post-host-removal contigs |
| `min_virus_hallmarks` | 0 | Primary filter is score + rescue_length |

### Quality Assessment (`checkv:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `min_completeness` | 50 | MQ threshold % (MIUViG standard) |
| `min_viral_genes` | 1 | Minimum viral genes for draft rescue |
| `length_rescue` | 10000 | Minimum length for LQ draft (bp) |
| `min_contig_bp` | 1500 | Global minimum contig length (bp) |
| `large_nd_rescue_bp` | 20000 | Length threshold for large-ND rescue (bp) |
| `min_bin_rescue_bp` | 30000 | Combined length for bin rescue (bp) |
| `max_kmer_freq` | 1.5 | Concatemer warning threshold |
| `max_genome_copies` | 1.5 | Concatemer warning threshold |

### Annotation (`annotate:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `genetic_code` | 11 | Default genetic code (overridden per-genome from geNomad) |
| `plots` | `auto` | Which candidates get a genome plot: `auto` (all on a small run, top-quality on a many-candidate/metagenomic run), `all`, `top`, `none`. Annotation data is unaffected |
| `jobs` | `auto` | Candidates annotated concurrently: `auto` (scales with threads, capped at 3), an integer, or `1` (serial). Per-candidate output is identical; more jobs = one DB copy in RAM each |

---

### Lifestyle (`lifestyle:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `phastyle` | true | Run PhaStyle (skipped if `phastyle_path` is unset) |
| `phastyle_path` | — | Cloned PhaStyle repo (or its `bin/PhaStyle.py`) |
| `phastyle_model` | `neuralbioinfo/PhaStyle-mini` | Hugging Face id or local model directory |
| `phastyle_batch_size` | 32 | Inference batch size |
| `min_confidence` | 0.7 | High-confidence threshold (binary classifier: the winner is always ≥ 0.5) |

---

### Taxonomy (`taxonomy:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `taxmyphage` | true | Run taxmyPHAGE genus/species classification (dsDNA) |
| `db` | — | taxmyPHAGE database directory (`taxmyphage install`) |

---

### Counter-defense (`counterdefense:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enabled` | true | Screen proteins vs dbAPIS anti-defense families |
| `db` | — | dbAPIS HMM profiles (`.hmm` file or directory) |
| `evalue` | 1e-5 | `hmmsearch` reporting E-value threshold |

---

### RBP & depolymerases (`rbp:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enabled` | true | Classify annotated proteins into RBPs + depolymerases |
| `hmm_db` | — | Optional PhageRBPdetect HMM profiles (`.hmm` file/dir); set automatically by `download-databases --phagerbpdetect` |
| `evalue` | 1e-5 | `hmmsearch` E-value threshold (HMM step only) |

---

### Genome synthesis (`therapeutic:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enabled` | true | Emit the per-candidate genome-recovery class + feature report |
| `min_completeness` | 90.0 | CheckV completeness (%) for the complete/draft vs partial split |

---

### Comparative genomics (`compare:`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enabled` | true | Build the inter-candidate similarity matrix + clusters |
| `species_threshold` | 95.0 | ICTV species demarcation (% intergenomic) — same group = redundant |
| `genus_threshold` | 70.0 | ICTV genus demarcation (% intergenomic) |
| `min_candidates` | 2 | Minimum candidates to compare (auto-skips below) |

---

## Output Structure

The output directory you pass to `-o` (or the `--project` folder) holds three
top-level siblings: **`work/`** (heavy intermediates), **`reports/`** (summaries,
aggregates, manifests and consolidated logs) and **`final/`** (the curated
hand-off). Pointing `-o` straight at `.../work`, `.../results` or `.../reports`
is accepted and normalised to the parent — the tree is never double-nested.

```
<output_dir>/                                ← base dir passed to -o (or the --project folder)
├── work/                                     ← heavy intermediates (renamed from results/ in v0.3.0)
│   ├── 01_qc/
│   │   ├── {sample}_R1.fastq.gz
│   │   └── {sample}_R2.fastq.gz
│   ├── 02_host_removal/
│   │   ├── {sample}_R1.fastq.gz
│   │   ├── {sample}_R2.fastq.gz
│   │   └── {sample}_singletons.fastq.gz
│   ├── 03_assembly/
│   │   ├── {sample}_spades/contigs.fasta
│   │   ├── {sample}_megahit/{sample}.contigs.fa
│   │   └── {sample}_contigs.fasta          ← NR combined contigs
│   ├── 04_coverage/{sample}/
│   │   └── {sample}_coverage.tsv           ← per-contig metrics
│   ├── 05_viral_id/
│   │   ├── {sample}_virus.fna              ← viral contigs
│   │   └── {sample}_metadata.tsv           ← topology + genetic_code
│   ├── 06_quality/{sample}/
│   │   ├── annotation_ready/phages/
│   │   │   └── {sample}_NNN.fasta             ← short, stable, taxonomy-free ID
│   │   │                                         (e.g. uce01_001; set sample with
│   │   │                                          run --sample-id)
│   │   ├── drafts/
│   │   └── checkv/
│   ├── 07_annotation/{sample}/{candidate_id}/
│   │   ├── pharokka/                       ← canonical GBK + GFF + per-CDS TSVs
│   │   └── plots/                          ← genome map (PNG; multi-contig also SVG)
│   ├── 08_resistance/{sample}/{candidate_id}/
│   │   ├── {candidate_id}_amr.tsv
│   │   ├── {candidate_id}_virulence.tsv
│   │   ├── {candidate_id}_acr.tsv
│   │   ├── {candidate_id}_defense.tsv
│   │   └── {candidate_id}_toxin_antitoxin.tsv
│   ├── 09_lifestyle/{sample}/{candidate_id}/  ← PhaStyle + integrase outputs
│   ├── 10_taxonomy/{sample}/{candidate_id}/   ← taxmyPHAGE outputs
│   ├── 11_counterdefense/{sample}/{candidate_id}/ ← dbAPIS hmmsearch table + hits
│   └── 12_rbp/{sample}/{candidate_id}/        ← RBP/depolymerase detail + HMM table
│   (Module 14 writes reports only — no work/ payload)
├── reports/
│   ├── pipeline_status.tsv                 ← per-sample/module progress (phageflow status)
│   ├── provenance.tsv                      ← tool + database versions (reproducibility)
│   ├── candidates_manifest.tsv            ← run-level: stable ID + genome_sha1 →
│   │                                         geNomad family + taxmyPHAGE genus/species
│   │                                         + lifestyle + genome-recovery class +
│   │                                         species_cluster/representative + display_name
│   │                                         (tracked provisional→final name) +
│   │                                         mean_depth + rel_abundance_pct/_tpm
│   ├── logs/{sample}/                      ← all pipeline logs, consolidated here
│   │   ├── qc.log · host_removal.log · assembly.log · coverage.log
│   │   ├── viral_id.log · quality.log
│   │   └── {candidate_id}_{annotation,lifestyle,taxonomy,counterdefense,rbp}.log
│   │       (+ {candidate_id}_{pharokka,plot}.log)
│   ├── 01_qc/{sample}/qc_summary.tsv
│   ├── 02_host_removal/{sample}/host_removal_summary.tsv
│   ├── 03_assembly/{sample}/assembly_summary.tsv
│   ├── 04_coverage/{sample}/coverage_summary.tsv
│   ├── 05_viral_id/{sample}/viral_id_summary.tsv
│   ├── 06_quality/{sample}/
│   │   └── rename_map.tsv                  ← critical metadata link
│   ├── 07_annotation/
│   │   ├── annotation_summary.tsv          ← aggregate (all candidates)
│   │   └── {sample}/{candidate_id}/
│   │       └── {candidate_id}_delta_report.tsv
│   ├── 08_resistance/
│   │   ├── resistance_aggregate.tsv        ← all candidates
│   │   └── {sample}/{candidate_id}/{candidate_id}_resistance_summary.tsv
│   ├── 09_lifestyle/
│   │   ├── lifestyle_aggregate.tsv         ← lytic/temperate calls, all candidates
│   │   └── {sample}/{candidate_id}/{candidate_id}_lifestyle_summary.tsv
│   ├── 10_taxonomy/
│   │   ├── taxonomy_aggregate.tsv          ← ICTV genus/species, all candidates
│   │   └── {sample}/{candidate_id}/{candidate_id}_taxonomy_summary.tsv
│   ├── 11_counterdefense/
│   │   ├── counterdefense_aggregate.tsv    ← anti-defense families + systems targeted
│   │   └── {sample}/{candidate_id}/{candidate_id}_counterdefense_summary.tsv
│   ├── 12_rbp/
│   │   ├── rbp_aggregate.tsv               ← RBP + depolymerase counts, has_depolymerase
│   │   └── {sample}/{candidate_id}/{candidate_id}_rbp_summary.tsv
│   ├── 13_compare/
│   │   ├── compare_summary.tsv             ← candidates / distinct groups / redundant per sample
│   │   └── {sample}/
│   │       ├── compare_similarity_matrix.tsv  ← pairwise intergenomic %
│   │       ├── compare_clusters.tsv           ← species/genus cluster + representative
│   │       └── compare_fragments.tsv          ← fragmented-genome reconciliation groups
│   └── 14_therapeutic/
│       ├── therapeutic_aggregate.tsv       ← genome-recovery class + features, all candidates
│       └── {sample}/{candidate_id}/{candidate_id}_therapeutic_summary.tsv
└── final/                                   ← curated hand-off view (phageflow bundle)
    └── {sample}/
        ├── 00_SUMMARY/                      ← run-level provenance
        │   ├── SUMMARY.md                   ← candidate table + reconciled-genome groups
        │   ├── candidates_manifest.tsv      ← master candidate table
        │   └── compare_fragments.tsv · compare_clusters.tsv · compare_similarity_matrix.tsv
        ├── 1_complete/                      ← candidates grouped by Module 06 quality tier
        │   └── {candidate_id}-{taxon}/      ← one folder per phage (id first → quality order)
        │       ├── REPORT.md                ← one-page summary (+ genome group if a fragment)
        │       ├── candidate.json           ← the manifest row + list of bundled files
        │       ├── sequence/{candidate_id}.fasta
        │       ├── annotation/              ← GBK · GFF · proteins.faa · per-CDS predictions
        │       ├── plots/                   ← genome map (PNG + SVG; top candidates by default)
        │       └── reports/                 ← the per-candidate 08–14 summary TSVs
        ├── 2_high-quality/ · 3_medium-quality/ · 4_large-nd/ · 5_bin-rescue/ · 9_other/
        ├── reconciled_genomes/              ← G*_fragments.fasta: contigs of one genome
        │                                      (separate records — unordered, not scaffolded)
        └── assembly_graph/                  ← SPAdes GFA / FASTG (open in Bandage)
```

> `final/` is a **view**, not a second copy: by default `bundle` hard-links
> (or symlinks) the artifacts, so it adds no disk footprint. Use
> `phageflow bundle --copy …` for a self-contained, portable bundle.

### Key files for downstream use

| File | Description |
|------|-------------|
| `work/06_quality/{sample}/annotation_ready/phages/*.fasta` | Annotation-ready genomes |
| `reports/06_quality/{sample}/rename_map.tsv` | Full metadata per contig |
| `work/07_annotation/{sample}/{candidate}/pharokka/{candidate}.gbk` | Canonical annotated GBK |
| `reports/07_annotation/annotation_summary.tsv` | Annotation statistics |
| `reports/07_annotation/{sample}/{candidate}/{candidate}_delta_report.tsv` | Per-CDS provenance |
| `reports/08_resistance/resistance_aggregate.tsv` | Biosafety summary all candidates |
| `reports/09_lifestyle/lifestyle_aggregate.tsv` | Lytic/temperate calls + `temperate_flag` |
| `reports/10_taxonomy/taxonomy_aggregate.tsv` | ICTV genus/species per candidate |
| `reports/11_counterdefense/counterdefense_aggregate.tsv` | Anti-defense arsenal + host systems targeted |
| `reports/12_rbp/rbp_aggregate.tsv` | RBP + depolymerase counts, `has_depolymerase` |
| `reports/14_therapeutic/therapeutic_aggregate.tsv` | **Genome-recovery class (complete/draft/partial) + features** |
| `reports/13_compare/{sample}/compare_clusters.tsv` | Redundancy clusters + cocktail representatives |
| `final/{sample}/00_SUMMARY/SUMMARY.md` | Hand-off summary: candidate table + reconciled-genome groups |
| `final/{sample}/reconciled_genomes/G*_fragments.fasta` | Contigs of one fragmented genome (separate, unordered records) |
| `reports/provenance.tsv` | Tool + database versions for the run |

---

## CLI Reference

```
phageflow [OPTIONS] COMMAND [ARGS]

Commands:
  qc            Quality control and trimming (fastp + FastQC + MultiQC)
  host-removal  Remove host reads (bwa-mem2 or Kraken2)
  assembly      De novo assembly (SPAdes + MEGAHIT + cd-hit-est)
  coverage      Coverage profiling (CoverM)
  rescue-signals  Orthogonal genome-rescue signals (DTR/ITR, GC-skew, graph, CV)
  viral-id      Viral identification (geNomad)
  quality       Genome quality and selection (CheckV)
  annotate      Functional annotation (Pharokka)
  resistance    AMR + virulence + ACR + defense screening
  lifestyle     Lytic vs temperate prediction (PhaStyle + integrase)
  taxonomy      ICTV genus/species classification (taxmyPHAGE)
  counterdefense  Anti-defense arsenal prediction (dbAPIS + HMMER)
  rbp           Receptor-binding proteins & depolymerases
  therapeutic   Genome synthesis — recovery class + feature report
  compare       Inter-candidate comparative genomics (cocktail design)
  run           Execute full pipeline for one or more samples
  bundle        Collect each candidate's final outputs into final/ (one folder/phage)
  bench         Rescue-score benchmark + isotonic calibration vs ground truth
  download-databases  Download all reference databases + write user config
  config        Copy default config.yaml template
  init          Initialise a new project directory
  manifest      (Re)build the run-level candidates manifest
  status        Show per-sample / per-module progress
  provenance    Record tool + database versions (reproducibility)

Options (all commands):
  -c, --config       Path to config.yaml [default: config/config.yaml]
  -w, --workdir      Pipeline working directory
  -o, --output-dir   Base output directory (defaults to PROJECT with --project)
  --reports-dir      Override reports directory
  -t, --threads      CPU threads [default: auto 90% of logical CPUs]
  --force            Force re-run even if outputs exist

Options (run only):
  --r1               R1 FASTQ path (repeatable for multiple samples)
  --r2               R2 FASTQ path (repeatable for multiple samples)
  --raw-dir          Directory to scan for paired FASTQ files
  --accessions       NCBI genome accession(s) for host removal (comma-separated)
  --host-file        Local host FASTA or folder of FASTAs
  --from-module      Resume from module: qc|host-removal|assembly|coverage|
                     rescue|viral-id|quality|annotate|resistance|lifestyle|
                     taxonomy|counterdefense|rbp|compare|therapeutic
  --rescue/--no-rescue  Run the genome-rescue signals step (default: on)
```

---

## Project Status, Testing & Roadmap

### What is implemented and validated

All 14 modules are implemented and wired into the `run` orchestrator with
per-candidate error isolation, `--from-module` resume, and a
`pipeline_status.tsv` tracker. A full run ends by writing the run-level
candidates manifest and the curated per-phage `final/` bundle (`phageflow
bundle`). The Python layer is continuously validated:

| Check | Status |
|-------|--------|
| Unit + parser tests (`pytest`) | ✅ 266 passing |
| Lint (`ruff`) | ✅ clean |
| Module imports / byte-compile | ✅ 20/20 modules |
| CLI wiring (every subcommand `--help`) | ✅ 24/24 commands |
| Config ↔ bundled YAML drift guard | ✅ all sections |

> **End-to-end runs** require the external bioinformatics tools and reference
> databases (geNomad, SPAdes/MEGAHIT, CheckV, Pharokka, blastn, HMMER, …).
> Install them with the provided `environment.yml` and run on a machine with the
> databases in place; the unit suite above does **not** need any tool or DB.

### Required vs optional tools (graceful-skip matrix)

The backbone runs on a minimal tool set; optional tools enrich the output and
are **auto-skipped with a warning** when absent, never aborting the pipeline.

| Module | Hard requirement | Optional (auto-skip) |
|--------|------------------|----------------------|
| 01 QC | `fastp` | FastQC, MultiQC |
| 02 Host removal | bwa-mem2 **or** Kraken2 | — |
| 03 Assembly | MEGAHIT, cd-hit-est | SPAdes (second assembler) |
| 04 Coverage | CoverM | — |
| 05 Viral ID | geNomad | — |
| 06 Quality | CheckV | blastn, minimap2 (coverage validation) |
| 07 Annotation | Pharokka | — |
| 08 Resistance | — (parses Module 07) | — |
| 09 Lifestyle | — | PhaStyle (ProkBERT) |
| 10 Taxonomy | — | taxmyPHAGE |
| 11 Counter-defense | — | hmmsearch + dbAPIS |
| 12 RBP/depolymerase | — (parses Module 07) | hmmsearch + PhageRBPdetect HMMs |
| 13 Compare | — | blastn (needs ≥2 candidates) |
| 14 Genome synthesis | — (pure synthesis) | — |

### Known limitations

- **Module 14 is a bioinformatic summary, not decision support** — it reports a
  genome-recovery class and genome features; lysogeny and host range must be
  confirmed experimentally before any downstream use.
- **geNomad is the sole viral identifier.** VirSorter2 was removed (it needs a
  dedicated conda environment and only re-confirms identification without
  improving genome recovery). `viral_confidence` is now derived from the geNomad
  score tier (main → high, rescued → medium).
- **Module 13 similarity** is a VIRIDIC-style re-implementation (aligned
  identity via blastn) for *within-sample* redundancy/cocktail reasoning — it is
  not a substitute for ICTV placement (use Module 10, taxmyPHAGE).
- **PhaStyle pins part of the HuggingFace stack**: it needs prokbert 0.0.48 and
  transformers 4.56–4.x (see Module 09). PhaBOX2/PhaTYP was dropped because its
  2024 code is incompatible with the current PyTorch/transformers stack and
  could not share the main environment.
- **Structure-based annotation (Phold) was removed**: its ProstT5 inference step
  segfaults on the current bleeding-edge PyTorch/transformers stack (both CPU and
  GPU). Module 07 is Pharokka-only; anti-CRISPR / defense / toxin-antitoxin
  signals in Module 08 are therefore PHROG-keyword approximations (lower
  sensitivity than a dedicated structural search).

### Genome rescue — multi-evidence signals (experimental, short-read-only)

PhageFlow is developing a **packaging-aware multi-evidence genome-rescue**
method for recovering complete, high-quality phage genomes from short-read-only
assemblies — the regime where single-signal tools leave genomes fragmented or
ambiguously "complete". The approach integrates several **orthogonal** signals
that fail for different reasons, so their agreement is far stronger evidence
than any one tool's score.

This subsystem **runs by default** as the `rescue` step of `phageflow run`
(right after coverage, module 04), and is also exposed standalone as
`phageflow rescue-signals`. In a full run it reuses the contigs + SPAdes graph
from assembly and the coverage TSV/BAM from module 04, is non-fatal and
self-skipping, and can be turned off with `run --no-rescue`. The native
**measurement layer**: for every contig it reports the signals below, with no
new dependency and no dedicated environment (pure Python — no Gurobi, unlike
graph-based tools such as Phables):

| Signal | Source | Evidence of |
|---|---|---|
| Terminal repeat (DTR / ITR) | contig sequence | complete / circular (DTR) or complete linear (ITR) genome |
| GC-skew two-domain coherence | contig sequence | single origin/terminus organisation of a complete genome |
| Assembly-graph topology | SPAdes GFA (`assembly_graph_with_scaffolds.gfa`) | circular genome surviving as a closed graph component (contig path closes) |
| Coverage uniformity (CV) | Module 04 (CoverM) | even depth of a well-assembled single genome |
| Packaging terminus (read-start pileup) | persisted BAM | fixed *cos*/*pac*/DTR terminus of a complete, correctly-packaged genome (PhageTerm-style) |
| Paired-end fragment linkage | persisted BAM | two contigs that are parts of one molecule (input to fragment reconciliation) |

The last two are read-level signals. Module 04 now persists the alignment that
CoverM already computes (`--bam-file-cache-directory`, then sorted + indexed via
`samtools` — no second mapping), and `rescue-signals` consumes it when present.
The read-start pileup (τ = top start position / uniform expectation) follows
PhageTerm (Garneau et al. 2017, Sci Rep 7:8292); the paired-end linkage counts
read pairs bridging two contigs and is written to a separate
`{sample}_fragment_links.tsv`. Both degrade gracefully: if the BAM or `samtools`
is absent, those columns are `NA` and the other signals are unaffected.

**Evidence integration — confidence score and completeness class.** The six
orthogonal signals are combined per contig with a transparent **noisy-OR**
(`confidence = 1 - Π(1 - pᵢ)` over the signals that fired, where each `pᵢ` is a
literature-informed evidence strength, e.g. DTR 0.85, graph-circular / ITR 0.70,
terminus 0.60, GC-skew / coverage 0.30). A completeness class — `complete`,
`high-quality`, `partial`, `fragment` — is assigned from the confidence *and*
whether a structural/terminal signal is present, so two weak supporting signals
alone cannot label a contig complete. Written to `{sample}_rescue_scored.tsv`
with the full rationale.

The per-signal strengths stay literature-informed priors (not fitted). On top of
them, a **`calibrated_confidence`** column reports the raw confidence mapped
through a monotone isotonic curve fit on the synthetic benchmark
(`rescue/calibration.py`), turning the score into an empirical completeness
probability — e.g. the ~0.30 supporting-signal floor calibrates to ~2 %, while
≥ 0.9 calibrates to ~100 %. The raw confidence and the completeness class are
unchanged; the calibration is a reported layer, regenerated by
`phageflow bench` (`benchmark_calibration_curve.tsv`).

**Fragment reconciliation (Gurobi-free).** Contigs that paired-end reads link
across breakpoints are grouped into candidate genomes with **networkx**:
connected components become reconciliation groups whose shape gives the
arrangement — a closed cycle → *circular*, a simple path → *linear* (*pair* for
two contigs), anything branching → *branching* (reported without an order for
review). This is the short-read, optimiser-free counterpart to the graph step
of Phables (which needs the proprietary Gurobi solver). Written to
`{sample}_reconciliation.tsv` (members, structure, total length, support,
confidence).

**Packaging-strategy classification (descriptive).** The same read-start pileup
also carries the *shape* of the terminus, which reflects the phage's DNA
packaging strategy (Casjens & Gilcrease 2009). From the per-strand peaks alone,
`rescue-signals` classifies each contig short-read-only as **`cos`** (a
significant start peak on *both* strands flanking one junction — cohesive ends,
λ-like), **`pac`** (a peak on a *single* strand — directional / headful
*pac*-site packaging, the other end circularly permuted), or **`undetermined`**
(no significant terminus). A sequence **direct terminal repeat** overrides the
read call to **`DTR`** (terminally redundant / T7-like). This is written to its
own `{sample}_packaging.tsv` (final class + `read_class` + `terminal_repeat` +
per-strand τ/position so each call is auditable) and is **descriptive only**: it
does **not** feed the noisy-OR confidence, and the signals / scored tables are
unchanged by it. The peak-significance thresholds and the cohesive-end
co-location window are v0 heuristics, to be calibrated by the simulation
benchmark.

```bash
phageflow rescue-signals --project my_run --sample-id uce01
# → work/rescue_signals/uce01/uce01_rescue_signals.tsv  (per-contig, Figure-1 table)
#   work/rescue_signals/uce01/uce01_packaging.tsv       (packaging strategy)
#   reports/rescue_signals/uce01/rescue_signals_summary.tsv
```

The module is **read-only** with respect to the pipeline: it consumes the
assembly (03) and coverage (04) outputs and never alters the contig set, so it
is safe to run at any time (and runs automatically on every `phageflow run`).
The raw signals, the calibrated rescue-confidence score, fragment reconciliation
and the packaging classification described above are all produced in a single
pass.

**Benchmark / calibration (`phageflow bench`).** A harness calibrates and
validates the rescue score against ground truth: it synthesises genomes with
known completeness/packaging, simulates Illumina reads (InSilicoSeq / ART) and
assembles them with SPAdes (or, with no tools installed, fragments the genomes
deterministically), scores the resulting contigs, and reports calibration
(Brier, AUROC, reliability bins, isotonic recalibration) vs the known labels.

In assembly mode the benchmark is *faithful* — it exercises all six rescue
signals through the same evidence the pipeline uses on real data, not the known
truth. Circular genomes are simulated from an origin-spanning template so the
assembler closes them and the **graph-circular** signal fires; the simulated
reads are then realigned to the assembled contigs (`bench/mapreads.py`,
bwa-mem2 → sorted BAM) and the **terminus τ** and **coverage-CV** signals are
derived from that BAM — exactly as Module 04 + Module RS derive them in a run.
The aligner is detected and skippable: without bwa-mem2/samtools the benchmark
still runs, reporting those two read-level signals as absent.

The panel is 12 ground-truth genomes (~5–60 kb) spanning both topologies and
all packaging strategies, including circular genomes with no terminal repeat so
graph-circularity is exercised on its own. `--replicates N` pools N independent
seeded draws into one calibration set (each row tagged by `seed`), large enough
to fit a reliability curve without overfitting.

```bash
phageflow bench --project my_run                      # auto: assembly if tools present
phageflow bench --project my_run --replicates 5       # pool 5 seeded draws (calibration)
phageflow bench --project my_run --mode fragment      # no external tools (CI-style)
phageflow bench --project my_run --no-figures         # skip the PNG rendering step
# → work/benchmark/rescue/benchmark_scores.tsv  (+ calibrated_confidence column),
#   benchmark_calibration.tsv, benchmark_reliability.tsv, benchmark_isotonic.tsv,
#   benchmark_calibration_curve.tsv  (the adopted isotonic anchors),
#   figures/{fig_reliability,fig_roc,fig_confidence_by_class,fig_calibration_curve}.png
```

**Adopted calibration.** On the 12-genome × 5-seed assembly benchmark
(n = 528 contigs, 67 complete) the raw noisy-OR confidence *ranks* completeness
well (**AUROC ≈ 0.91**, **Brier ≈ 0.10**) but is not a probability: the
supporting-signal floor reads 0.30 where only ~2 % are truly complete. The
monotone isotonic curve fit on that benchmark (`benchmark_calibration_curve.tsv`)
is adopted as the `calibrated_confidence` layer (`rescue/calibration.py`) and maps
the raw score to an empirical completeness probability (0.30 → ~0.02,
≥ 0.9 → ~1.0). It is deterministic and reproducible across runs; `phageflow bench`
also renders four publication figures (reliability, ROC, confidence-by-truth,
and the adopted curve) into `figures/`. The curve should be **re-adopted** from a
combined synthetic + real-data run (`rescue.calibration.load_curve()`, no code
change) once real samples are in hand.

### Roadmap / pending work

Planned, not yet implemented — each awaits explicit go-ahead:

- [x] **Rescue signals integrated into the default `run`** — the whole
  subsystem now executes automatically as the `rescue` step after coverage on
  every `phageflow run` (writing `reports/rescue_signals/<sample>/`), with a
  `--no-rescue` escape hatch; `rescue-signals` remains as a standalone entry
  point. *Next:* surface `calibrated_confidence` directly in the Module 14
  genome synthesis.
- [x] **Rescue signals v0** — native, orthogonal DTR/ITR + GC-skew +
  assembly-graph circularity + coverage-CV measurement (`rescue-signals`).
- [x] **Read-level packaging signal** — persist the Module 04 alignment (BAM)
  and add a native PhageTerm-style read-start/termini pileup and paired-end
  fragment linkage.
- [x] **Rescue-confidence score** + evidence integration (noisy-OR) and
  Gurobi-free fragment reconciliation (networkx) on top of the signals table.
- [x] **Packaging-strategy classification** — descriptive `cos`/`pac`/`DTR`/
  `undetermined` call per contig from the read-start pileup shape
  (`{sample}_packaging.tsv`); not scored.
- [x] **Rescue benchmark harness** (`phageflow bench`) — simulate → assemble →
  rescue → score against ground truth, with an adopted calibration layer.
  - [x] dependency-free scaffold (`phageflow/bench/`): synthetic ground-truth
    genomes, a fragmenter with known completeness labels, a read-start (SAM)
    simulator, and calibration metrics (Brier, AUROC, reliability bins, isotonic
    recalibration) — the whole loop runs in CI with no external tool.
  - [x] end-to-end runner: real Illumina read simulation (InSilicoSeq / ART) +
    SPAdes assembly per genome, reads realigned to the contigs so all six signals
    are exercised faithfully, scored and evaluated vs ground truth; falls back to
    deterministic fragmentation when the simulators/assembler are absent.
  - [x] 12-genome × 5-seed panel + **adopted isotonic `calibrated_confidence`**
    layer (AUROC ≈ 0.91, Brier ≈ 0.10) and publication figures (`--figures`).
  - [ ] comparator runs (metaviralSPAdes + CheckV; Phables optional) for the
    head-to-head table, and re-adoption of the curve on combined real + synthetic
    data.

- [ ] **iPHoP host prediction** — evaluated and **deferred**: its Bioconda
  recipe pins Python 3.8 + scikit-learn 0.22 + TensorFlow 2.7 and its models are
  pickled with that sklearn, so it cannot share PhageFlow's environment
  (Python 3.11, scikit-learn 1.x) without a dedicated conda env — which is a
  deliberate non-goal — and its database exceeds 100 GB. Would only be added as
  the *final* module, in an isolated env, on explicit request.
- [ ] **metaviralSPAdes in Module 03** for metagenome/virome samples, alongside
  the current MEGAHIT + SPAdes union.
- [ ] **Read-backed assembly reconciliation** — use Module 04 coverage to
  arbitrate between the SPAdes and MEGAHIT assemblies per contig.
- [ ] **Vclust** as a scalable alternative to the blastn comparison in Module 13
  for large candidate sets.
- [ ] **Multi-evidence consensus layer ("Nivel A")** — a run-level synthesis that
  combines viral_confidence, quality tier, lifestyle and taxonomy into a single
  ranked candidate table.
- [x] **`download-databases` wiring** for the optional HMM DBs — both dbAPIS
  (Module 11) and PhageRBPdetect (Module 12, `--phagerbpdetect`) now install in
  one command and auto-write their config path. Both reuse `hmmsearch`, already a
  dependency, so neither adds a tool or environment.

**Annotation-improvement options (evaluated, not default)** — each would enrich
Module 07's functional annotation of hypothetical proteins but needs heavier
dependencies than the "no dedicated env / no broken deps" rule allows by default;
candidates for an opt-in, isolated-env add on explicit request:

- [ ] **Phold** (Bouras et al.) — structure-based annotation via the ProstT5
  protein language model + Foldseek against a structural database. Markedly
  improves hypothetical-protein annotation over sequence-only PHROGs, but pulls in
  ProstT5 + Foldseek and a multi-GB structural DB (GPU strongly recommended).
- [ ] **Phynteny** (Grigson et al.) — assigns function to Pharokka's remaining
  hypothetical proteins from **gene synteny** (a deep-learning model over PHROG
  gene order). Lighter than Phold but ships a TensorFlow/Keras model that can
  clash with the pinned ML stack; would run as an optional post-Pharokka step.
- [ ] **iPHoP host prediction** — see the deferred note above (dedicated env +
  >100 GB DB); would be the final module, isolated env, on explicit request.

---

## Scientific Basis

**No composition assumptions before Module 05**
Modules 01–03 treat reads as unknown composition. The non-host fraction may be viral,
plasmid, bacterial (residual), or chimeric. Viral identification is performed after
assembly, not before — this ensures that even highly divergent phages with no database
reference are assembled and passed to geNomad for classification.

**bwa-mem2 permissive parameters for host removal**
Default BWA parameters are optimised for variant calling (high specificity). Host removal
requires high sensitivity — divergent host strains that default parameters miss will
appear as false non-host signal. Parameters `-A 1 -B 2 -O 2,2` lower the mismatch/gap
penalties to capture divergent host sequences (Schmieder & Edwards 2011).

**SPAdes standard mode over --isolate**
`--isolate` is optimised for single high-coverage isolates and discards low-coverage
contigs. Mixed phage preparations or metagenomes may contain multiple viral genomes at
variable coverage. Standard mode preserves low-coverage contigs and performs comparably
on dominant high-coverage genomes (Bankevich et al. 2012).

**blastn for dereplication of large viral genomes**
mash k-mer sketches compare k-mer content between sequences. Non-overlapping fragments
of the same circular genome have disjoint k-mer content → mash reports high distance
even at 100% identity. blastn all-vs-all with cumulative multi-hit coverage correctly
identifies these as the same genome.

**Circular rotation detection**
SPAdes and MEGAHIT may assemble the same circular genome with different start positions.
Both assemblies are 100% identical but produce two BLAST hits (each covering ~50% of
the query) rather than one hit at 100% coverage. PhageFlow detects this by summing
all aligned bases between a pair and checking if cumulative coverage ≥ 90% at ≥ 95%
identity.

**Pharokka-only annotation**
Module 07 relies on Pharokka's PHROG classification (PHANOTATE/prodigal-gv gene
calling + MMseqs2 + PyHMMER). Structure-based re-annotation (Phold: ProstT5 3Di +
Foldseek) was removed because the ProstT5 inference step segfaults on the current
bleeding-edge PyTorch/transformers stack on both CPU and GPU. Pharokka's PHROG
annotation is a complete, citable basis on its own (Bouras et al. 2023).

**AMR/virulence screening (sequence) + PHROG approximation (ACR/defense/TA)**
AMR and virulence are screened from Pharokka's sequence-based CARD/VFDB hits
(reported at MEDIUM confidence). Anti-CRISPR, defense/anti-defense and
toxin-antitoxin signals are approximated from Pharokka's PHROG host-takeover
category and product keywords (LOW confidence). This is lower sensitivity than a
dedicated structural search; the dedicated-tool references are AcrFinder (Yi et
al. 2020), DefenseFinder (Tesson et al. 2022) and NetFlax (Ernits et al. 2023),
each of which would require a dedicated environment.

---

## References

- Al-Shayeb B et al. (2020) Clades of huge phages from across Earth's ecosystems. *Nature* 578:425
- Bankevich A et al. (2012) SPAdes: a new genome assembly algorithm. *J Comput Biol* 19:455
- Boeckaerts D et al. (2021) Predicting bacteriophage hosts based on sequences of annotated receptor-binding proteins. *Sci Rep* 11:1467
- Bondy-Denomy J et al. (2013) Bacteriophage genes that inactivate the CRISPR/Cas bacterial immune system. *Nature* 493:429
- Bouras G et al. (2023) Pharokka: a fast scalable bacteriophage annotation tool. *Bioinformatics* 39:btac776
- Camargo AP et al. (2023) Identification of mobile genetic elements with geNomad. *Nat Biotechnol* 41:1783
- Chen S et al. (2018) fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34:i884
- Colomer-Lluch M et al. (2011) Bacteriophages carrying antibiotic resistance genes in human feces. *Antimicrob Agents Chemother* 55:4247
- Ernits K et al. (2023) The structural basis of hyperpromiscuity in a core combinatorial network of type II toxin-antitoxin systems (NetFlax). *Proc Natl Acad Sci* 120:e2305393120
- Fu L et al. (2012) CD-HIT: accelerated for clustering next-generation sequencing data. *Bioinformatics* 28:3150
- Head SR et al. (2014) Library construction for next-generation sequencing. *Biotechniques* 56:61
- Heinzinger M et al. (2023) Bilingual language model for protein sequence and structure. *Bioinformatics* 39:btad436
- Holtgrewe M et al. (2013) Mason: a read simulator for second generation sequencing data. *PLoS ONE* 8:e61458
- Li D et al. (2015) MEGAHIT: an ultra-fast single-node solution for large and complex metagenomics assembly. *Bioinformatics* 31:1674
- McNair K et al. (2019) PHANOTATE: a novel approach to gene identification in phage genomes. *Bioinformatics* 35:4537
- Millard A et al. (2025) taxMyPhage: automated taxonomy of dsDNA phage genomes at the genus and species level. *PHAGE* 6:5
- Nayfach S et al. (2021) CheckV assesses the quality and completeness of metagenome-assembled viral genomes. *Nat Biotechnol* 39:578
- Pawluk A et al. (2016) Naturally occurring off-switches for CRISPR-Cas9. *Cell* 167:1829
- Prjibelski A et al. (2020) Using SPAdes de novo assembler. *Curr Protoc Bioinf* 70:e102
- Roux S et al. (2019) Minimum information about an uncultivated virus genome (MIUViG). *Nat Biotechnol* 37:29
- Schmieder R & Edwards R (2011) Fast identification and removal of sequence contamination from genomic and metagenomic datasets. *PLoS ONE* 6:e17288
- Shimoyama Y (2022) pyGenomeViz: a genome visualization python package for comparative genomics. *bioRxiv* 2022.11.24.517870
- Stanley SY & Maxwell KL (2018) Phage-encoded anti-CRISPR defenses. *Annu Rev Genet* 52:445
- Tesson F et al. (2022) Systematic and quantitative view of the antiviral arsenal of prokaryotes (DefenseFinder). *Nat Commun* 13:2561
- Turner D et al. (2021) Abolishment of morphology-based taxa and change to binomial species names. *Arch Virol* 166:2633
- van Kempen M et al. (2024) Fast and accurate protein structure search with Foldseek. *Nat Biotechnol* 42:243
- Wick R et al. (2021) Assembling the perfect bacterial genome using Oxford Nanopore and Illumina sequencing. *Genome Biol* 22:241
- Wood DE et al. (2019) Improved metagenomic analysis with Kraken 2. *Genome Biol* 20:257
- Yi H et al. (2020) AcrFinder: genome mining anti-CRISPR operons in prokaryotes and their viruses. *Nucleic Acids Res* 48:W358
- Yutin N et al. (2018) Discovery of an expansive bacteriophage family that includes the most abundant viruses from the human gut. *Nat Microbiol* 3:1145

---

## License

MIT © 2025 Cabezas-Mera et al. — see [LICENSE](LICENSE).
