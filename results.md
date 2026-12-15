# PhageFlow — Phase 2: results on real samples

Record of findings from applying the full pipeline to real Illumina reads,
sample by sample. Living document: updated as each sample progresses.

- **Pipeline**: PhageFlow v1.0.0 (with rescue enabled by default — PR #52 — and
  silent Pharokka annotation on fragments — PR #53)
- **Compute machine**: victus (conda env `phageflow`)
- **Phase 2 start**: 2026-12-09
- **Working mode**: execution on victus, findings recorded here.

> Note: this repository is public. Real-sample findings are recorded here by
> explicit team decision.

---

## Environment and databases

Verified on victus (databases under `~/phageflow_databases`,
config at `~/.config/phageflow/config.yaml`).

| Database | Status | Version / note |
|---|---|---|
| CheckV | ✅ installed | checkv-db-v1.5 |
| geNomad | ✅ installed | — |
| Pharokka | ✅ installed | DB v1.8.0 (`all_phrogs.h3m` + `phrogs_profile_db` + CARD + VFDB) |
| taxmyPHAGE | ✅ installed | — (optional, Module 10) |
| dbAPIS | ✅ installed | `dbAPIS.hmm` (optional, Module 11) |
| PhaStyle | ✅ installed | repo + local model (optional, Module 09) |
| Kraken2 | ✅ installed | **Standard-16** (capped 16 GB, release 20261022; archaea+bacteria+viral+plasmid+human, +Bracken) at `~/phageflow_databases/k2_db` |
| RBP HMMs (PhageRBPdetect) | ⬜ optional | install with `phageflow download-databases --phagerbpdetect` (Module 12; uses hmmsearch, already installed) |

**Environment notes**
- Kraken2 already installed: enables the Kraken2 host-removal mode and the Level A
  contamination diagnostic (advisory). In purified phage preparations, `>80 %`
  *unclassified* reads are expected (phage reads are absent from the bacterial DB
  → they are retained); this is normal behaviour, not a failure.
- The config key `phold:` is obsolete (Phold was removed from the pipeline); it is
  ignored and requires no action.

---

## Host references

| Group | Species | NCBI accessions (bwa-mem2 host removal) |
|---|---|---|
| UCE | *Klebsiella pneumoniae* ST258 | GCF_000598005.1 (NJST258_1), GCF_000597905.1 (NJST258_2), GCF_000240185.1 (HS11286) |
| UISEK MRSA | *Staphylococcus aureus* | GCF_000013465.1 (USA300_FPR3757), GCF_000009645.1 (N315) |
| UISEK *E. faecalis* | *Enterococcus faecalis* | GCF_000007785.1 (V583), GCF_000172575.2 (OG1RF) |

All verified as "Complete Genome" in NCBI datasets.

---

## Execution plan

1. **UCE 01–04** with host ST258 (bwa-mem2 by accessions) — re-run with the new
   pipeline (rescue by default + Pharokka fix).
2. **UCE 01–04** in **Kraken2** mode (no accessions) — control for the alternative
   host-removal mode.
3. **UISEK 01–04** (MRSA / *E. faecalis*).

> Status: UCE 01–04 (bwa-mem2 + Kraken2) and UISEK 01–04 captured with real
> metrics. Phase 2 series complete.

---

## Samples

### UCE 01 — host ST258  ·  bwa-mem2 vs Kraken2 comparison

Fresh re-run with the current pipeline, running **both host-removal modes** on the
same sample to compare them directly.

- **Recovery class**: **complete** genome (100% completeness, DTR topology), genus
  *Taipeivirus* (*Ackermannviridae*), lytic lifestyle. A single candidate:
  `uce01_001`, 157,511 bp.

| Metric | bwa-mem2 (3 ST258 accessions) | Kraken2 (`k2_db`) |
|---|---|---|
| Reads after host removal | 297,175 · phage 98.96% · host 1.04% | 300,286 · phage 100% · host 0% |
| Host removed | 3,111 reads (+423 singletons) | 0 reads |
| Read composition (PR #58) | — | viral 0.00% · bacterial 0.00% · unclassified 99.96% |
| Level A (contamination) | 0.0% bacterial — OK | n/a (no mapping to host) |
| Assembled contigs | 10 (7 low cov.; median 4×) | 30 (27 low cov.; median 2×) |
| Viral contigs (Mod 05) | 2 (20.0%) | 2 (6.7%) |
| Final candidate | uce01_001 · 157,511 bp · 100% | uce01_001 · 157,511 bp · 100% |
| Depth / breadth / CV | 265× / 100% / 0.13 | 267× / 100% / 0.13 |
| Gene content | 241 CDS · 83 annot · 7 def · 1 anti-def · 9 RBP | identical |
| graph-circular (rescue) | 1 | 2 |

**Findings:**

- **The recovered genome is identical via both routes** → result robust to the
  host-removal mode (same length, completeness, coverage, topology, taxonomy and
  gene content).
- **Host removal does differ, by method sensitivity (not by the DB)**: bwa-mem2
  removes 1.04% host by mapping to the ST258 references and confirms a clean result
  (Level A = 0.0%). **Kraken2 removed ~0%**: the library is ~99% novel phage
  (*Taipeivirus*, absent from viral RefSeq) that correctly stays *unclassified*
  (99.96%), and the ≤1% residual host is not classified with confidence against the
  general DB. The `k2_db` is a **Standard-16** (capped at 16 GB) that **does contain
  bacteria** (93% of the DB, incl. *K. pneumoniae*) — k-mer classification is simply
  less sensitive for host removal than bwa-mem2 mapping to the exact strains.
- **Consequence**: host reads not removed in Kraken2 mode generated 3× more contigs
  (30 vs 10) and more low-coverage artifacts, but downstream filtering (geNomad +
  CheckV dereplication) discarded them; the final candidate was not contaminated.
- **Recommended mode for UCE**: **bwa-mem2 by accessions** (known host → strain
  mapping, more sensitive). Kraken2 here is effectively a no-op for host removal and
  only adds assembly noise; it is reserved for metagenomic / unknown-host samples,
  where its general DB (Standard-16) and the composition profile do add value.

### UCE 02 — host ST258

- **Host-removal mode**: bwa-mem2 (ST258 accessions). Known host → Kraken2 is not
  run (agreed policy).
- **Recovery class**: **complete** genome (100% completeness, DTR topology), genus
  *Taipeivirus* (*Ackermannviridae*), lytic. Single candidate `uce02_001`,
  157,511 bp.
- **Metrics**: QC 317,216 → 260,442 reads (82.1%); host removal 98.93% phage /
  1.07% host (Level A 0.0%); assembly 9 contigs (N50 157,417 bp); `uce02_001` at
  232×, breadth 100%, CV 0.14; 241 CDS (83 annotated), 7 defense systems, 1
  anti-defense, 9 RBP, 0 depolymerase, 0 AMR / virulence.
- **Rescue**: graph-circular 1, 2 DTR, 1 reconciliation group.
- **Identical to uce01** in length, gene content and taxonomy → same phage.

### UCE 03 — host ST258

- **Host-removal mode**: bwa-mem2 (ST258 accessions). Known host → no Kraken2.
- **Recovery class**: **complete** genome (100% completeness, DTR topology), genus
  *Taipeivirus*, lytic. Single candidate `uce03_001`, 157,511 bp.
- **Metrics**: QC 258,058 → 230,406 reads (89.3%); host removal 98.98% phage /
  1.02% host (Level A 0.0%); assembly 7 contigs (N50 157,395 bp); `uce03_001` at
  204×, breadth 100%, CV 0.14; 241 CDS (84 annotated), 7 defense systems, 1
  anti-defense, 10 RBP, 0 depolymerase, 0 AMR / virulence.
- **Rescue**: graph-circular 1, 1 DTR, 1 reconciliation group.
- **Identical to uce01/02** (same phage); minimal gene-calling differences
  (84 vs 83 annotated CDS; 10 vs 9 RBP) due to assembly rotation.

### UCE 04 — host ST258 (fragmented)

- **Host-removal mode**: bwa-mem2 (ST258 accessions). Host removal **clean**
  (QC 349,310 → 313,444; host removal 313,444 → 309,632 = 98.78% phage / 1.22%
  host, Level A 0.0%) → the fragmentation is **not caused by host**.
- **Recovery class**: **fragmented** — assembly of **492 contigs** (N50 6,329 bp;
  total 1.05 Mb ≈ 6.7× a 158 kb genome), 5 candidates (all `large-nd`, completeness
  13–39%), lytic, family *Ackermannviridae*.
- **Fragment reconciliation (Module 13)**: 2 reconstructed genomes — **G1** = 3
  fragments → combined completeness **95.8%** @ ~249× (uce04_001/002/003); **G2** = 2
  fragments → 26.9% @ ~23× (uce04_004/005).
- **Rescue**: graph-circular 0, 0 DTR, 13 reconciliation groups — the signal
  expected from a fragmented assembly.
- **It is the same phage as uce01–03**, broken into fragments by repeats that short
  reads cannot span. Recommended closure: long-read / hybrid sequencing.

### UCE 04 (Kraken2) — composition diagnostic

- **Host-removal mode**: Kraken2 (Standard-16, no accessions).
- **Read composition**: `Viruses 0.00% · Bacteria 0.00% · unclassified 99.97%`
  (12 viral taxIDs / 54 viral reads). **No bacterial contamination signal.**
- **Equally fragmented assembly**: 501 contigs, 1.08 Mb — practically identical to
  the bwa-mem2 mode (492 contigs, 1.05 Mb), with the **same fragment reconciliation**
  (G1 = 3 fragments → 95.7% @ ~251×; G2 = 2 fragments → 26.9% @ ~23×).
- **Diagnostic conclusion**: the fragmentation is **independent of the host-removal
  mode** and **not due to contamination** (neither ST258 host nor another bacterium —
  an abundant bacterial contaminant would have shown up in Standard-16). It is
  **intrinsic to the reads/assembly**: repeats that short reads cannot span, with
  hundreds of low-coverage viral contigs (possible intra-sample phage
  microdiversity). **Recommended closure: long-read / hybrid**, not a change of
  host removal or DB.
- **Operational DB confirmation**: Kraken2 assigned 12 viral taxIDs → the viral
  domain is present in Standard-16 (it does not appear in the summarized `inspect`
  because it is <0.6% of the total).

### UISEK 01 — MRSA

- **Host-removal mode**: bwa-mem2 (MRSA accessions: GCF_000013465.1,
  GCF_000009645.1). Clean: QC 1,566,728 → 1,407,080; host removal 97.90% phage /
  2.10% host (Level A 0.0%). Real WGS sample (1.4 M reads, 605 contigs).
- **3 distinct phages** (3 genera; Module 13: 3 species-level groups, 0 redundant):
  - `uisek01_001` — **Rosenblumvirus**, 17.3 kb, class **complete** (100%, ITR);
    lytic *uncertain* (PhaStyle 0.69, below the 0.7 threshold); 11/20 CDS; 0 AMR/vir/def.
  - `uisek01_002` — **Silviavirus** (*Herelleviridae*), 90.0 kb, class **partial**
    (66%); lytic (0.89); 51/143 CDS; 3 defense, 1 anti-defense, 4 RBP.
  - `uisek01_003` — novel/unclassified, 20.1 kb, class **partial** (53%);
    **temperate** (PhaStyle 0.88); 19/27 CDS; 1 anti-defense.
- **Genetic code 15 (CrAss-like)** detected and propagated to Pharokka — the
  pipeline adapts to the TAG→Gln recoding.
- 0 AMR / virulence in the 3 candidates.
- **Rescue**: ITR in 1 contig, graph-circular 0, 38 reconciliation groups.

### UISEK 02 — *E. faecalis*

- **Host-removal mode**: bwa-mem2 (*E. faecalis* accessions: GCF_000007785.1 V583,
  GCF_000172575.2 OG1RF). Clean: QC 1,922,380 → 1,318,630 reads (pass 68.6%,
  below the 75% threshold → flagged to review input quality; Q20 99.2%,
  Q30 98.8%, GC 50.2%); host removal 1,311,695 reads = **99.47% phage / 0.53% host**
  (Level A 0.2% bacterial — OK).
- **Recovery class**: **complete** genome — a **filamentous Inovirus**
  (*Inoviridae*, novel genus), ~6.5 kb, 100% completeness, DTR topology, **chronic**
  lifestyle (consistent with *Inoviridae* biology: filamentous extrusion without
  lysis; PhaStyle calls lytic 0.86–0.88 but integrase = NO and the module
  classifies it chronic).
- **Candidates → 1 genome (documented decision)**: Module 06 emitted 2
  `annotation_ready` candidates (6538 bp each), which are the reconstruction of the
  **same genome** by the two assemblers — `uisek02_001` = `SPAdes|NODE_64`,
  `uisek02_002` = `MEGAHIT|k127_268`. Direct comparison:
  - **skani ANI = 100.00%**, aligned fraction 100% / 100% in both directions.
  - **blastn**: 100% identity, 0 mismatches, full coverage (in 2 HSPs that wrap
    around the origin on the opposite strand → signature of a **rotated circular
    genome**).
  - In the first run, Module 06 dereplication did not merge them: its containment
    check evaluated coverage per alignment block, and a rotated/inverted circular
    splits into ≥2 blocks (e.g. 74% + 28%), each below the threshold. Module 13
    (blastn/ANI) did recognize them as 1 species group (representative =
    `uisek02_001`).
  - **Fixed in the pipeline (PR #71):** Module 06 now dereplicates by ANI with
    skani/Pyskani (MIUViG criterion: ANI ≥95%, aligned fraction ≥85%), which is
    invariant to rotation/strand, and the minimap2 fallback sums coverage across
    blocks. The `--force` re-run collapsed `2 → 1 candidate` automatically: only
    `uisek02_001` went to annotation and Module 13 no longer has a redundant pair to
    compare.
  - **Decision: 1 Inovirus is reported (`uisek02_001`, SPAdes); `uisek02_002` is its
    identical duplicate (MEGAHIT) and is discarded automatically.** `001` is the
    representative by completeness/length (dRep-style) and by marginally higher
    annotation (13 vs 12 CDS). PhaStyle lytic 0.88, integrase NO → chronic. (Note: in
    the representative there is an informational notice `CV=1.75 (>1.5) — uneven
    depth`, expected in *Inoviridae* due to rolling-circle replication; it does not
    affect the decision.)
- **Assembly**: 263 contigs (N50 166,846 bp; largest 516,795 bp; total 7.55 Mb —
  almost all non-viral contig discarded by geNomad); median coverage 18×, 2
  ultra-high-coverage contigs (possible concatemers), CheckV retained 3 viral.
- **Taxonomy**: family *Inoviridae* by geNomad (taxmyPHAGE did not resolve genus/
  species → novel_genus).
- 0 AMR / virulence / anti-defense / RBP / depolymerase in both candidates.
- **Rescue**: 26 molecules of 263 contigs (5 complete, 3 circular); 16 DTR,
  1 ITR; 4 reconciliation groups.
- **Recommendation**: confirm the chronic filamentous phenotype by microscopy/
  host-range. For downstream analyses / cocktail, use only `uisek02_001`.

### UISEK 03 — MRSA

- **Host-removal mode**: bwa-mem2 (MRSA accessions: GCF_000013465.1
  USA300_FPR3757, GCF_000009645.1 N315). Clean: QC 1,693,872 → 1,167,248 reads
  (pass 68.9%, below the 75% threshold → flagged to review quality; Q20 98.9%,
  Q30 98.5%, GC 46.3%); host removal 1,162,372 reads = **99.58% phage / 0.42%
  host** (Level A 0.2% bacterial — OK). Real WGS sample (1.17 M reads, 981
  NR contigs).
- **Diverse phage community — 6 candidates → ~5 distinct genomes.** Module 13
  separates them into **6 species-level groups** (maximum similarity between
  groups **2.1%** → genuinely distinct phages, not redundant), but fragment
  reconciliation joins `uisek03_004` + `uisek03_006` as **2 non-overlapping
  fragments of the same ~139 kb genome** (*Herelleviridae*, combined completeness
  69.7% @ ~10×):
  - `uisek03_001` — novel/unclassified, **193.2 kb**, class **complete** (100%);
    **temperate** (PhaStyle 0.77, integrase YES); 79/289 CDS; 4 defense, 1
    anti-defense, **6 RBP + 1 depolymerase** (only one with depol).
  - `uisek03_002` — novel/unclassified, 66.2 kb, class **complete** (100%);
    temperate (0.74, integrase YES); 31/88 CDS; 2 defense, 3 anti-defense, 1 RBP.
  - `uisek03_003` — novel/unclassified, 44.7 kb, class **high-quality** (100%);
    temperate (0.83, integrase YES); 32/95 CDS; 2 defense, 1 anti-defense, 2 RBP.
  - `uisek03_005` — novel/unclassified, 23.2 kb, class **partial** (37%);
    temperate (0.75, integrase NO); 18/34 CDS; 2 defense; **6 RBP**.
  - **Fragmented *Herelleviridae* genome** (`uisek03_004` + `uisek03_006`): 004
    = 73.5 kb partial (53%), lytic (0.90), 43/146 CDS, 6 tRNA, 4 defense, 2 RBP;
    006 = 23.8 kb (17%), lytic (0.99), 6/43 CDS. Combined ≈ 139 kb (69.7%).
- **Genetic code 15 (CrAss-like)** detected and propagated to Pharokka.
- **0 AMR / 0 virulence** in the 6 candidates.
- **RBP with PhageRBPdetect (Module 12)**: with the HMM profiles enabled, RBP
  detection rose in 3/6 candidates relative to Pharokka-only — 001 4→**6**,
  002 0→**1**, 003 1→**2** (004/005/006 unchanged). The HMMs recovered RBPs that
  the PHROGs had left as hypothetical; orthogonal evidence, no new dependencies
  (reuses hmmsearch from Module 11).
- **Taxonomy**: all novel_genus; 004 and 006 to family *Herelleviridae* by
  geNomad (taxmyPHAGE did not resolve).
- **Rescue**: 517 molecules of 981 contigs (6 complete, 4 circular); 25 DTR,
  2 ITR, 10 graph-circular; 60 reconciliation groups.
- **Assembly observation**: large and fragmented (981 contigs, 13.8 Mb;
  median 4×, 517 contigs <5×) → signal of a **mixture of several phages at low
  coverage**. Module 06 flagged 4 *Caudoviricetes* candidates summing 327 kb
  (possible redundant fragments), but ANI dereplication did **not** merge them
  because they do not overlap (distinct phages / non-overlapping fragments) —
  consistent with the 2.1% similarity from Module 13.
- **Recommendation**: for a cocktail, use one representative per genome (001, 002,
  003, 005 and the *Herelleviridae* 004/006 as a single one); close the fragmented
  *Herelleviridae* genome by long-read/hybrid; confirm the phenotype of the
  temperates (001/002/003, with integrase) before any use.

### UISEK 04 — *E. faecalis*

- **Host-removal mode**: bwa-mem2 (*E. faecalis* accessions: GCF_000007785.1
  V583, GCF_000172575.2 OG1RF). Clean: QC 1,570,796 → 1,167,778 reads (pass
  74.3%, just below the 75% threshold → flagged to review; Q20 99.1%, Q30
  98.7%, GC 50.0%); host removal 1,155,141 reads = **98.92% phage / 1.08% host**
  (Level A 0.3% — OK). Real WGS sample (1.17 M reads, 1,025 NR contigs).
- **3 distinct phages (4 candidates).** Module 13 groups into **3 species-level
  groups** (maximum similarity between distinct groups **0.2%**): `uisek04_002`
  ≡ `uisek04_003` are the **same Inovirus** (**ANI 100%**, 1 redundant):
  - `uisek04_001` — novel/unclassified, 41.0 kb, class **complete** (100%, DTR);
    **temperate** (PhaStyle 0.88, integrase YES); 36/76 CDS (47%); 2 defense, 3
    anti-defense, 1 RBP.
  - **Inovirus** (`uisek04_002` ≡ `uisek04_003`) — *Inoviridae* novel, 6.5 kb,
    class **complete** (100%, DTR); **chronic** (PhaStyle calls lytic 0.83/0.90
    but integrase NO + family *Inoviridae* → chronic); 9–10/13 CDS; 0 defense /
    anti-defense / RBP. Identical pair (reconstruction by the two assemblers).
  - `uisek04_004` — novel/unclassified, 67.7 kb, class **high-quality** (100%);
    temperate (0.87, integrase YES); 39/104 CDS (37%); 3 defense, 1 anti-defense,
    1 RBP.
- **Genetic code 15 (CrAss-like)** detected and propagated to Pharokka.
- **0 AMR / 0 virulence** in the 4 candidates.
- **Taxonomy**: all novel_genus; 002/003 to family *Inoviridae* by geNomad
  (taxmyPHAGE did not resolve). Dominant family in viral-ID: *Straboviridae*.
- **Rescue**: 747 molecules of 1,025 contigs (5 complete, 3 circular); 17
  DTR, 3 ITR, 7 graph-circular; 68 reconciliation groups.
- **Dereplication — methodological note (limitation detected and fixed):** in the
  original run Module 06 collapsed 1 redundant pair by ANI (5 → 4), **but it did
  NOT merge the identical Inovirus pair 002/003 (6.5 kb, ANI 100%) there** —
  only Module 13 (blastn) detected it. Root cause: with pyskani available, Module
  06 routes **all** genomes through skani, and skani subsamples markers in small
  genomes (<~10–20 kb), so for the Inovirus it does not report enough aligned
  fraction and the pair does not group. The small-genome path (minimap2/blastn,
  which does handle this) was bypassed when skani ran. **Fixed (PR #77, see
  Changelog):** after skani, a minimap2 pass is added over genomes
  `< _SMALL_GENOME_THRESH` (20 kb) and the clusters are merged monotonically.
  **Validated on re-run** (`--from-module quality --force`): Module 06 now reports
  `+ small-genome minimap2 pass (2 genome(s) <20 kb)` and collapses **5 → 3**
  (Module 13 ends with **0 redundant**). On the re-run the candidates are
  renumbered to 3 (001 = 41 kb, 002 = Inovirus 6.5 kb representative, 003 = 67.7 kb);
  the numbers 001/002≡003/004 above are from the original run.
- **Assembly observation**: large and fragmented (1,025 contigs, 7.9 Mb;
  median 2.5×, 788 contigs <5×) → mixture of several phages at low coverage,
  consistent with 3 complete genomes recovered on a noisy background.
- **Recommendation**: for a cocktail, use 001, the Inovirus (002/003 as one) and
  004; confirm the phenotype of the temperates (001/004, with integrase) and of
  the chronic one (Inovirus) before any use. (The 6.5 kb Inovirus is analogous to
  the one from uisek02 — both *E. faecalis*; confirm whether it is the same by ANI
  across samples.)

---

## UCE synthesis

- **The four UCE samples are the same phage**: same ~157.5 kb genome, genus
  ***Taipeivirus*** (*Ackermannviridae*), lytic, with equivalent gene content
  across uce01–03 (minimal gene-calling differences due to assembly rotation).
- **Complete recovery in uce01, uce02 and uce03** (100 % completeness, DTR
  topology, closed genome — graph-circular=1 in all three).
- **uce04 recovers the same phage but fragmented** (not biological diversity):
  fragment reconciliation (Module 13) reconstructs G1 = 95.7–95.8 % of a ~158 kb
  genome from 3 fragments. The fragmentation is **intrinsic to that sample's
  assembly and independent of the host-removal mode**: bwa-mem2 and Kraken2 give
  the same result (≈492 vs 501 contigs, same G1/G2 reconciliation) and the Kraken2
  composition rules out contamination (0 % bacterial). Recommended closure:
  **long-read / hybrid**.

---

## UISEK synthesis

Unlike UCE (a single phage species per sample), the UISEK samples are
**multi-phage lysates**: each recovers several distinct genomes.

| Sample | Host | Distinct genomes | Highlights |
|---|---|---|---|
| UISEK 01 | MRSA | 3 (3 genera) | *Rosenblumvirus* complete; *Silviavirus* (*Herelleviridae*) partial; novel temperate |
| UISEK 02 | *E. faecalis* | 1 | **Inovirus** 6.5 kb chronic (2 candidates → 1 by ANI dereplication) |
| UISEK 03 | MRSA | ~5 (6 candidates) | 4 novel + 1 fragmented *Herelleviridae* (004+006); +RBP by PhageRBPdetect |
| UISEK 04 | *E. faecalis* | 3 (4 candidates) | novel 41 kb temperate; **Inovirus** 6.5 kb chronic (002≡003); novel 67.7 kb |

- **Recurrence of the *E. faecalis* Inovirus** (6.5 kb, chronic) in uisek02 and
  uisek04 → confirm with cross-sample ANI whether it is the same species.
- **All UISEK candidates: 0 AMR / 0 virulence.**
- **Phenotype to confirm experimentally**: several temperates (with integrase) and
  the chronic Inoviruses — relevant before any downstream use.

---

## Public SRA datasets (gut metagenomes)

Test series downloaded from SRA (human gut viromes) used to develop and validate
the **metagenome mode** of the pipeline: no known host → **Kraken2** host removal
(no accessions), recruitment coverage breadth-only over a subsample, and the
output improvements (parallel annotation, per-tier bundle, `{id}-{taxon}` names,
provenance in `final/`). Unlike UCE/UISEK (isolates), here **dozens of distinct
phages** are expected per sample.

### ds5 — SRR22410878 (virome, Kraken2)

- **Host removal**: Kraken2 (no accessions) → `unclassified 100%`, 198,039 read
  pairs retained (phage=100% / host=0%). Metagenome inferred correctly.
- **Metrics**: QC 422,686 → 396,080 reads (93.7%; Q20/Q30 100%, GC 46.8%);
  assembly **28,765 NR contigs** (N50 608 bp, largest 95.8 kb) — fragmented,
  expected in a virome; viral-ID **526 viral contigs** (1.8%); **code 15
  (CrAss-like)** detected and propagated to Pharokka.
- **9 candidates** (complete=3, HQ=1, MQ=1, large-ND=4; 10 drafts, 7
  dereplicated, 500 discarded). All **novel** (taxonomy Unknown):
  - `ds5_001` 95.8 kb complete DTR **lytic**; `ds5_002` 70.5 kb complete DTR
    temperate (3 defense, 1 TA, 1 anti-defense); `ds5_003` 42.6 kb complete DTR
    temperate (1 defense, 3 anti-defense); `ds5_004` 59 kb HQ temperate;
    `ds5_005` 53.4 kb MQ lytic; `ds5_006`–`009` large-ND.
- **Reconciliation (Module 13)**: 9 distinct; **G1 = 3 fragments**
  (`ds5_005`+`ds5_007`+`ds5_009`) of a **~103 kb** genome, combined completeness
  **97.5%** @ ~87× → a single phage broken into fragments (not 3 phages).
- **0 AMR / 0 virulence** in the 9.
- **Use as a performance baseline**: serial annotation **~17 min** → parallel
  (3-way) **~12.5 min**, with **identical CDS counts** candidate by candidate
  (validation of the parallelization refactor, PR #89).

### ds4 — SRR4295175 (deep virome, Kraken2)

- **Host removal**: Kraken2 (no accessions) → `unclassified 100%`, 3,092,367
  read pairs retained (phage=100% / host=0%).
- **Metrics**: QC 7,122,940 → 6,184,734 reads (86.8%; PE300, 1.63 Gbp, GC 37.4%);
  assembly **11,596 NR contigs** (N50 3,386 bp, largest 188.9 kb); viral-ID
  **1,648 viral contigs** (14.2%); **code 15 (CrAss-like)** propagated.
- **73 candidates** (complete=25, HQ=23, MQ=21, large-ND=4; 65 drafts, 50
  dereplicated, 1,460 discarded). **First dataset with assigned taxa**:
  *Fahrevirus* (`ds4_002`), *Kehishuvirus* (`004`), *Jahgtovirus* (`005`),
  *Endlipuvirus intestinihominis* (`006`), *Microviridae* (`025`/`037`/`047`);
  the rest novel. Several large complete genomes (`ds4_001` 188.9 kb DTR).
- **Reconciliation (Module 13)**: 73 distinct, 0 redundant; **2 fragmented
  genomes** — **G1 = 16 fragments** of ~45 kb and **G2 = 4 fragments** of
  ~21 kb. ⚠️ Both with **combined completeness >100%** (G1 958.8%, G2 295.3%):
  a signal of **overlap or mixed strains** in the group, not a single clean
  genome — a limitation to keep in mind when interpreting this virome's groups.
- **0 AMR / 0 virulence** in the 73; several with defense / anti-defense / TA.
- **Rescue**: 9,323 molecules of 11,596 contigs (8 complete, 7 circular);
  1,243 reconciliation groups.
- **Use**: first virome to fully exercise the summary mode (73 candidates >
  threshold 12 → heartbeat in Module 07, ~1h35m parallel), the per-tier bundle and
  the names with real taxon (`ds4_002-Fahrevirus`, `ds4_025-Microviridae`).

---

## Genome rescue (orthogonal signals) — demonstration

The rescue subsystem (now on by default in `run`) cleanly distinguishes the
complete genome from the fragmented one:

| Sample | graph-circular | DTR / ITR | class `complete` | reconciliation groups |
|---|---|---|---|---|
| uce01 (complete) | **1** | 2 DTR | 2 | 2 |
| uce04 (fragmented) | 0 | — | — | 13 |
| uisek01 | 0 | 1 ITR | — | 38 |

- In **uce01** the assembly-graph circularity (graph-circular=1) + DTR confirm the
  closed complete genome.
- In **uce04** graph-circular=0 and 13 reconciliation groups reflect the fragmented
  state — exactly the signal the rescue is designed to capture.

---

## Incident log

- **Rescue integrated by default (PR #52).** The rescue signals
  (DTR/ITR, GC-skew, graph circularity, coverage CV, packaging terminus,
  PE linkage → calibrated noisy-OR confidence + reconciliation) now run
  automatically in every `phageflow run` (the `rescue` step after coverage),
  writing `reports/rescue_signals/<sample>/`. Escape hatch: `--no-rescue`.
- **Pharokka `--dnaapler` on fragments (PR #53) — resolved.** The double `WARN`
  (one generic `Non-zero exit (1)`, another with a command dump) on fragmented
  contigs without terminase was an **expected and already-handled** condition (the
  pipeline retries without reorienting). It is now probed with `check=False` and
  degraded to a single `INFO` note; the genome is annotated anyway, only the noise
  is removed.
- **Kraken2 `>80 %` unclassified** in purified phage preparations: expected
  (phage reads are absent from the bacterial DB → they are retained), not a failure.
- **PhageRBPdetect enabled (PR #74).** `download-databases --phagerbpdetect`
  installs the HMM profiles (reuses hmmsearch, no new env). Validated on
  uisek03: +RBP in 3/6 candidates (001 4→6, 002 0→1, 003 1→2).
- **Small-genome dereplication by ANI (uisek04) — resolved (PR #77).**
  Module 06 was not merging the identical Inovirus pair uisek04_002/003 (6.5 kb,
  ANI 100% per Module 13). Cause: with pyskani present, `_dereplicate`
  routed **all** genomes through skani and skipped the small-genome path
  (minimap2/blastn); skani subsamples markers at <~10–20 kb, so its aligned
  fraction for the Inovirus fell below the threshold (85%) and the pair did not
  group. Module 13 (blastn) did recognize them, so the final result was
  correct, but the collapse should happen in Module 06. **Fix applied**:
  after skani, a minimap2 pass over genomes `< _SMALL_GENOME_THRESH`
  (20 kb) and monotonic cluster merging with the `_merge_clusterings` helper (it
  only joins, never splits → it does not regress uisek02, whose pair skani already
  collapses). Clean degradation if minimap2 is missing (the skani result remains).
  400 tests (4 new). **Validated on victus** (uisek04 `--from-module quality
  --force`): Module 06 shows `+ small-genome minimap2 pass` and collapses **5 → 3**;
  Module 13 reports **0 redundant** and the pipeline finishes OK. The
  Caudoviricetes warning about 2 large non-overlapping candidates (001 + 003) is a
  different case —non-overlapping fragments of the same contig-set, separate
  species-level groups (similarity 0.2%)— that the pipeline correctly does not force
  to collapse.
