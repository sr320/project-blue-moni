# Blue Moni — plan

Drafted 2026-12-19. Blue Moni does for salmonids what
[White Whale](https://github.com/RobertsLab/project-white-whale) does for
*C. gigas* and [Red Whale](https://github.com/sr320/project-red-whale) does for
*C. virginica*: every public DNA methylation dataset, reprocessed from raw
reads with one pipeline, so studies can be compared. It differs from both in
one way that shapes everything else: it covers a family, not a species, so
comparison across species is a goal and not out of scope.

Nothing here has been run. Section 2 is a first survey, not the registry.

---

## 1. Goals

1. **The methylome within each species**: the landscape by tissue and life
   stage, from the base-resolution studies.
2. **The methylome across species**: which genes and regulatory regions keep
   their methylation state across salmonids, which have diverged, and how that
   follows the phylogeny and the salmonid whole-genome duplication (§5.2).
3. **Environment and tissue**: each study's contrasts re-derived with one
   shared model, then compared across studies and species within a theme
   (hatchery rearing, temperature, stress, disease, nutrition, life history,
   germline; §5.3).
4. **Methylation and gene expression**, in every study with paired RNA-seq.
5. **Paper replication**: each paper's claims tested against the re-derived
   results, as in both whale projects.

Not a goal: a pooled statement across chemistries, or a cross-species
comparison that mixes tissues. Species, lab, tissue and chemistry are mostly
confounded between studies, so cross-species results are made within one
tissue and one chemistry tier, and are reported per study unless three or more
studies support pooling (Red Whale's rule).

---

## 2. What public data exists

**First survey, 2026-12-19**: ENA runs under Salmonidae (taxid 8015) with
library strategy Bisulfite-Seq, MeDIP-Seq, MBD-Seq or MRE-Seq. It found
**47 studies, 1,655 runs, 11.3 TB of FASTQ**. White Whale's backlog is 4.5 TB
and Red Whale's is 0.6 TB. The study-level table is in
[registry/backlog.tsv](registry/backlog.tsv).

| Species | Studies | Runs | TB | Whole-genome | Reduced / targeted | Enrichment |
|---|---|---|---|---|---|---|
| *Salmo salar* | 18 | 589 | 3.64 | 4 | 13 | 1 |
| *Oncorhynchus kisutch* | 5 | 142 | 3.57 | 3 | 2 | 0 |
| *Oncorhynchus mykiss* | 16 | 571 | 2.42 | 6 | 9 | 1 |
| *Salvelinus fontinalis* | 1 | 114 | 0.76 | 1 | 0 | 0 |
| *Salmo trutta* | 1 | 8 | 0.44 | 1 | 0 | 0 |
| *Thymallus thymallus* | 1 | 104 | 0.32 | 0 | 1 | 0 |
| *Salmo* and *Salvelinus*, mixed | 2 | 54 | 0.08 | 0 | 2 | 0 |
| *Salvelinus alpinus* | 1 | 48 | 0.05 | 0 | 1 | 0 |
| *Coregonus clupeaformis* | 1 | 24 | 0.04 | 0 | 1 | 0 |
| *Oncorhynchus tshawytscha* | 1 | 1 | 0.01 | 0 | 0 | 1 |
| **Total** | 47 | 1655 | 11.32 | 15 | 29 | 3 |

The last three columns are a guess from the deposit's selection field and
the data per run (whole-genome if not a digest or capture and at least 4 GB
a run). No study's library type is confirmed yet. The full list:

| BioProject | Species | Runs | GB | Selection (deposit) | Layout | Year | Title (deposit) |
|---|---|---|---|---|---|---|---|
| PRJNA501856 | *Coregonus clupeaformis* | 24 | 41.3 | PolyA | single | 2019 | DNA methylation reprogramming, TEs derepression and postzygotic isolation of nas |
| PRJNA678281 | *Oncorhynchus kisutch* | 71 | 2336.8 | RANDOM | paired | 2021 | Coho Salmon WGBS |
| PRJNA667073 | *Oncorhynchus kisutch* | 8 | 663.0 | unspecified | paired | 2020 | Genotype-by-environment, stream and tank environments, transgenic and non-transg |
| PRJNA928760 | *Oncorhynchus kisutch* | 12 | 465.4 | unspecified | paired | 2023 | Transcriptome and whole genome methylation of coho salmon liver tissue under dif |
| PRJNA389610 | *Oncorhynchus kisutch* | 39 | 64.6 | Restriction Digest | single | 2017 | Parallel epigenetic modifications induced by hatchery rearing in a Pacific Salmo |
| PRJNA641939 | *Oncorhynchus kisutch* | 12 | 40.4 | PCR | paired | 2021 | Temporal genome-wide DNA methylation of post-smolt Pacific salmon challenged wit |
| PRJEB86744 | *Oncorhynchus mykiss* | 59 | 777.4 | RANDOM | paired | 2025 | Rainbow trout hepathic and hypothalamic methylomes |
| PRJEB102585 | *Oncorhynchus mykiss* | 14 | 322.1 | RANDOM | paired | 2026 | Triphenyl phosphate induces coordinated DNA methylation and gene expression chan |
| PRJEB60577 | *Oncorhynchus mykiss* | 48 | 304.3 | Reduced Representation | paired | 2023 | Effect of cryopreservation on DNA methylation in rainbow trout spermatozoa. |
| PRJNA525072 | *Oncorhynchus mykiss* | 100 | 201.2 | Reduced Representation | single | 2019 | Temporal dynamics of DNA methylation patterns in response to rearing juvenile st |
| PRJNA608677 | *Oncorhynchus mykiss* | 30 | 193.6 | 5-methylcytidine antibody | paired | 2020 | Differential DNA Methylation in Somatic and Sperm cells of Hatchery versus Wild  |
| PRJEB56697 | *Oncorhynchus mykiss* | 4 | 175.2 | unspecified | paired | 2023 | Rainbow trout sperm methylome analysis (versus muscle) and its sensitivity to re |
| PRJNA1027371 | *Oncorhynchus mykiss* | 12 | 118.4 | RANDOM | paired | 2024 | Epigenomic maps of the rainbow trout reveal epiQTL signatures of genetic selecti |
| PRJNA325786 | *Oncorhynchus mykiss* | 109 | 117.2 | Reduced Representation | single | 2017 | Characterization of genetic and epigenetic variation in hatchery and natural-ori |
| PRJNA263442 | *Oncorhynchus mykiss* | 18 | 36.6 | Reduced Representation | single | 2015 | Migration-related phenotypic divergence is associated with epigenetic variation  |
| PRJNA431930 | *Oncorhynchus mykiss* | 8 | 36.4 | other | paired | 2026 | Muscle atrophy in rainbow trout |
| PRJNA1120077 | *Oncorhynchus mykiss* | 17 | 31.7 | RANDOM | paired | 2024 | Remodeling of the Epigenetic Landscape in Rainbow Trout, Oncorhynchus mykiss, Of |
| PRJNA1122133 | *Oncorhynchus mykiss* | 6 | 30.9 | DNase | paired | 2024 | Transcriptomic and epigenomic responses to cortisol-mediated stress in rainbow t |
| PRJEB110863 | *Oncorhynchus mykiss* | 20 | 24.8 | RANDOM | paired | 2026 | Genome-wide DNA methylation profiling of fresh and cryopreserved sperm and deriv |
| PRJNA629594 | *Oncorhynchus mykiss* | 12 | 21.4 | Reduced Representation | single | 2020 | Parental selenium nutrition affects the one carbon metabolism and hepatic DNA me |
| PRJNA803611 | *Oncorhynchus mykiss* | 18 | 21.0 | Reduced Representation | single | 2024 | Mersel brain RRBS |
| PRJNA1016365 | *Oncorhynchus mykiss gairdneri* | 96 | 2.8 | Hybrid Selection | paired | 2024 | DNA methylation of two heat-stress genes in redband trout from constrasting ther |
| PRJNA281257 | *Oncorhynchus tshawytscha* | 1 | 7.7 | Reduced Representation | single | 2015 | Integration of Random Forest with population-based outlier analyses provides ins |
| PRJNA892473 | *Salmo salar* | 64 | 1190.9 | RANDOM | paired | 2023 | Rimouski River Atlantic salmon captive rearing epigenetics (F0 and F1) |
| PRJNA680707 | *Salmo salar* | 68 | 1135.5 | RANDOM | paired | 2020 | Environment-driven reprogramming of gamete DNA methylation occurs during maturat |
| PRJNA659747 | *Salmo salar* | 36 | 351.8 | RANDOM | paired | 2020 | Multitissue DNA methylome profiling during onset of salmon maturation |
| PRJEB64334 | *Salmo salar* | 53 | 252.0 | RANDOM | paired | 2024 | Multi-omics of host-gut microbiota interactions in healthy and parasitized farme |
| PRJEB60411 | *Salmo salar* | 27 | 144.6 | Reduced Representation | paired | 2023 | DNA methylation dynamics during smoltification in Salmo salar |
| PRJNA522369 | *Salmo salar* | 66 | 132.1 | Reduced Representation | paired | 2020 | Methylation of SRS infected Atlantic salmon (headkidney and liver) |
| PRJNA388534 | *Salmo salar* | 24 | 66.3 | Reduced Representation | paired | 2018 | EFFECTS OF EARLY LIFE STRESS ON THE EPIGENOME AND TRANSCRIPTOME OF ATLANTIC SALM |
| PRJNA509232 | *Salmo salar* | 17 | 65.9 | MBD2 protein methyl-CpG binding domain | paired | 2020 | DNA methyled enriched fraction of captive-reared and wild Atlantic salmon and th |
| PRJNA643144 | *Salmo salar* | 36 | 63.1 | Restriction Digest | single | 2021 | EpiFishGrowth Work Package 1 |
| PRJEB61229 | *Salmo salar; Salmo sp.; Salmo trutta* | 16 | 50.4 | Reduced Representation | paired | 2023 | Sperm quality parameters, fertilizing potential, metabolites, and DNA methylatio |
| PRJEB25637 | *Salmo salar* | 24 | 49.4 | Reduced Representation | single | 2018 | Contrasting effects of acute and chronic stress on the transcriptome, epigenome, |
| PRJNA642024 | *Salmo salar* | 27 | 42.5 | Restriction Digest | single | 2021 | NutrEpi Work Package 3 |
| PRJNA628740 | *Salmo salar* | 21 | 37.6 | Reduced Representation | single | 2020 | NutrEpi Work Package 1 (Atlantic Salmon Liver) |
| PRJNA680423 | *Salmo salar* | 18 | 32.9 | Restriction Digest | single | 2021 | NutrEpi Work Package 1 (Atlantic Salmon Gonad) |
| PRJNA642998 | *Salmo salar* | 20 | 31.0 | Restriction Digest | single | 2021 | NutrEpi Work Package 2 |
| PRJNA802599 | *Salmo salar; Salmo trutta; Salvelinus alpinus; Salvelinus umbla* | 38 | 25.7 | Reduced Representation | single | 2022 | Comparative analysis of genome-scale, base-resolution DNA methylation profiles a |
| PRJNA1003132 | *Salmo salar* | 15 | 19.9 | Reduced Representation | paired | 2023 | TS salmo salar |
| PRJNA992799 | *Salmo salar* | 24 | 17.0 | Reduced Representation | single | 2023 | Pyloric caeca methylome of Atlantic salmon |
| PRJNA642102 | *Salmo salar* | 48 | 4.8 | RANDOM | paired | 2021 | DNA methylation dynamics in Atlantic salmon (Salmo salar) challenged with high t |
| PRJNA1345345 | *Salmo salar* | 1 | 0.0 | Reduced Representation | paired | 2026 | Salmo salar Raw sequence reads (RRBS) |
| PRJNA1229465 | *Salmo trutta* | 8 | 442.5 | MF | paired | 2025 | Temperature-induced DNA methylation changes in brown trout |
| PRJEB45551 | *Salvelinus alpinus* | 48 | 50.8 | Reduced Representation | paired | 2022 | Salvelinus alpinus (Arctic charr) embryonic methylation profile. |
| PRJNA944546 | *Salvelinus fontinalis* | 114 | 758.7 | RANDOM | paired | 2024 | Selection and simulated climate-warming effects on Brook Charr sperm DNA methyla |
| PRJNA588748 | *Thymallus thymallus* | 104 | 323.0 | RT-PCR | paired | 2020 | Thymallus thymallus Raw sequence reads |

**RNA-seq in the same BioProject** (pairing to animals not yet checked):
PRJEB64334 (413 runs), PRJNA388534 (24), PRJEB102585 (18), PRJNA928760 (12),
PRJNA1003132 (10), PRJNA431930 (8), PRJNA667073 (8), PRJNA1122133 (6). Others
keep their RNA-seq in a sister project (PRJEB25637 with PRJEB25636).

**The survey is known to be incomplete.** A title search found studies it
missed because they are filed under another library strategy: PRJNA937312
(coho, hatchery and wild, RRBS), PRJNA803600 and PRJNA1337416 (Arctic charr),
PRJNA809196 (brook charr fry), PRJNA559821 and PRJNA658243 (*Coregonus
clupeaformis* and *C. lavaretus*), PRJNA662262 (isogenic Atlantic salmon),
PRJNA1189086 (rainbow trout crowding stress). Red Whale's sweep found two of
its eight studies this way. EM-seq filed as WGS, and Nanopore or PacBio
methylation calls, would also be missed. Phase 1 repeats the sweep through
NCBI SRA, BioProject, GEO, PubMed and Europe PMC.

No data was found for sockeye, pink, chum or cutthroat, and Chinook has one
MeDIP run.

### Phase 1: second sweep and registry (2026-12-20)

The sweep was repeated with an ENA keyword search across every library
strategy (titles, descriptions and library names), NCBI SRA, BioProject and
GEO, and a Europe PMC search of about 100 salmonid methylation papers and the
accessions they cite. It found **12 more deposits** that the first survey
missed, most of them filed as WGS, OTHER or RAD-Seq: Arctic charr
whole-genome (2.1 TB), whitefish (1.2 TB), brook charr fry (1.2 TB), two
Atlantic salmon EM-seq projects (1.1 TB), hatchery and wild coho RRBS (285
runs), isogenic Atlantic salmon, and three reduced-representation sets. NCBI
added no methylation deposit; its extra hits are ChIP-seq, ATAC-seq and RNA-seq.

Each deposit was then read against its library protocol and its paper.
`registry/backlog.tsv` now has one row per BioProject and species (deposits
that span species are split): **65 rows, 57 registered in
`registry/studies/`, 8 excluded** with a reason in `registry/excluded.tsv`.

| Species | Studies | Runs | TB | Whole-genome | Reduced | Targeted | Enrichment | Not yet known | Same-animal RNA-seq |
|---|---|---|---|---|---|---|---|---|---|
| *Salmo salar* | 24 | 719 | 5.24 | 7 | 14 | 1 | 1 | 1 | 10 |
| *Oncorhynchus kisutch* | 6 | 427 | 3.86 | 3 | 3 | 0 | 0 | 0 | 3 |
| *Oncorhynchus mykiss* | 16 | 583 | 2.92 | 5 | 9 | 1 | 1 | 0 | 3 |
| *Salvelinus alpinus* | 4 | 270 | 2.18 | 1 | 2 | 0 | 1 | 0 | 0 |
| *Salvelinus fontinalis* | 2 | 168 | 1.93 | 2 | 0 | 0 | 0 | 0 | 0 |
| *Coregonus clupeaformis* | 2 | 56 | 0.65 | 1 | 1 | 0 | 0 | 0 | 1 |
| *Salmo trutta* | 2 | 26 | 0.46 | 1 | 1 | 0 | 0 | 0 | 0 |
| *Thymallus thymallus* | 1 | 104 | 0.32 | 1 | 0 | 0 | 0 | 0 | 0 |
| **Total** | 57 | 2,353 | 17.56 | 21 | 30 | 2 | 3 | 1 | 17 |

What the reading changed:

- **Chinook drops out.** Its one "MeDIP" run is a mislabelled RAD library.
- **Deposit labels are often wrong.** Grayling's "RT-PCR" deposit is
  whole-genome bisulfite; brown trout's "MF" is WGBS; deposits filed as WGS or
  WGA are EM-seq or SPLAT bisulfite libraries; two trout deposits guessed as
  whole-genome are MspI+TaqI reduced representation.
- **Many RRBS sets are double digests** (MspI with TaqI, Zymo Methyl-MiniSeq)
  or kit-specific (NuGEN Ovation RRBS needs its own trimming; one trout set was
  built after bisulfite and aligns as PBAT). They are registered as `rrbs`;
  the pilot step settles trimming and mode per study.
- **17 studies have RNA-seq from the same animals**, against 8 guessed.
- **Data gaps:** brown trout has reads for only 4 of 8 runs; one trout
  deposit has 4 of 16 runs in ENA (the rest in NCBI) and another FASTQ for 2
  of 20; a crowding-stress paper reports WGBS that is deposited nowhere.
- **Deposit errors to fix at claim time:** the lake whitefish runs and
  samples are offset by one; two Atlantic salmon milt runs are filed under
  other *Salmo* taxa.
- The rainbow trout and Atlantic salmon ChIP-seq and ATAC-seq maps (AQUA-FAANG,
  about 20 projects) are a ready source of promoter and enhancer annotation
  for Phase 2, and two pool-seq deposits (Atlantic salmon, brook charr) were
  made for C/T SNP calling (Phase 5).

### What this means for the design

1. **Species is a dimension from the start.** Each whale project assumes one
   species everywhere. Red Whale already keys every result by assembly
   accession, so that is the code to start from (§4).
2. **The genomes are four times larger.** Salmonid assemblies are 2.2 to
   2.8 Gb against 0.5 to 0.7 Gb for the oysters, and the data is 18 times
   Red Whale's. Alignment has to be chunked to fit klone's checkpoint limit,
   and the aligner has to be benchmarked before the backlog starts (§6).
3. **It is a vertebrate methylome.** Oyster methylation is a mosaic
   concentrated in gene bodies, and the whale gene tables are built around
   gene-body methylation. Salmonid genomes are methylated almost throughout,
   and the signal is in what is unmethylated: promoters, CpG islands and
   enhancers. The feature set and the landscape pages change (§5.1).
4. **Whole-genome data is plentiful.** About 15 studies look whole-genome by
   data volume, across five species (Atlantic salmon, rainbow trout, coho,
   brook charr, brown trout). Red Whale had one.
5. **Storage decides the order of work.** 11.3 TB of FASTQ has to fit on
   gannet before anything is claimed, and three studies exceed 1 TB each
   (§6.2).

---

## 3. Why a separate repository, and what it is built from

Blue Moni is copied from **Red Whale** at a recorded commit, with each file
logged in `VENDORED_FROM_RED_WHALE.md`, the way Red Whale was copied from
White Whale. Red Whale has the pieces this project needs that White Whale
lacks: `config/species.yaml` as the one place the species is named, results
keyed by assembly (`data/studies/<STUDY_ID>/<ACCESSION>/`), the pilot
workflow, the gene map between annotations, and the klone and gannet setup.

Part claims for studies too big to stage at once and the `bs_capture`
chemistry are already in Red Whale. The one piece Red Whale left out that a
47-study backlog needs is White Whale's autopilot (`src/whale/autopilot/`). It
is ported just before Phase 6, once per-assembly status has settled, because
it has to be adapted to it. What was copied and changed is logged in
[VENDORED_FROM_RED_WHALE.md](VENDORED_FROM_RED_WHALE.md).

---

## 4. Decisions that differ from the whale projects

### 4.1 One lead assembly per species

`config/species.yaml` becomes a list of species, each with a taxid, the names
deposits use, and one lead assembly. A study belongs to one species; a study
that spans species (PRJNA802599, PRJEB61229) is split into one part per
species. No table or mask holds rows from two assemblies, and lift-over is
never used. Species are compared only through the ortholog table (§5.2).

Candidates, from NCBI on 2026-12-19 (to be fixed in Phase 2):

| Species | Proposed lead | Size | Annotated | Note |
|---|---|---|---|---|
| *Salmo salar* | `GCF_905237065.1` Ssal_v3.1 | 2.76 Gb | yes | What recent papers used. `GCF_965601325.2` (2025) is now NCBI's reference |
| *Oncorhynchus mykiss* | `GCF_013265735.2` USDA_OmykA_1.1 | 2.34 Gb | yes | What recent papers used. `GCF_057628025.1` (2026) is now NCBI's reference |
| *Oncorhynchus kisutch* | `GCF_002021735.2` Okis_V2 | 2.38 Gb | yes | |
| *Oncorhynchus tshawytscha* | `GCF_018296145.1` Otsh_v2.0 | 2.29 Gb | yes | One MeDIP run only |
| *Salmo trutta* | `GCF_901001165.2` fSalTru1.2 | 2.37 Gb | yes | |
| *Salvelinus fontinalis* | `GCF_029448725.1` | 2.50 Gb | yes | |
| *Salvelinus alpinus* | `GCF_045679555.1` SLU_Salpinus.1 | 2.37 Gb | yes | Older papers used `GCF_002910315.2`, which NCBI files as *Salvelinus* sp. |
| *Coregonus clupeaformis* | `GCF_020615455.1` | 2.75 Gb | yes | |
| *Thymallus thymallus* | `GCA_023634145.1` | 1.76 Gb | **no** | No NCBI annotation: levels and tiles only, unless an annotation is found |

Subspecies and hybrids (redband trout, *Salmo* sp.) map to the parent
species' lead. *Salvelinus umbla* has no assembly and is excluded or mapped
to *S. alpinus* (decision 7).

Red Whale's second-assembly check is **not** repeated across the board: at
these genome sizes it would double the largest cost in the project. It is run
for one study each in Atlantic salmon and rainbow trout, where a newer
reference exists (decision 3).

### 4.2 Chemistry tiers

White Whale's two tiers plus Red Whale's vocabulary:

| Tier | Chemistries | Enters |
|---|---|---|
| Base-resolution | `wgbs`, `emseq`, `rrbs`, `epigbs` | everything, with the reduced-representation coverage caveat |
| Targeted | `bs_capture`, `bs_amplicon` | its own study's contrasts only |
| Enrichment | `medip`, `mbd`, `ms_ddrad` | its own workflow; shown, never pooled |

Phase 1 confirmed two targeted panels: a two-gene redband trout panel
(PRJNA1016365) and a six-gene Atlantic salmon amplicon panel (PRJNA642102).
A few genes cannot enter an atlas.

### 4.3 SNP masks, one per species

A C/T SNP reads as an unmethylated cytosine. Each species gets one versioned
mask, called from its deepest WGBS study once that study's alignment is
verified. Species with no WGBS (Arctic charr, grayling, lake whitefish) have
no mask and say so on every page. Salmonid genomes also keep regions that
still pair across duplicated chromosomes; reads there map ambiguously, so
mappability is recorded per tile and low-mappability tiles are left out of
cross-species comparisons.

---

## 5. Analyses

### 5.1 Features (replaces the oyster gene tables)

Per sample and per assembly: promoter (TSS −1 kb to +500 bp), CpG islands
called from the sequence, first exon and first intron, gene body, 3′ flank,
transposable-element families, and 1 kb tiles genome-wide. Per-CpG and tile
tables are built from the first study (Red Whale lesson 6). The landscape
page reports the share of promoters and CpG islands that are unmethylated,
not the share of genes that are methylated.

### 5.2 Across species (Goal 2)

- **Ortholog table**, built once in Phase 2 from the lead annotations with
  northern pike (*Esox lucius*, `GCF_011004845.1`) as the unduplicated
  outgroup. Every group is labelled: one-to-one across salmonids, or a pair
  of duplicates retained from the salmonid whole-genome duplication. The
  table reports how many genes each comparison can speak for, as Red Whale's
  gene map does.
- **Conservation**: promoter and gene-body methylation of one-to-one
  orthologs compared between species within one tissue (liver, sperm and
  muscle have the most species), and tested for phylogenetic signal.
- **Duplicates**: divergence in promoter methylation between the two copies
  of a retained pair, whether it is the same copy in every species, and
  whether it tracks expression divergence where RNA-seq exists. Compared
  between regions that returned to disomy early and late.
- **Sequence footprint**: CpG observed/expected per feature in all nine
  genomes, which extends the comparison to species with no methylation data.
- **Transposable elements**: methylation by family and age.
- Pike methylation data is added as an outgroup if the Phase 1 sweep finds
  any (decision 6).

### 5.3 Environment and tissue (Goal 3)

Each study's contrasts are re-derived with the shared DSS model (`whale
differential`) at promoter, gene and tile level. Results are then lined up
by theme through the ortholog table. Themes, from the deposit titles and to
be confirmed in Phase 1:

| Theme | Species with a study |
|---|---|
| Hatchery or captive rearing against wild | coho, steelhead, Atlantic salmon, brook charr |
| Temperature | Atlantic salmon, rainbow and redband trout, brown trout, brook charr |
| Stress and cortisol | Atlantic salmon, rainbow trout |
| *Piscirickettsia* infection and parasites | coho, Atlantic salmon |
| Nutrition | Atlantic salmon (five NutrEpi projects), rainbow trout |
| Smolting, maturation, migration | Atlantic salmon, rainbow trout |
| Sperm, cryopreservation, inheritance | rainbow trout, Atlantic salmon, brown trout, brook charr |
| Tissue contrasts within a study | Atlantic salmon, rainbow trout |

The question for each theme is whether the same orthologs or pathways respond
in more than one species, with direction. Tissue differences are estimated
only within studies that sampled several tissues from the same animals.

### 5.4 Methylation and expression (Goal 4)

Red Whale's `workflows/rnaseq` and `whale build-regulation`, per study, with
promoter methylation added as the main predictor. Starts with the eight
studies in §2 once pairing to animals is confirmed.

---

## 6. Compute and storage

**klone does the work, gannet holds the files**, as in Red Whale §4.4. Raven
only mirrors FASTQ from NCBI or ENA to gannet.

### 6.1 Compute on klone

Red Whale's `klone` profile and partition order are kept: `srlab`
`ckpt-all` first (preemptible, 4.5 h per task), then `srlab`
`cpu-g2-mem2x`, then `coenv`. Two changes for genome size:

- **Chunked alignment.** Trimmed reads are split into fixed-size chunks, each
  aligned as its own task and merged before deduplication, so every task
  fits the checkpoint limit and a preempted task loses one chunk.
- **Aligner benchmark in Phase 3.** Bismark with Bowtie 2 is what both whale
  projects use. On one WGBS and one RRBS library, the pilot measures
  CPU-hours, memory and agreement of CpG calls for Bismark against bwa-meth
  with MethylDackel. The backlog's cost is estimated from that before the
  first large study is claimed. Bismark stays unless the estimate does not
  fit the allocation.

The pilot step (library mode, M-bias, swapped mates) runs before every full
run. The QC gate is set per chemistry before the first study. RRBS's is
500,000 CpGs at ≥5× (provisional, 2026-12-22), not the whole-genome
1,000,000: a narrowly size-selected RRBS library saturates near 1.2 million
CpGs however deeply it is sequenced.

### 6.2 Storage

1. FASTQ is mirrored to gannet (`raw/<BioProject>/`, MD5-verified) before a
   study is claimed.
2. A run copies FASTQ from gannet to `/gscratch/coenv` on klone. Studies
   over about 500 GB are staged and run in parts.
3. `record-run` uploads CpG calls, feature tables and QC to gannet
   (`methylomes/<STUDY_ID>/<ACCESSION>/`) and commits the small summaries
   with a manifest of URLs and SHA-256 sums.
4. After the upload is verified, the study's files are deleted from klone by
   a command, not by hand (missing in Red Whale).

References, indexes and the Nextflow work directory go on `/gscratch/srlab`.
Nine bisulfite indexes of 2 Gb genomes will take a large part of the lab
fileset, so its free space is checked in Phase 2.

`data/data_host.yaml` points at a new directory,
`/volume1/v1_web/project-blue-moni`, served at
`https://gannet.fish.washington.edu/v1_web/project-blue-moni`.

**Gannet's free space:** enough, as the lab confirmed on 2026-12-20 (no figure
recorded). The trial mirror (2026-12-20) showed FASTQ converted from NCBI's
`.sra` come out about 44 % larger than ENA's sizes, so the backlog needs about
25 TB rather than 17.6 TB, plus outputs (decision 1).

---

## 7. Dashboard

Built the same way as the whale dashboards: `whale build-dashboard` writes
`site/data.json` from the backlog, the study registrations, the claims on
study branches and the gannet mirror, and GitHub Pages publishes `site/` on
every push to `main` and every three hours. Nothing on it is typed in.

Progress:

- backlog by stage (free, mirrored, claimed, piloted, aligned, summarized,
  excluded), with machine and date;
- a species × tissue grid and a species × theme grid of study counts,
  coloured by how far each has got;
- storage: TB mirrored on gannet, TB staged on klone, per study;
- QC pass counts per study and chemistry.

Results (`site/atlas/`), each page naming the species, assembly and studies
it rests on:

- landscape per species and tissue;
- cross-species conservation and the duplicate-gene page (§5.2);
- one page per theme (§5.3);
- methylation against expression;
- chemistry comparison and paper replication, as in Red Whale.

A read-only MCP server (`whale mcp`) is kept so the results can be queried.

---

## 8. Phases

| Phase | Deliverable | Done when |
|---|---|---|
| **0. Scaffold** | Repo from Red Whale at a recorded commit; multi-species `config/species.yaml`; part claims; vendoring log; gannet and `klone.env.sh` settings for this project (**code done 2026-12-19**; still open: the gannet directory itself, and the first push) | Tests and CI pass with no oyster literal outside the vendoring log; a fixture with two species records two sets of results; an empty dashboard is live |
| **1. Registry** | Full sweep; a study YAML for each study with paper, chemistry, tissue, life stage, contrasts, theme and RNA-seq relationship (**done 2026-12-20**: 57 registered, 8 excluded; designs described in words, `factors` filled at claim) | Dashboard shows the backlog and both grids; every study is registered or excluded with a reason |
| **2. References** | Bundle, feature BEDs, CpG islands, TE annotation and mappability per lead assembly; ortholog table with pike (**code done 2026-12-20**, [docs/reference_tracks.md](docs/reference_tracks.md); not yet run on klone) | `fetch-reference` verifies each against NCBI checksums; the ortholog table reports its counts |
| **3. Pilot and benchmark** | One small WGBS study and one RRBS study end to end on klone; aligner benchmark; chunking proven under preemption; QC gate set | Both merged as `summarized`; a cost estimate for the backlog is written down |
| **4. Mirror** | All FASTQ on gannet, largest studies last | Mirror ledger complete and verified |
| **5. Masks** | Deepest WGBS study per species; SNP mask v1 per species | Masks versioned and applied |
| **6. Backlog** | Autopilot ported from White Whale and adapted to per-assembly status; remaining studies through it, RRBS and small WGBS first; paired RNA-seq processed with its study; replication report where a paper exists | Every study `summarized` or `excluded` |
| **7. Within-species views** | Landscape and chemistry pages per species; methylation against expression | Pages render from committed tables |
| **8. Cross-species and themes** | Conservation, duplicates, theme pages | Each result names its species, tissues and studies, and how many orthologs it covers |
| **9. Second-assembly check** | One study each for Atlantic salmon and rainbow trout on the newer reference | Lead-assembly results marked as holding, assembly-dependent or not comparable |

Phase 4 runs alongside 1 to 3. Phases 7 and 8 start as soon as two species
have a summarized study in the same tissue.

---

## 9. Open decisions

1. **Gannet capacity.** *Settled 2026-12-20: gannet has room for the whole
   backlog (about 25 TB of FASTQ as mirrored) plus outputs, so FASTQ is kept
   on gannet, not deleted after each study.*
2. **Scope of the first pass.** All 47 or more studies, or the WGBS and RRBS
   studies of the four best-covered species first (Atlantic salmon, rainbow
   trout, coho, brook charr)? Recommended: register everything, process in
   that order.
3. **Lead assemblies** for Atlantic salmon and rainbow trout: what the papers
   used (proposed) or NCBI's current reference. And whether the
   second-assembly check stays limited to one study each.
4. **Aligner**, after the Phase 3 benchmark.
5. **CLI name.** Recommended: keep `whale`, as Red Whale did, so vendored
   code and tests stay close to their source; one environment per project.
6. **Outgroup and other families.** Whether pike methylation data, if any
   exists, is processed.
7. ***Salvelinus umbla*, hybrids, and grayling** with no annotation: exclude,
   map to a relative, or find an annotation elsewhere.
8. **Unpublished lab data.** Whether Roberts Lab salmonid methylation data
   that is not yet public goes in. Both whale projects take public data only.
9. **Repository home.** `sr320/project-blue-moni` now; White Whale is under
   `RobertsLab`.
10. **Runs filed under the wrong taxon** (Phase 1): two Atlantic salmon milt
    runs of PRJEB61229 are filed as *Salmo trutta* and *Salmo* sp. The schema
    allows one `taxon_exception` taxid, so the study is registered with 14 of
    its 16 runs. Allow several taxids, or run with 14.
11. **Methylation-sensitive ddRAD** (PRJNA1337416, Arctic charr, 172 runs):
    registered as `ms_ddrad` with no workflow. Write one, or exclude it.
12. **One lab's sperm and fry** (brook charr PRJNA944546 and PRJNA809196):
    the fry's sires are probably among the sperm samples. Parent and offspring
    are related, not the same animals; decide whether a parent-offspring
    analysis is in scope.
13. **Repeat library** (Phase 2): RepeatMasker needs one library used for
    every species, so TE families keep their names across genomes. Choose
    between an existing salmonid library (for example the Atlantic salmon
    library of Lien et al. 2016), Dfam's families, or a library built with
    RepeatModeler from several of the genomes. NCBI's RepeatMasker output
    exists for rainbow trout and pike only, so it cannot serve all species.
14. **CpG island definition** (Phase 2). *Decided 2026-12-20: Gardiner-Garden
    & Frommer (1987), ≥ 200 bp, GC ≥ 50 %, CpG o/e ≥ 0.6,* replacing Takai &
    Jones (2002; ≥ 500 bp, GC ≥ 55 %, o/e ≥ 0.65). Takai & Jones was built to
    exclude human Alu repeats. In Atlantic salmon a 200 bp window passing its
    thresholds lies within 1 kb of 25.5 % of protein-coding TSSs, but the merged
    CpG-rich runs there have a median length of 272 bp, so its 500 bp minimum
    left an island at only 3 % of TSSs (2–4 % of promoters in every bundle).
    Bundles were refreshed with `whale refresh-genome-features` (bundler 1.2.0):
    promoters (TSS −1 kb to +500 bp) holding an island rose from 2–3 % to
    21–27 % in every annotated bundle. But salmonid genomes hold many CpG-rich
    stretches away from genes: 311,000–477,000 islands per genome (140,565 in
    pike), and only 4–5 % of them overlap a promoter. Six rules were compared
    on four genomes (`docs/reference_tracks.md`); under every rule only 2–5 %
    of islands lie within 1 kb of a protein-coding TSS, so stricter thresholds
    lower promoter coverage and the island count together without making
    islands more promoter-like. Kept, then, with two consequences: islands are
    provisional until repeats are masked (decision 13), and analyses of
    promoter islands use islands that overlap promoters, not all islands.
    Whitefish has the most islands (476,791) and the lowest share near genes.
