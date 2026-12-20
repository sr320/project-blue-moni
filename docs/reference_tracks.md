# Reference bundles, tracks and the ortholog table (Phase 2)

Everything here runs on klone, after the setup in
[setup_gannet_klone.md](setup_gannet_klone.md), and writes into
`$WHALE_REFERENCE` (`/gscratch/srlab/$USER/blue-moni/reference`). Only the
ortholog table is committed. PLAN.md §5.1–5.2 says what the tracks are for.

## 1. Bundles: `whale fetch-reference`

One per assembly in `whale assemblies`, plus pike, as a job (the
`fetch_refs.sbatch` of the setup guide):

```bash
whale fetch-reference --assembly <ACC> --rnaseq --proteins   # annotated leads
whale fetch-reference --assembly GCF_011004845.1 --proteins  # pike, the ortholog outgroup
whale fetch-reference --assembly GCA_023634145.1             # grayling: genome only
whale fetch-reference --assembly <ACC> --check
```

Each file is checked against NCBI's MD5. The bundle's `features/` folder then
holds:

| Track | From | Rule |
|---|---|---|
| `genes`, `exons`, `introns`, `intergenic` | GTF | as in Red Whale |
| `promoters` | GTF | TSS −1 kb to +500 bp, strand-aware |
| `first_exons`, `first_introns` | GTF | the 5′-most exon of each transcript and the intron after it |
| `three_prime_flanks` | GTF | 1 kb after each gene's TES |
| `cpg_islands` | sequence | Gardiner-Garden & Frommer (1987): 200 bp windows, GC ≥ 50 %, CpG o/e ≥ 0.6, merged, ≥ 200 bp (PLAN.md decision 14) |
| `cpg_shores` | sequence | 2 kb either side of each island, islands removed |
| `tiles` | sequence | 1 kb from the start of every sequence |

Grayling has no NCBI annotation, so its bundle has only the sequence tracks.
When the island rules change, `whale refresh-genome-features --assembly <ACC>`
recomputes islands and shores from the bundle's `genomic.fna` and updates its
provenance; nothing is downloaded again, and the other tracks are kept.
`reference_provenance.json` records every file's checksum and the rule it was
made with, and `--check` verifies them.

## 2. Repeats and mappability: `workflows/reference`

Two tracks need tools run on the genome. This is one run per assembly, from
the repository folder, with a head job like the methylation workflow's:

```bash
#SBATCH --account=srlab --partition=cpu-g2-mem2x --cpus-per-task=2 --mem=8G --time=3-00:00:00
source config/klone.env.sh
nextflow run workflows/reference -profile klone --genome_assembly <ACC> \
    --rm_library /gscratch/srlab/$USER/blue-moni/te_library/<library>.fa --rm_library_name "<name> <version>"
```

It writes, inside the bundle:

- `repeatmasker/<ACC>.rm.out.gz`. RepeatMasker 4.2.4 is run on pieces of at
  most 50 Mb, so each task fits the 4.5 h checkpoint window, and their
  coordinates are restored afterwards. A repeat lying across a cut between
  pieces is reported as two hits.
- `mappability/<ACC>.bs_mappability.bedgraph.gz`. GenMap 1.3.0 is run on the
  C→T and G→A copies of the genome, indexed together, because Bismark aligns
  to both. The defaults are 100-mers with up to 2 mismatches
  (`--genmap_kmer`, `--genmap_errors`).

Then turn them into tracks recorded in the bundle's provenance:

```bash
whale add-repeats --assembly <ACC> --rm-out $WHALE_REFERENCE/<ACC>/repeatmasker/<ACC>.rm.out.gz --library "<name> <version>"
whale add-mappability --assembly <ACC> --bedgraph $WHALE_REFERENCE/<ACC>/mappability/<ACC>.bs_mappability.bedgraph.gz --kmer 100 --errors 2
```

| Track | Content |
|---|---|
| `repeats.bed` | every RepeatMasker hit: repeat name, class/family, strand, % divergence (column 7, a proxy for age) |
| `transposons.bed` | the DNA, LINE, SINE, LTR, RC, Retroposon and PLE hits |
| `tile_mappability.tsv` | per 1 kb tile: mean mappability on each converted copy, and the lower of the two |

**One repeat library for every species** (open decision 13 in PLAN.md), so a
TE family has the same name in every genome and methylation by family can be
compared across species. NCBI's own RepeatMasker output, which exists for
rainbow trout and pike only, is not used for the same reason. Without
`--rm_library`, `--rm_species <Dfam clade>` runs RepeatMasker against the
Dfam families its container carries.

### The first runs (klone, 2026-12-20)

GenMap ran for the nine salmonid assemblies (pike is not needed: no study is
aligned to it), mappability only, with repeats waiting on decision 13. Each
run was one Nextflow driver with `-params-file` setting `run_repeats: false`
(on the command line `false` arrived as a string, fixed since in
`modules/common/flags.nf`).

| | |
|---|---|
| GenMap per assembly | 1 h 21 min (grayling) to 2 h 58 min (whitefish), 16 CPUs |
| Peak memory | 39–104 GiB, whitefish highest: the 160 GB request leaves room |
| bedGraph | 4.4–7.2 GB compressed, about 120 million lines per GB |
| `add-mappability` | 8–16 min and under 1 GB per assembly, reading the bedGraph as a stream |

| Assembly | 1 kb tiles below 0.5 mappability |
|---|---|
| Chinook | 23.4 % |
| Grayling | 26.1 % |
| Rainbow trout | 29.1 % |
| Brown trout | 29.4 % |
| Coho | 29.7 % |
| Arctic charr | 33.2 % |
| Brook charr | 35.3 % |
| Atlantic salmon | 36.7 % |
| Lake whitefish | 42.4 % |

GenMap counts reverse-complement occurrences unless given
`--no-reverse-complement`, and the workflow does not pass it. The reverse
complement of a k-mer of the C→T copy can match the G→A copy only at an
inverted repeat, and Bismark also aligns reads to the G→A genome in reverse, so
counting it approximates Bismark's search rather than double-counting. This is
reasoned from the conversions, not tested against Bismark alignments.

### CpG islands across the bundles

With the 200 bp rule (PLAN.md decision 14), every annotated bundle has an
island in 21–27 % of its promoters, against 2–3 % under Takai & Jones. Most
islands are away from genes: 311,000–477,000 per salmonid genome and 140,565
in pike, of which 4–5 % overlap a promoter. Six rules compared on four genomes
(Atlantic salmon shown; rainbow trout, whitefish and pike behave alike):

| Rule (min bp, GC, CpG o/e) | Islands | % of genome | TSSs with an island within 1 kb | Islands within 1 kb of a TSS |
|---|---|---|---|---|
| Takai & Jones (500, .55, .65) | 54,308 | 1.9 | 3.5 % | 2.8 % |
| **Gardiner-Garden & Frommer (200, .50, .60)** | 374,666 | 7.3 | 30.3 % | 3.9 % |
| 200, .55, .65 | 183,704 | 3.3 | 13.7 % | 3.4 % |
| 300, .50, .60 | 229,122 | 6.1 | 20.5 % | 4.1 % |
| 300, .55, .65 | 106,775 | 2.7 | 7.9 % | 3.2 % |
| 400, .55, .65 | 81,102 | 2.3 | 5.9 % | 3.2 % |

No rule makes islands more promoter-like, so the one finding the most
promoters is kept. Islands stay provisional until repeats are masked, and
promoter-island analyses use islands that overlap promoters. The caller drops a
merged region whole when it fails the thresholds over its full length (Takai &
Jones trim it instead); with the stricter thresholds that loses about half of
the TSS islands whose windows pass.

## 3. The ortholog table: `workflows/orthologs`

```bash
whale prepare-proteomes                                  # -> $WHALE_REFERENCE/orthologs/{proteomes/,species_tree.nwk}
nextflow run workflows/orthologs -profile klone          # OrthoFinder 3.1.5, off checkpoint (many hours)
whale build-orthologs --results $WHALE_REFERENCE/orthologs/orthofinder
git add data/reference/orthologs/ && git commit
```

`prepare-proteomes` keeps the longest protein of each gene, named by its NCBI
GeneID. It covers every annotated lead assembly (grayling has no annotation)
and pike, and prunes `config/species_tree.nwk` to those species. The tree's
topology follows the accepted salmonid phylogeny: whitefish (Coregoninae)
sister to grayling plus Salmoninae; in Salmoninae, *Salmo* sister to
*Salvelinus* plus *Oncorhynchus*; coho sister to Chinook. OrthoFinder is given
the tree (`-s`), so its hierarchical orthogroups are cut at the right nodes:

- **at the salmonid ancestor**, after the salmonid whole-genome duplication
  (Ss4R): each HOG is one copy;
- **at the root** (pike and salmonids): the copies of one gene from before the
  duplication.

OrthoFinder 3 (3.1.5 here) writes no root HOG file (`N0.tsv`). Each salmonid
HOG names the orthogroup it was cut from (its `OG` column), and that
orthogroup is the root group; its pike genes come from
`Orthogroups/Orthogroups.tsv`. An orthogroup can be broader than a root HOG,
so two unrelated pre-duplication genes that ended up in one orthogroup count
as `multi_copy` rather than as two groups. `orthologs_summary.json` records
which source was used (`root_groups_from`).

The first table (2026-12-20; OrthoFinder 3.1.5, 8 salmonid leads and pike,
357,440 proteins):

| | |
|---|---|
| salmonid genes placed | 320,107 in 35,580 salmonid HOGs |
| root groups | 8,446 `duplicate_pair`, 16,656 `single_copy`, 490 `multi_copy` |
| one-to-one in all eight species | 17,176 HOGs |
| duplicate pairs with both copies in all eight | 4,971 |

The 8,446 groups holding two salmonid HOGs are a third of all root groups; that
share has not yet been compared with published Ss4R retention estimates.

`data/reference/orthologs/orthologs.tsv.gz` has one row per salmonid gene:

| Column | Meaning |
|---|---|
| `salmonid_hog` | the copy the gene belongs to |
| `root_group`, `group_type` | `duplicate_pair` (two copies, `copy` a or b, the same copy in every species), `single_copy`, `multi_copy`, or `no_root_group` |
| `genes_of_species_in_hog` | 1 means the gene is one-to-one in that species. More than one is a lineage-specific duplicate, or a pair the gene tree could not separate: regions that returned to disomy late |
| `pike_genes` | the pike genes of the root group |

`orthologs_summary.json` gives the counts each comparison can speak for:
- genes assigned per species;
- groups of each type;
- HOGs that are one-to-one in every species;
- duplicate pairs with both copies present in every species;
- one-to-one HOGs for each pair of species.
