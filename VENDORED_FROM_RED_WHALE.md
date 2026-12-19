# Vendored from Red Whale

Blue Moni's code was copied from
[sr320/project-red-whale](https://github.com/sr320/project-red-whale) at commit
`7842f55c56c5625f41df35e2b730cafcdef0f7ae` (2026-12-18, clean tree) on
2026-12-19, then changed to hold many species. Red Whale was itself copied
from [RobertsLab/project-white-whale](https://github.com/RobertsLab/project-white-whale).
This file, `PLAN.md` and `tests/test_species.py` are the only places the source
projects' species may be named; `tests/test_species.py` enforces that.

## Copied unchanged or nearly so

`modules/`, `workflows/`, `schemas/`, `Makefile`, `LICENSE`, `.gitignore`,
`.github/`, `config/base.config`, `docs/adding_a_study.md`,
`docs/compute_profiles.md`, the `whale` package (`src/whale/`) and `tests/`.
In these, project names, paths and URLs were changed to Blue Moni's, and
comments that described oyster biology were reworded.

## Left behind

| Not copied | Why |
|---|---|
| `registry/studies/*.yaml`, `data/studies/` | Oyster studies and their results |
| `data/reference/gene_info/`, `gene_map/` | Oyster annotations |
| `config/<STUDY>.config` | Per-study run configs |
| `docs/assembly_check.md`, `cross_study.md`, `regulation.md` | Written around oyster results; to be rewritten when there are salmonid ones |
| `PLAN.md`, `README.md`, `VENDORED_FROM_WHITE_WHALE.md` | Replaced by this project's own |

Several docs that the code and `docs/adding_a_study.md` point to
(`fastq_mirror.md`, `enrichment.md`, `snp_mask.md`, `rnaseq.md`,
`running_studies_on_several_machines.md` and others) were never in Red Whale;
it links to White Whale's copies. Those links are kept. Paths such as
`docs/snp_mask.md` in code comments refer to White Whale's docs until this
project writes its own.

## Changed for many species

| Where | Change |
|---|---|
| `config/species.yaml` | A list of species, each with its key, names, taxids and assemblies (lead first), under one group (Salmonidae) |
| `src/whale/species.py` | Rewritten. A species is resolved from, in order: the one named, the study's registration, the assembly its results are under, `WHALE_SPECIES` / `whale --species`, or the only species. It never falls back to "the first species" |
| `src/whale/cli.py`, `claims.py` | `whale --species`; `start-study --species` writes the species into the registration and `params.species` into the study config; worktrees are `../blue-moni-<STUDY_ID>` |
| `modules/common/species.nf`, `config/base.config` | A run aligns to the assemblies of `params.species`, and stops if no species is named |
| `src/whale/results.py` (and `rnaseq.py`, `enrichment.py`) | A run on an assembly of another species is refused |
| `src/whale/reference.py`, `validate.py`, `ena.py`, `mirror.py` | Lead and check roles, taxid checks and the taxon guard are per species; the mirror accepts any species of the group |
| `src/whale/dashboard.py`, `site/index.html` | A row and a species per study; a table of species; per-study assembly progress |
| `src/whale/atlas.py`, `regulation.py`, `query/`, `site/atlas/atlas.js` | One atlas and one MCP server per assembly: data in `site/atlas/data/<ACCESSION>/`, pages opened with `?assembly=` |
| `registry/controlled_vocabularies/` | Fish tissues and life stages; stressors added for rearing environment, handling, cryopreservation, life history and tissue |
| `registry/backlog.tsv` | A `species` column; chemistry may be blank until Phase 1 confirms it |
| `tests/` | Two made-up species (`tests/fixtures/config/`) so no test depends on the real species list |

## Carried over and not yet right for salmonids

These work, but rest on assumptions made for an invertebrate genome. Each is
to be settled in the phase named (PLAN.md §8).

| What | Assumption | Phase |
|---|---|---|
| Bisulfite conversion estimate | Taken from non-CpG methylation, assumed near zero. Fish brain and some germ cells carry non-CpG methylation; spike-ins are better where a study has them | 3 |
| `filter_non_conversion` | Drops reads with several methylated non-CpG calls. Same caveat | 3 |
| QC gates (mapping, conversion, CpGs at 5x) | Thresholds set on oyster libraries; salmonid genomes are 3 to 5 times larger and mostly methylated | 3 |
| Feature tables | Centred on gene bodies and promoters. PLAN.md §5.1 adds CpG islands, first exon and intron, and transposable elements | 3 |
| Enrichment tier (MeDIP, MBD) | Reports enrichment only, with no absolute methylation | 6 |
| Dashboard gene-map card | Shows one species' map between two annotations; no species has a second assembly yet | 9 |
| Atlas pages and the Pages workflow | Built per assembly by hand; the workflow publishes the dashboard only | 7 |
| `methylrad` chemistry, `targeted` tier | `methylrad` is kept though no salmonid study uses it; amplicon and capture studies need a tier of their own | 1 |

## Not brought over

White Whale's autopilot (`src/whale/autopilot/`). Red Whale left it out, and it
has to be adapted to per-assembly status. It is ported before Phase 6.

## Section numbers in comments

Comments in the copied code cite sections of Red Whale's plan (`PLAN.md §4.1`,
`§6.1` and so on). The numbers do not all match this project's `PLAN.md`:
`§4.1` (assemblies) does, most others do not. They are corrected as each file
is next worked on.
