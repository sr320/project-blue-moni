# project-blue-moni

Public DNA methylation of salmonids, reprocessed from raw reads with one
pipeline so that species, tissues and environments can be compared. Built from
[Red Whale](https://github.com/sr320/project-red-whale), which was built from
[White Whale](https://github.com/RobertsLab/project-white-whale).

**Status: Phase 1, the registry, is done: 57 studies registered across eight species, 8 excluded with reasons. No study has been run.**
[PLAN.md](PLAN.md) has the goals, the survey of public data, the decisions and
the phases.

## What is here

| Path | What |
|---|---|
| `config/species.yaml` | The nine species and the reference assembly each is aligned to |
| `registry/backlog.tsv` | 65 rows, one per public deposit and species (17.6 TB to process), from the sweeps of 2026-12-19 and 2026-12-20 |
| `registry/excluded.tsv` | Rows that will not be processed, each with its reason |
| `registry/studies/` | One registration per study: paper, chemistry, tissues, life stages, themes, RNA-seq pairing |
| `workflows/`, `modules/` | Nextflow: pilot, methylation (Bismark), SNP mask, RNA-seq, enrichment |
| `src/whale/` | The `whale` command: claim, stage, record, validate, build the dashboard |
| `site/` | The dashboard (`site/index.html` reads `site/data.json`) |
| `data/data_host.yaml` | Where large files go on gannet |
| `config/klone.env.sh` | Paths on klone; source it in every job |
| `VENDORED_FROM_RED_WHALE.md` | What was copied, what changed, and what still rests on assumptions from the source project |

Data is staged and kept on gannet; alignment runs on klone
([docs/compute_profiles.md](docs/compute_profiles.md)).

## Set up

```bash
python3.12 -m venv .venv && .venv/bin/pip install -e ".[dev,mcp]"
```

```bash
.venv/bin/pytest -q
```

```bash
make stub
```

`make stub` needs Nextflow and dry-runs every workflow on the test fixtures.

## Common commands

```bash
whale assemblies
```

```bash
whale backlog
```

```bash
whale start-study --accession <PRJ…> --study-id <STUDY_ID> --species salmo_salar --profile klone
```

```bash
whale build-dashboard
```

To see the dashboard locally, build it and serve `site/`:

```bash
python3 -m http.server --directory site 8917
```

See [docs/adding_a_study.md](docs/adding_a_study.md) for the full path of a
study from claim to merge.

## Not done yet

- The project directory on gannet (`/volume1/v1_web/project-blue-moni`) has not
  been created or checked, and gannet's free space has not been looked at.
- Nothing is pushed, so CI has not run on GitHub and the dashboard is not on
  GitHub Pages.
- The autopilot is not ported (planned before Phase 6).
