# One-time setup on gannet and klone

What has to be done by hand before Phase 2 can run (PLAN.md §6, §8). This
Mac cannot reach gannet, so none of it has been done or checked yet. Each
part ends with what to send back, so the results can be recorded in
`data/data_host.yaml`, PLAN.md and `docs/compute_profiles.md`.

Paths and settings come from `data/data_host.yaml` (gannet) and
`config/klone.env.sh` (klone). Change those files, not these commands, if a
path has to move.

## 1. Gannet: the project directory

From a machine with an SSH key for gannet (raven, or your own):

```bash
ssh sr320@gannet.fish.washington.edu
```

```bash
mkdir -p /volume1/v1_web/project-blue-moni/{raw,methylomes,reference}
chmod 755 /volume1/v1_web/project-blue-moni /volume1/v1_web/project-blue-moni/*
echo "blue moni ok" > /volume1/v1_web/project-blue-moni/README.txt
df -h /volume1
ls -ld /volume1/v1_web/project-red-whale /volume1/v1_web/project-blue-moni
```

Then, from anywhere, check the web server serves it:

```bash
curl -s https://gannet.fish.washington.edu/v1_web/project-blue-moni/README.txt
```

**Send back:** the `df -h /volume1` line, and whether `curl` printed
`blue moni ok`.

The backlog needs about **17.6 TB of FASTQ**, plus outputs (CpG calls and
feature tables, well under 1 TB per study). If `/volume1` has less than about
20 TB free, decision 1 in PLAN.md applies: FASTQ is kept on gannet only until
a study's outputs are verified, then deleted.

## 2. Klone: environment

Log in (`ssh <netid>@klone.hyak.uw.edu`, with Duo). Everything below lives on
the lab fileset, `/gscratch/srlab`, not in the small home directory.

```bash
mkdir -p /gscratch/srlab/$USER/blue-moni && cd /gscratch/srlab/$USER/blue-moni
git clone https://github.com/sr320/project-blue-moni.git
cd project-blue-moni

module load foster/python/miniconda/3.8   # or any module that gives mamba/conda
# Python environment for the whale CLI
mamba create -y -p /gscratch/srlab/$USER/blue-moni/py -c conda-forge python=3.12 rsync
mamba activate /gscratch/srlab/$USER/blue-moni/py   # or: conda activate ...
pip install -e '.[dev]'
# Nextflow, with its own Java (the path config/klone.env.sh puts on PATH)
mamba create -y -p /gscratch/srlab/$USER/blue-moni/nxf -c conda-forge -c bioconda nextflow

source config/klone.env.sh   # sets WHALE_* and creates the directories
whale assemblies
nextflow -version
```

`module avail` lists the conda modules if that one name is wrong.

## 3. Klone: SSH key to gannet

`record-run` and the mirror upload with rsync over key-only SSH
(`BatchMode`), so klone needs a key gannet accepts:

```bash
ssh-keygen -t ed25519 -f ~/.ssh/id_ed25519_gannet -N ""
ssh-copy-id -i ~/.ssh/id_ed25519_gannet.pub sr320@gannet.fish.washington.edu
cat >> ~/.ssh/config <<'EOF'
Host gannet.fish.washington.edu
    User sr320
    IdentityFile ~/.ssh/id_ed25519_gannet
EOF
chmod 600 ~/.ssh/config
```

Then the round trip `record-run` depends on:

```bash
echo "from klone $(date -u +%FT%TZ)" > /tmp/$USER-bm-test.txt
rsync -tp --chmod=F644 -e "ssh -o BatchMode=yes" /tmp/$USER-bm-test.txt \
  sr320@gannet.fish.washington.edu:/volume1/v1_web/project-blue-moni/klone_test.txt
curl -s https://gannet.fish.washington.edu/v1_web/project-blue-moni/klone_test.txt
```

**Send back:** whether `curl` printed the `from klone …` line.

If gannet refuses `ssh-copy-id` from klone (password logins may be off),
append the contents of `~/.ssh/id_ed25519_gannet.pub` to
`~/.ssh/authorized_keys` on gannet from a machine that already has access.

## 4. Klone: space and a smoke test

```bash
hyakstorage /gscratch/srlab
hyakstorage /gscratch/scrubbed
hyakalloc
```

The ten reference bundles (nine species and pike) take about 50 GB, and their Bismark indexes about
120 GB more, all on `/gscratch/srlab`.

Smoke test on a compute node, never the login node:

```bash
salloc --account=srlab --partition=ckpt-all --cpus-per-task=2 --mem=8G --time=1:00:00
cd /gscratch/srlab/$USER/blue-moni/project-blue-moni && source config/klone.env.sh
nextflow run workflows/methylation -profile test -stub
pytest -q
exit
```

**Send back:** the `hyakstorage` lines for both filesets, and whether the stub
run and `pytest` passed.

## 5. Klone: fetch the reference bundles (the first Phase 2 job)

It downloads each lead assembly's genome, GTF, transcripts and proteins from
NCBI, checks them against NCBI's MD5s, and derives `chrom.sizes` and the
feature tracks (genes, promoters, CpG islands, tiles and the rest;
[reference_tracks.md](reference_tracks.md)). It also fetches pike's proteins,
for the ortholog table, and grayling's genome alone, since grayling has no
NCBI annotation. It needs the `phase-2-references` code: run
`git pull && git checkout phase-2-references` first, or wait until that branch
is merged.

Save this as `fetch_refs.sbatch` in the repository folder:

```bash
#!/bin/bash
#SBATCH --job-name=bm-fetch-refs
#SBATCH --account=srlab --partition=cpu-g2-mem2x
#SBATCH --cpus-per-task=2 --mem=16G --time=12:00:00
#SBATCH --output=/gscratch/srlab/%u/blue-moni/fetch_refs_%j.log
set -euo pipefail
cd /gscratch/srlab/$USER/blue-moni/project-blue-moni
source config/klone.env.sh
for acc in GCF_905237065.1 GCF_013265735.2 GCF_002021735.2 GCF_018296145.1 \
           GCF_901001165.2 GCF_029448725.1 GCF_045679555.1 GCF_020615455.1; do
    whale fetch-reference --assembly "$acc" --rnaseq --proteins
    whale fetch-reference --assembly "$acc" --check
done
whale fetch-reference --assembly GCF_011004845.1 --proteins   # pike: the ortholog outgroup
whale fetch-reference --assembly GCA_023634145.1              # grayling: genome only
whale prepare-proteomes
```

Activate the Python environment first, so `sbatch` passes `whale` on to the
job, then submit it:

```bash
mamba activate /gscratch/srlab/$USER/blue-moni/py
sbatch fetch_refs.sbatch
```

The job resumes where it stopped: files already downloaded with NCBI's MD5
are reused.

**Send back:** the end of the log, from
`tail -40 /gscratch/srlab/$USER/blue-moni/fetch_refs_*.log`. If a bundle
fails, the problem is usually that NCBI's annotation release has changed
since 2026-12-19 (`does not name the registered release`); the log names the
new release, and the registry entry is updated to match.

## Not needed yet

- **`gh auth login` on klone**: needed once studies are claimed and run from
  klone (Phase 3), because the head job pushes the study branch.
- **raven**: the FASTQ mirror (Phase 4) runs there and needs the same SSH key
  setup to gannet as step 3.
