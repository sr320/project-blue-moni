# Where this project's files live on klone (UW Hyak). Source this in every
# job script and login shell that runs `whale` or Nextflow for Blue Moni:
#
#     source config/klone.env.sh
#
# Under this project's own directories (PLAN.md §6.2):
#   /gscratch/srlab     files used again and again: reference genomes and their
#                       indexes, the Nextflow work directory
#   /gscratch/coenv     files on their way somewhere else: FASTQ staged from
#                       gannet, and outputs waiting to be uploaded to gannet.
#                       A lab fileset, not purged, but the copy of record is
#                       on gannet: clear a study once its run is recorded.
#                       (Red Whale used /gscratch/scrubbed; it sits near 97%
#                       full, and a full scrubbed fails every write.)
#
# These paths are this project's own. White Whale and Red Whale use the same WHALE_*
# variable names, so do not put them in a shell profile its jobs also read.

export WHALE_REFERENCE="/gscratch/srlab/${USER}/blue-moni/reference"
export WHALE_WORKDIR="/gscratch/srlab/${USER}/blue-moni/work"
export WHALE_RAW="/gscratch/coenv/${USER}/blue-moni/raw"
export WHALE_METHYLOMES="/gscratch/coenv/${USER}/blue-moni/methylomes"
export WHALE_APPTAINER_CACHEDIR="/gscratch/scrubbed/${USER}/whale/apptainer-cache"   # shared with the whale projects: same images
export NXF_TEMP="/gscratch/srlab/${USER}/blue-moni/tmp"

# Nextflow comes from a conda environment on srlab (with its own Java), made
# once with:
#     mamba create -y -p /gscratch/srlab/$USER/blue-moni/nxf -c conda-forge -c bioconda nextflow
# NXF_VER pins the version the workflows were tested on, whatever conda
# installed; NXF_HOME keeps Nextflow's downloads off the home quota.
export NXF_HOME="/gscratch/srlab/${USER}/blue-moni/nxf_home"
export NXF_VER="26.04.6"
case ":${PATH}:" in
    *":/gscratch/srlab/${USER}/blue-moni/nxf/bin:"*) ;;
    *) export PATH="/gscratch/srlab/${USER}/blue-moni/nxf/bin:${PATH}" ;;
esac

mkdir -p "$WHALE_REFERENCE" "$WHALE_WORKDIR" "$WHALE_RAW" "$WHALE_METHYLOMES" "$NXF_TEMP" "$NXF_HOME"
