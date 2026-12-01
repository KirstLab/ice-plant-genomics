#!/bin/bash
#SBATCH --job-name=v2_interpro
#SBATCH --account=kirst
#SBATCH --qos=kirst
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=/blue/kirst/wendellpereira/ice_plant/eviann_annotation_v2/go_annotation/logs/%x.%j.log
set -euo pipefail
unset APPTAINER_DOCKER_USERNAME APPTAINER_DOCKER_PASSWORD
cd /blue/kirst/wendellpereira/ice_plant/eviann_annotation_v2/go_annotation
TMP="${SLURM_TMPDIR:-/scratch/local/${SLURM_JOB_ID}}/interpro_tmp"
mkdir -p "$TMP"
module load iprscan/5.75-106.0
interproscan.sh -i proteins.unique.faa -t p -cpu "$SLURM_CPUS_PER_TASK" -goterms -iprlookup \
  -f TSV,GFF3 -b interpro/iceplant_v2 -T "$TMP" -dp
