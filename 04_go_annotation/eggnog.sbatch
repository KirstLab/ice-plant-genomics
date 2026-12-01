#!/bin/bash
#SBATCH --job-name=v2_eggnog
#SBATCH --account=kirst
#SBATCH --qos=kirst
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/blue/kirst/wendellpereira/ice_plant/eviann_annotation_v2/go_annotation/logs/%x.%j.log
set -euo pipefail
unset APPTAINER_DOCKER_USERNAME APPTAINER_DOCKER_PASSWORD
cd /blue/kirst/wendellpereira/ice_plant/eviann_annotation_v2/go_annotation
SCRATCH="${SLURM_TMPDIR:-/scratch/local/${SLURM_JOB_ID}}/eggnog"
mkdir -p "$SCRATCH" eggnog/tmp
module load eggnog-mapper/2.1.13
emapper.py -i proteins.unique.faa --itype proteins --cpu "$SLURM_CPUS_PER_TASK" \
  --go_evidence non-electronic --output iceplant_v2 --output_dir eggnog \
  --scratch_dir "$SCRATCH" --temp_dir eggnog/tmp --override
