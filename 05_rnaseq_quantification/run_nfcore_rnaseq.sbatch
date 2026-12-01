#!/bin/bash
#SBATCH --job-name=nfcore_rnaseq_iceplant
#SBATCH --account=kirst
#SBATCH --qos=kirst-b
#SBATCH --partition=hpg-default
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/nfcore_rnaseq_%j.out
#SBATCH --error=logs/nfcore_rnaseq_%j.err

set -euo pipefail

PROJECT_DIR=/blue/kirst/wendellpereira/ice_plant/ice_plant_RNAseq
cd "$PROJECT_DIR"
mkdir -p logs results work

module purge
module load nextflow/25.04.7
module load apptainer/1.4.2

export NXF_OPTS='-Xms1g -Xmx8g'
export NXF_ANSI_LOG=false
export NXF_SINGULARITY_CACHEDIR=/blue/kirst/wendellpereira/singularity_cache
export SINGULARITY_CACHEDIR="$NXF_SINGULARITY_CACHEDIR"
export APPTAINER_CACHEDIR=/blue/kirst/wendellpereira/.apptainer_cache
export APPTAINER_TMPDIR=/blue/kirst/wendellpereira/.apptainer_tmp
export SINGULARITY_TMPDIR="$APPTAINER_TMPDIR"
mkdir -p "$NXF_SINGULARITY_CACHEDIR" "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"

unset APPTAINER_DOCKER_USERNAME APPTAINER_DOCKER_PASSWORD || true
unset SINGULARITY_DOCKER_USERNAME SINGULARITY_DOCKER_PASSWORD || true

echo "Host           : $(hostname)"
echo "SLURM job id   : ${SLURM_JOB_ID:-NA}"
echo "Started        : $(date)"
nextflow -v

nextflow run nf-core/rnaseq \
    -r 3.26.0 \
    -profile singularity \
    -c "${PROJECT_DIR}/hipergator.config" \
    -work-dir "${PROJECT_DIR}/work" \
    -resume \
    --input  "${PROJECT_DIR}/samplesheet.csv" \
    --outdir "${PROJECT_DIR}/results" \
    --fasta  "${PROJECT_DIR}/IcePlantAssembly_Polished.fasta" \
    --gtf    "${PROJECT_DIR}/references/iceplant_eviann_v2.gtf" \
    --aligner star_salmon \
    --save_reference \
    --multiqc_title "Ice plant Day-21 diel RNA-seq (STAR + Salmon, EviAnn v2)"

echo "Finished       : $(date)"
