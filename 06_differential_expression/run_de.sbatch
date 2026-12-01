#!/bin/bash
#SBATCH --job-name=iceplant_edgeR
#SBATCH --account=kirst
#SBATCH --qos=kirst
#SBATCH --cpus-per-task=4
#SBATCH --mem=24gb
#SBATCH --time=02:00:00
#SBATCH --output=/blue/kirst/wendellpereira/ice_plant/ice_plant_RNAseq/de_edgeR/logs/de_edgeR_%j.log
set -euo pipefail
unset APPTAINER_DOCKER_USERNAME APPTAINER_DOCKER_PASSWORD
module load R/4.5

cd /blue/kirst/wendellpereira/ice_plant/ice_plant_RNAseq/de_edgeR
STEPS="01_prepare 02_qc 03_glm_contrasts 04_rhythm 05_clusters 06_gene_panel"

for run in "--exclude=D21_0AM_C2" ""; do
  echo "=== run: ${run:-all samples} ==="
  for s in $STEPS; do
    echo "--- $s ($(date +%T))"
    Rscript "scripts/$s.R" $run
  done
done

echo "--- 07_sensitivity"
Rscript scripts/07_sensitivity.R

if [[ -s /blue/kirst/wendellpereira/ice_plant/eviann_annotation_v2/go_annotation/gene2go.long.tsv ]]; then
  echo "--- 08_go_enrichment"
  Rscript scripts/08_go_enrichment.R --exclude=D21_0AM_C2
fi
Rscript -e 'suppressMessages({library(edgeR); library(ComplexHeatmap); library(ggplot2); library(openxlsx); library(cluster); library(clusterProfiler); library(GOSemSim)}); sessionInfo()' \
  > results/sessionInfo.txt
echo "done $(date)"
