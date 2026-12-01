#!/bin/bash
#SBATCH --job-name=iceplant_GO
#SBATCH --account=kirst
#SBATCH --qos=kirst
#SBATCH --cpus-per-task=2
#SBATCH --mem=20gb
#SBATCH --time=02:00:00
#SBATCH --output=/blue/kirst/wendellpereira/ice_plant/ice_plant_RNAseq/de_edgeR/logs/go_enrichment_%j.log
set -euo pipefail
unset APPTAINER_DOCKER_USERNAME APPTAINER_DOCKER_PASSWORD
GO=/blue/kirst/wendellpereira/ice_plant/eviann_annotation_v2/go_annotation
python3 $GO/merge_gene2go.py --groups $GO/protein_groups.tsv \
  --eggnog $GO/eggnog/iceplant_v2.emapper.annotations \
  --interpro-tsv $GO/interpro/iceplant_v2.tsv --outdir $GO
module load R/4.5
cd /blue/kirst/wendellpereira/ice_plant/ice_plant_RNAseq/de_edgeR
Rscript scripts/08_go_enrichment.R --exclude=D21_0AM_C2
echo "done $(date)"
