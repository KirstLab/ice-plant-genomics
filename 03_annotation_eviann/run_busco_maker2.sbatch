#!/bin/bash
#SBATCH --job-name=busco_maker2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32gb
#SBATCH --time=08:00:00
#SBATCH --output=/blue/kirst/wendellpereira/ice_plant/eviann_annotation_v2/BUSCO/busco_maker2_%j.out
#SBATCH --qos=kirst
#SBATCH --account=kirst
set -uo pipefail
module load busco/6.1.0
cd /blue/kirst/wendellpereira/ice_plant/eviann_annotation_v2/BUSCO
date
busco -i maker2_proteins.faa \
      -m proteins \
      -l eudicotyledons_odb12.2 \
      --download_path busco_downloads \
      --offline \
      -o maker2_eudicotyledons_odb12 \
      -c 16 -f
date
