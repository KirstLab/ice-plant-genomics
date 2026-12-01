#!/bin/bash
#SBATCH --job-name=ena_dl
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8gb
#SBATCH --time=24:00:00
#SBATCH --output=/orange/kirst/share/Ice_plant_RNAseq_from_NCBI/logs/ena_dl_%j.out
#SBATCH --qos=kirst
#SBATCH --account=kirst
cd /orange/kirst/share/Ice_plant_RNAseq_from_NCBI
date; bash download_ena.sh; date
