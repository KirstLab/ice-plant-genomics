#!/bin/sh
#SBATCH --job-name=eviann_v2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=160gb
#SBATCH --time=6-23:00:00
#SBATCH --output=eviann_v2_%j.out
#SBATCH --qos=kirst
#SBATCH --account=kirst

pwd; hostname; date

module load conda/26.7
conda activate eviann

eviann.sh -t 32 \
  -g IcePlantAssembly_Polished.fasta \
  -r my_rnaseq.txt \
  -p Caryophyllales_proteins_NCBI_sept_16_2026.fasta \
  -s uniprot_sprot.fasta \
  -c ICE_V1_polished_MAKER2_AllModels.gff \
  --functional

date
