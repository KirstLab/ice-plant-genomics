#!/bin/bash
#SBATCH --job-name=blastp
#SBATCH -o blast_sbatch.out
#SBATCH -e blast_sbatch.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=bbarbazuk@ufl.edu
#SBATCH --account=barbazuk
#SBATCH --qos=barbazuk
#SBATCH --nodes 1
#SBATCH --ntasks 24
#SBATCH --mem-per-cpu=2gb
#SBATCH -t 60:00:00

module load ncbi_blast

blastp -query /blue/barbazuk/bbarbazuk/ICE/MAKER1/MAKER2-run3/ICE_V1_MAKER2-RUN3.maker.output/FXL_ANNO/ICE_V1_MAKER2-RUN3.all.maker.proteins.fasta -db /blue/barbazuk/bbarbazuk/UNIPROT/08032022/uniprot_sprot.fasta -evalue 1e-6 -max_hsps 1 -max_target_seqs 1 -outfmt 6 -out output.blastp -num_threads 24
