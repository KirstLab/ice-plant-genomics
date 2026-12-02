#!/bin/bash
#SBATCH --job-name=iprscan
#SBATCH -o iprscan.out
#SBATCH -e iprscan.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=bbarbazuk@ufl.edu
#SBATCH --qos=barbazuk
#SBATCH --account=barbazuk
#SBATCH --nodes 1
#SBATCH --ntasks 24
#SBATCH --mem-per-cpu=2gb
#SBATCH -t 72:00:00

module add iprscan

interproscan.sh --cpu 24 -appl pfam -dp -f TSV -goterms -iprlookup -pa MetaCyc -t p -i /blue/barbazuk/bbarbazuk/ICE/MAKER1/MAKER2-run3/ICE_V1_MAKER2-RUN3.maker.output/FXL_ANNO/ICE_V1_MAKER2-RUN3.all.maker.proteins.fasta -o output.iprscan
