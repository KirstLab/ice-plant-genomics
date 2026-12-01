#!/bin/bash
#SBATCH --job-name=Busco
#SBATCH --out Busco.out
#SBATCH --account=kirst
#SBATCH --qos=kirst
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=270GB
#SBATCH --time=8-00

ml busco
busco -i /blue/kirst/noeperron/IcePlantGenomePolished/IcePlantAssembly_Polished.fasta -l embryophyta_odb10 -o BuscoResults -m genome
