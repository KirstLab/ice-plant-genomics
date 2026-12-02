#!/bin/bash
#SBATCH --job-name=RepeatModeler
#SBATCH -o /blue/barbazuk/bbarbazuk/ICE/REPEATS/logs/RepeatModeler.out
#SBATCH -e /blue/barbazuk/bbarbazuk/ICE/REPEATS/logs/RepeatModeler.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=bbarbazuk@ufl.edu
#SBATCH --nodes 1
#SBATCH --ntasks 10
#SBATCH --mem-per-cpu=4gb
#SBATCH -t 7-00:00:00
#SBATCH --qos=barbazuk

REFERENCE='/orange/barbazuk/bbarbazuk/ICE_PLANT/Ice'

module load repeatmodeler
module load ltr_finder
module load ltrretriever

BuildDatabase -name Ice Ice_Assembly.fasta
RepeatModeler -pa 9 -LTRStruct -database ${REFERENCE} >& /blue/barbazuk/bbarbazuk/ICE/REPEATS/Ice.RepeatModeler.out
