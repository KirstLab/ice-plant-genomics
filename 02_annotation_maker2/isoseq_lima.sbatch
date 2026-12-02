#!/bin/bash
#SBATCH --job-name=isoseq_classify
#SBATCH -o /blue/barbazuk/bbarbazuk/ICE/IsoSeq/Classify.out
#SBATCH -e /blue/barbazuk/bbarbazuk/ICE/IsoSeq/Classify.err
#SBATCH --mail-type=FAIL,START
#SBATCH --mail-user=bbarbazuk@ufl.edu
#SBATCH --qos=barbazuk
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --partition=hpg1-compute
#SBATCH --mem-per-cpu=4gb
#SBATCH -t 400:00:00

module load pacbio/8.0.0

lima --dump-clips --peek-guess -j 48 /orange/barbazuk/bbarbazuk/ICE_PLANT/IsoSeq/m64219e_220601_172629.hifi_reads.bam /orange/barbazuk/bbarbazuk/ICE_PLANT/IsoSeq/primers.fa ./m64219e_220601_172629.hifi_reads.DMUX.ccs.bam --isoseq
