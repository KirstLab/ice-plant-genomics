#!/bin/bash
#SBATCH --job-name=FLYEELFAssemblies
#SBATCH --output=FLYEELFAssemblies_%j.out
#SBATCH --error=FLYEELFAssemblies%j.err
#SBATCH --time=3-23:58:00
#SBATCH --account=kirst
#SBATCH --qos=kirst
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=200gb

date;hostname;pwd

module load flye

flye --nano-raw /orange/kirst/IcePlant/NS2649/220331_NS2649_MKirst_Sheared-ELF-AMP_F1/no_sample/20220331_1858_1F_PAK54215_19f537a3/fastq_pass/IceplantELF.fastq.gz --out-dir IcePlantShearELFFlye-withScaffolds --scaffold --threads 20 --asm-coverage 50 --genome-size 300m
