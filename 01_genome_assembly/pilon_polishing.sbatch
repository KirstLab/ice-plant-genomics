#!/bin/bash
#SBATCH --job-name=Pilon
#SBATCH --output=PilonIlluminaPolishing.out
#SBATCH --error=PilonIlluminaPolishing.err
#SBATCH --time=3-23:58:00
#SBATCH --account=kirst
#SBATCH --qos=kirst-b
#SBATCH --nodes=1
#SBATCH --ntasks=5
#SBATCH --cpus-per-task=8
#SBATCH --mem=300GB

gunzip -c /orange/kirst/IcePlant/IcePlantShortRead.fastq.gz > IcePlantShortRead.fastq

module load bowtie2
module load samtools
module load pilon

bowtie2-build IcePlantShearELFFlye-withScaffolds/assembly.fasta BowtieIndexIcePlant_Round0
bowtie2 -x BowtieIndexIcePlant_Round0 -U IcePlantShortRead.fastq -S IcePlantNanoIllumina_Round0.sam
samtools view -bS IcePlantNanoIllumina_Round0.sam > IcePlantNanoIllumina_Round0.bam
samtools sort IcePlantNanoIllumina_Round0.bam -o IcePlantNanoIllumina_Round0_Sorted.bam
samtools index IcePlantNanoIllumina_Round0_Sorted.bam
pilon --genome IcePlantShearELFFlye-withScaffolds/assembly.fasta --fix all --bam IcePlantNanoIllumina_Round0_Sorted.bam --output PilonPolishing_Round1 -Xmx30g --threads 4

bowtie2-build PilonPolishing_Round1.fasta BowtieIndexIcePlant_Round1
bowtie2 -x BowtieIndexIcePlant_Round1 -U IcePlantShortRead.fastq -S IcePlantNanoIllumina_Round1.sam
samtools view -bS IcePlantNanoIllumina_Round1.sam > IcePlantNanoIllumina_Round1.bam
samtools sort IcePlantNanoIllumina_Round1.bam -o IcePlantNanoIllumina_Round1_Sorted.bam
samtools index IcePlantNanoIllumina_Round1_Sorted.bam
pilon --genome PilonPolishing_Round1.fasta --fix all --bam IcePlantNanoIllumina_Round1_Sorted.bam --output PilonPolishing_Round2 -Xmx30g --threads 4

sed 's/_pilon//g' PilonPolishing_Round2.fasta > IcePlantAssembly_Polished.fasta
