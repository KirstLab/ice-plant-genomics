#!/bin/bash
#SBATCH --job-name=fetch_prot
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=08:00:00
#SBATCH --output=fetch_proteins_%j.out
#SBATCH --qos=kirst
#SBATCH --account=kirst

cd /blue/kirst/wendellpereira/ice_plant/eviann_annotation
pwd; hostname; date
bash fetch_proteins.sh
date
