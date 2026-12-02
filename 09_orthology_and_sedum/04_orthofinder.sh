#!/bin/bash
set -euo pipefail
mkdir -p results/orthologs/orthofinder_input
cp results/orthologs/proteomes/{Atha,Brap,Bvul,Kfed,Mcry,Salb,Sole,Vvin}.fa results/orthologs/orthofinder_input/
OMP_NUM_THREADS=1 orthofinder -f results/orthologs/orthofinder_input -s data/orthologs/species_tree.nwk -M msa -t 16 -a 2 -X -n APG8
