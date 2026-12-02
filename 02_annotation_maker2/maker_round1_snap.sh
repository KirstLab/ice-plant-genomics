#!/bin/bash
set -euo pipefail

gff3_merge -s -d ICE_V1_MAKER2-RUN1_master_datastore_index.log > ICE_V1_MAKER2-RUN1.all.maker.gff
gff3_merge -n -s -d ICE_V1_MAKER2-RUN1_master_datastore_index.log > ICE_V1_MAKER2-RUN1.all.maker.noSeq.gff

awk '{ if ($2 ~ "repeat") print $0 }' ICE_V1_MAKER2-RUN1.all.maker.noSeq.gff > ICE_V1_MAKER2-RUN1.all.maker.repeats.gff
awk '{ if ($2 == "protein2genome") print $0 }' ICE_V1_MAKER2-RUN1.all.maker.noSeq.gff > ICE_V1_MAKER2-RUN1.all.maker.protein2genome.gff
awk '{ if ($2 == "est2genome") print $0 }' ICE_V1_MAKER2-RUN1.all.maker.noSeq.gff > ICE_V1_MAKER2-RUN1.all.maker.est2genome.gff

mkdir -p SNAP_rnd1
cd SNAP_rnd1

maker2zff -x 0.25 -l 50 -d ../ICE_V1_MAKER2-RUN1_master_datastore_index.log
mv genome.dna ice_rnd1.zff.length50_aed0.25.dna
mv genome.ann ice_rnd1.zff.length50_aed0.25.ann

fathom ice_rnd1.zff.length50_aed0.25.ann ice_rnd1.zff.length50_aed0.25.dna -gene-stats > gene-stats.log 2>&1
fathom ice_rnd1.zff.length50_aed0.25.ann ice_rnd1.zff.length50_aed0.25.dna -validate > validate.log 2>&1
fathom ice_rnd1.zff.length50_aed0.25.ann ice_rnd1.zff.length50_aed0.25.dna -categorize 1000 > categorize.log 2>&1
fathom uni.ann uni.dna -export 1000 -plus > uni-plus.log 2>&1

mkdir -p params
cd params
forge ../export.ann ../export.dna > ../forge.log 2>&1
cd ..

hmm-assembler.pl ice_rnd1.zff.length50_aed0.25 params > ice_rnd1.zff.length50_aed0.25.hmm
