#!/bin/bash
set -euo pipefail

gff3_merge -s -d ICE_V1_MAKER2-RUN2_master_datastore_index.log > ICE_V1_MAKER2-RUN2.all.maker.gff
gff3_merge -n -s -d ICE_V1_MAKER2-RUN2_master_datastore_index.log > ICE_V1_MAKER2-RUN2.all.maker.noSeq.gff

mkdir -p SNAP_TRAIN_AED50-100bp
cd SNAP_TRAIN_AED50-100bp

maker2zff -x 0.50 -l 100 -d ../ICE_V1_MAKER2-RUN2_master_datastore_index.log
mv genome.dna ice_rnd1.zff.length100_aed0.50.dna
mv genome.ann ice_rnd1.zff.length100_aed0.50.ann

fathom ice_rnd1.zff.length100_aed0.50.ann ice_rnd1.zff.length100_aed0.50.dna -gene-stats > gene-stats.log 2>&1
fathom ice_rnd1.zff.length100_aed0.50.ann ice_rnd1.zff.length100_aed0.50.dna -validate > validate.log 2>&1

grep warnings validate.log | cut -f2 -d ' ' > bad_models
/home/bbarbazuk/bin/removed_models_w_warnings.pl bad_models ice_rnd1.zff.length100_aed0.50.ann > ice_rnd1.zff.length100_aed0.50.corrected.ann

fathom ice_rnd1.zff.length100_aed0.50.corrected.ann ice_rnd1.zff.length100_aed0.50.dna -validate > validate_corrected.log 2>&1
fathom ice_rnd1.zff.length100_aed0.50.corrected.ann ice_rnd1.zff.length100_aed0.50.dna -categorize 1000 > categorize.log 2>&1
fathom uni.ann uni.dna -export 1000 -plus > uni-plus.log 2>&1

mkdir -p params
cd params
forge ../export.ann ../export.dna > ../forge.log 2>&1
cd ..

hmm-assembler.pl ice_rnd1.zff.length100_aed0.50 params > ice_rnd2.zff.length100_aed0.50.hmm

module load perl
perl /home/bbarbazuk/bin/zff2augustus_gbk.pl > augustus.gbk
perl /apps/augustus/3.3.2/bin/randomSplit.pl augustus.gbk 100

export AUGUSTUS_CONFIG_PATH=/orange/barbazuk/AUGUSTUS_3_4_0_Config/config
perl /apps/augustus/3.3.2/bin/new_species.pl --AUGUSTUS_CONFIG_PATH=/orange/barbazuk/AUGUSTUS_3_4_0_Config/config --species ICE_SELF_TRAINED

module load augustus
/apps/augustus/3.3.2/bin/etraining --species=ICE_SELF_TRAINED augustus.gbk.train
augustus --species=ICE_SELF_TRAINED augustus.gbk.test | tee ICE_SELF_training.out
