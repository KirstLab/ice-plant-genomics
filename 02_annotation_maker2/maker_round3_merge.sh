#!/bin/bash
set -euo pipefail

gff3_merge -s -d ICE_V1_MAKER2-RUN3_master_datastore_index.log > ICE_V1_MAKER2-RUN3.all.maker.gff
gff3_merge -n -s -d ICE_V1_MAKER2-RUN3_master_datastore_index.log > ICE_V1_MAKER2-RUN3.all.maker.noSeq.gff
fasta_merge -d ICE_V1_MAKER2-RUN3_master_datastore_index.log
mkdir -p FXL_ANNO
