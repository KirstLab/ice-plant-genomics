#!/bin/bash
set -euo pipefail
mkdir -p external/sedum/fastq results/sedum/trim results/sedum/salmon
salmon index -t results/sedum/reference/gentrome.fa.gz -d results/sedum/reference/decoys.txt -i results/sedum/reference/salmon_index_k31 -k 31 --keepDuplicates -p 8
tail -n +2 data/sedum/ena_filereport.tsv | while IFS=$'\t' read -r run title layout instrument reads bases ftp bytes md5; do
  for i in 1 2; do
    url=$(echo "$ftp" | cut -d';' -f$i)
    sum=$(echo "$md5" | cut -d';' -f$i)
    out=external/sedum/fastq/$(basename "$url")
    [ -f "$out" ] || curl -s -f -L -o "$out" "https://$url"
    [ "$(openssl md5 -r "$out" | cut -d' ' -f1)" = "$sum" ]
  done
  trim_galore --paired --cores 2 --dont_gzip -o results/sedum/trim/$run external/sedum/fastq/${run}_1.fastq.gz external/sedum/fastq/${run}_2.fastq.gz
  salmon quant -i results/sedum/reference/salmon_index_k31 -l ISR -1 results/sedum/trim/$run/${run}_1_val_1.fq -2 results/sedum/trim/$run/${run}_2_val_2.fq -p 8 --geneMap results/sedum/reference/tx2gene.tsv -o results/sedum/salmon/$run
  rm -rf results/sedum/trim/$run external/sedum/fastq/${run}_1.fastq.gz external/sedum/fastq/${run}_2.fastq.gz
done
