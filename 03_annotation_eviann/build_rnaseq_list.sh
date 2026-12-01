#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
PREV=../eviann_annotation/my_rnaseq.txt
NCBI=/orange/kirst/share/Ice_plant_RNAseq_from_NCBI
MAN=$NCBI/download_manifest.tsv
OUT=my_rnaseq.txt

grep . "$PREV" > "$OUT"
n_prev=$(grep -c . "$OUT")

added=0; missing=0
while IFS=$'\t' read -r proj run layout bytes ftp md5; do
  [ "$proj" = "bioproject" ] && continue
  if [ "$layout" = "PAIRED" ]; then
    r1=$NCBI/fastq/${run}_1.fastq.gz; r2=$NCBI/fastq/${run}_2.fastq.gz
    if [ -s "$r1" ] && [ -s "$r2" ]; then echo "$r1 $r2 fastq" >> "$OUT"; added=$((added+1))
    else missing=$((missing+1)); echo "  MISSING paired: $run" >&2; fi
  else
    r1=$NCBI/fastq/${run}.fastq.gz
    if [ -s "$r1" ]; then echo "$r1 fastq" >> "$OUT"; added=$((added+1))
    else missing=$((missing+1)); echo "  MISSING single: $run" >&2; fi
  fi
done < "$MAN"

for run in SRR35187366 SRR35187367 SRR35187368 SRR35187369 SRR35187370 SRR35187371; do
  r1=$NCBI/fastq/${run}_1.fastq.gz; r2=$NCBI/fastq/${run}_2.fastq.gz
  if [ -s "$r1" ] && [ -s "$r2" ]; then echo "$r1 $r2 fastq" >> "$OUT"; added=$((added+1)); fi
done

echo "previous samples : $n_prev"
echo "NCBI samples added: $added   (missing/skipped: $missing)"
echo "total samples    : $(grep -c . "$OUT")"
echo
echo "sanity: no QuantSeq accessions present -> $(grep -c 'SRR2672' "$OUT" || true) (must be 0)"
