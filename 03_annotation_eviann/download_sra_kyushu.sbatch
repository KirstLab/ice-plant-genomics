#!/bin/bash
#SBATCH --job-name=sra_kyushu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=12:00:00
#SBATCH --output=/orange/kirst/share/Ice_plant_RNAseq_from_NCBI/logs/sra_kyushu_%j.out
#SBATCH --qos=kirst
#SBATCH --account=kirst
set -uo pipefail
module load conda/26.7
conda activate sratools3
cd /orange/kirst/share/Ice_plant_RNAseq_from_NCBI
mkdir -p fastq logs sra_tmp
RUNS="SRR35187366 SRR35187367 SRR35187368 SRR35187369 SRR35187370 SRR35187371"
date
for r in $RUNS; do
  if [ -s "fastq/${r}_1.fastq.gz" ] && [ -s "fastq/${r}_2.fastq.gz" ]; then
    echo "SKIP $r (already present)"; continue
  fi
  echo "=== $r ==="
  prefetch --max-size u -O sra_tmp "$r" || { echo "PREFETCH FAIL $r" >&2; continue; }
  fasterq-dump --split-files --threads 8 --temp sra_tmp -O fastq "sra_tmp/$r" \
    || { echo "DUMP FAIL $r" >&2; continue; }
  pigz -p 8 -f "fastq/${r}_1.fastq" "fastq/${r}_2.fastq" 2>/dev/null || gzip -f "fastq/${r}_1.fastq" "fastq/${r}_2.fastq"
  rm -rf "sra_tmp/$r"
  echo "OK $r"
done
date
echo "kyushu runs present: $(ls fastq/SRR351873*_1.fastq.gz 2>/dev/null | wc -l)/6"
