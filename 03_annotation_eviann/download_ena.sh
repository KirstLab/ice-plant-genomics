#!/usr/bin/env bash
set -uo pipefail
cd "$(dirname "$0")"
MAN=download_manifest.tsv
JOBS="${JOBS:-8}"
mkdir -p fastq logs
: > logs/tasks.tsv
awk -F'\t' 'NR>1{
  n=split($5,u,";"); split($6,m,";")
  for(i=1;i<=n;i++) if(u[i]!="") print $2"\t"u[i]"\t"m[i]
}' "$MAN" > logs/tasks.tsv
echo "files to fetch: $(wc -l < logs/tasks.tsv)  (parallel=$JOBS)"

fetch_one() {
  IFS=$'\t' read -r run url want <<< "$1"
  out="fastq/$(basename "$url")"
  if [ -s "$out" ] && [ "$(md5sum "$out" | cut -d' ' -f1)" = "$want" ]; then
    echo "SKIP $run $(basename "$out")"; return 0
  fi
  for a in 1 2 3; do
    wget -q -c -T 60 -O "$out" "https://$url" && break
    sleep $((a*10))
  done
  got=$(md5sum "$out" 2>/dev/null | cut -d' ' -f1)
  if [ "$got" = "$want" ]; then echo "OK   $run $(basename "$out")"
  else echo "FAIL $run $(basename "$out")" >&2; echo "$run" >> logs/failed_runs.txt; return 1
  fi
}
export -f fetch_one
: > logs/failed_runs.txt
xargs -a logs/tasks.tsv -d'\n' -P "$JOBS" -I{} bash -c 'fetch_one "$@"' _ {}
nf=$(grep -c . logs/failed_runs.txt 2>/dev/null || echo 0)
echo "=== complete. failed files: $nf ==="
[ "$nf" -gt 0 ] && { echo "see logs/failed_runs.txt"; exit 1; }
echo "ALL FILES VERIFIED"
