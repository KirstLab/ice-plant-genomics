#!/usr/bin/env bash
set -euo pipefail

QUERY='txid3524[Organism:exp]'
CHUNK=500
OUT=proteins_txid3524.faa

if ! command -v esearch >/dev/null 2>&1; then
  source /etc/profile.d/modules.sh 2>/dev/null || true
  module load conda/26.7 >/dev/null 2>&1 || true
  conda activate eviann >/dev/null 2>&1 || true
fi
command -v esearch >/dev/null 2>&1 || {
  echo "ERROR: esearch/efetch not found. Run: module load conda/26.7 && conda activate eviann" >&2
  exit 1
}

if [ -n "${NCBI_API_KEY:-}" ]; then
  KEYARG=(--data-urlencode "api_key=$NCBI_API_KEY")
  THROTTLE=0.12
else
  KEYARG=()
  THROTTLE=0.40
  echo "NOTE: NCBI_API_KEY not set; throttling to 3 req/s. Get a key at" >&2
  echo "      https://www.ncbi.nlm.nih.gov/account/settings/ to run ~3x faster." >&2
fi

expected=$(esearch -db protein -query "$QUERY" \
           | xtract -pattern ENTREZ_DIRECT -element Count)
echo "NCBI reports $expected proteins for $QUERY"

if [ ! -s acc.txt ] || [ "$(wc -l < acc.txt)" -ne "$expected" ]; then
  echo "fetching accession list (this takes a while)..."
  esearch -db protein -query "$QUERY" | efetch -format acc > acc.txt.tmp
  got=$(wc -l < acc.txt.tmp)
  if [ "$got" -ne "$expected" ]; then
    echo "ERROR: accession list truncated: got $got, expected $expected. Re-run to retry." >&2
    exit 1
  fi
  mv acc.txt.tmp acc.txt
fi
echo "accessions: $(wc -l < acc.txt)"

if [ ! -d parts ]; then
  mkdir parts
  split -l "$CHUNK" -d -a 6 acc.txt parts/p
fi

mkdir -p chunks
rm -f failed_parts.txt
total_parts=$(ls parts/p* | wc -l)
n=0
for f in parts/p*; do
  n=$((n + 1))
  out="chunks/$(basename "$f").fa"
  want=$(wc -l < "$f")

  if [ -s "$out" ] && [ "$(grep -c '^>' "$out" || true)" -eq "$want" ]; then
    continue
  fi

  for attempt in 1 2 3 4 5; do
    curl -s --max-time 600 -o "$out.tmp" \
      --data-urlencode "db=protein" \
      --data-urlencode "rettype=fasta" \
      --data-urlencode "retmode=text" \
      "${KEYARG[@]}" \
      --data-urlencode "id=$(paste -s -d, "$f")" \
      https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi || true

    got=$(grep -c '^>' "$out.tmp" 2>/dev/null || true)
    if [ "${got:-0}" -eq "$want" ]; then
      mv "$out.tmp" "$out"
      break
    fi
    echo "retry $(basename "$f"): got ${got:-0}/$want (attempt $attempt)" >&2
    sleep $((attempt * 5))
    if [ "$attempt" -eq 5 ]; then echo "$f" >> failed_parts.txt; fi
  done

  if [ $((n % 100)) -eq 0 ]; then echo "  ... $n / $total_parts chunks done"; fi
  sleep "$THROTTLE"
done

cat chunks/p*.fa > "$OUT"
written=$(grep -c '^>' "$OUT")
echo "sequences written: $written (expected $expected)"

if [ -s failed_parts.txt ]; then
  echo "WARNING: $(wc -l < failed_parts.txt) chunks failed; see failed_parts.txt. Re-run to retry them." >&2
  exit 1
fi
if [ "$written" -ne "$expected" ]; then
  echo "WARNING: count mismatch ($written vs $expected). Re-run to fill gaps." >&2
  exit 1
fi
echo "OK: $OUT is complete."
