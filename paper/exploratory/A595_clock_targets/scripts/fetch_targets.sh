#!/usr/bin/env bash
# ChIP-Atlas "target genes" tables (peaks within 1 kb of the start site): gene and average score only. Data, never executed.
#   fetch_targets.sh <genome> <max_mb> <factor ...>
set -u
D=${SCCC_DATA:-/mnt/max8tb/data/CoPhaser_data/cancer_circadian}/reference/chipatlas_targets
g=$1; max=$2; shift 2
for t in "$@"; do
  f=$D/$g/$t.tsv.gz; u=https://chip-atlas.dbcls.jp/data/$g/target/$t.1.tsv
  [ -s "$f" ] && continue
  n=$(curl -sI -m 30 "$u" | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}')
  if [ -z "$n" ] || [ "$n" -gt $((max * 1000000)) ]; then echo "$g $t skipped ${n:-missing}"; continue; fi
  curl -s -m 600 "$u" | cut -f1,2 | gzip > "$f.part" && mv "$f.part" "$f" && echo "$g $t $n $(sha256sum "$f" | cut -c1-16)" >> "$D/$g.fetched.txt"
  sleep 0.5
done
echo "$g done $(ls $D/$g/*.gz | wc -l)"
