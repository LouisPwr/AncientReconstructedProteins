#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# Stream a list of raw MMseqs2 nr TSVs (one bam_base per line) through nr_tophit.awk, one file at a time.
# Usage: run_nr_stream.sh <list_of_bam_bases>
# Output: $SCR/nrtop/<bam_base>.nrtop.tsv (no header); file stats appended to $OUT/logs/nr_stream_stats.tsv
set -euo pipefail
P=${ANCPROT_PROJECT:?}
OUT=${ANCPROT_WORK:?}/01_perorf_damage
SCR=${ANCPROT_TMP:?}/a1
mkdir -p "$SCR/nrtop"
while read -r b; do
    [ -z "$b" ] && continue
    f="$P/data/results/assembly-prokka-mmseqs-nr/${b/.raw-derep.mapping./.raw-derep.prokka.}.tsv"
    o="$SCR/nrtop/$b.nrtop.tsv"
    [ -s "$o" ] && continue
    t0=$(date +%s)
    nice -n 19 ionice -c 3 mawk -f "$(dirname "$(readlink -f "$0")")/nr_tophit.awk" -v tag="$b" "$f" > "$o.tmp" 2> "$o.stats"
    mv "$o.tmp" "$o"
    t1=$(date +%s)
    echo -e "$(cat "$o.stats")\t$((t1-t0))" >> "$OUT/logs/nr_stream_stats.tsv"
    rm -f "$o.stats"
done < "$1"
