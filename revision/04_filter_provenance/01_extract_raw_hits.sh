#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# A4 step 1 (NEW code, GBE revision, Dec 2026).
# For each of the 48 raw MMseqs2 nr TSVs (run x assembler) that contribute to the 2,004 folded ORFs,
# keep every row whose line contains "<orf_id>\t" (fixed-string grep; column-1 exactness is re-checked
# in 02_build_tables.py). One process at a time (thread budget 1), idle I/O priority.
# Usage: bash 01_extract_raw_hits.sh SCRATCHDIR
# Input : SCRATCHDIR/raw_files.tsv and SCRATCHDIR/patterns/*.pat (from 00_folded_set.py)
# Output: SCRATCHDIR/raw_hits/<run>.<cfg>.tsv (raw rows, unchanged), SCRATCHDIR/raw_hits/done.log
set -euo pipefail
S=$1
mkdir -p "$S/raw_hits"
while IFS=$'\t' read -r run cfg fn n bytes; do
    out="$S/raw_hits/${run}.${cfg}.tsv"
    if grep -q -F -x "${run}.${cfg}" "$S/raw_hits/done.log" 2>/dev/null; then continue; fi
    t0=$(date +%s)
    # grep exits 1 when nothing matches; treat as an error (every file must contain its ORFs)
    LC_ALL=C nice -n 19 ionice -c 3 grep -F -f "$S/patterns/${run}.${cfg}.pat" "$fn" > "$out.part"
    mv "$out.part" "$out"
    t1=$(date +%s)
    echo "${run}.${cfg}" >> "$S/raw_hits/done.log"
    echo -e "$(date '+%F %T')\t${run}.${cfg}\t${bytes}\t$((t1-t0))s\t$(wc -l < "$out") rows" >> "$S/raw_hits/timing.log"
done < "$S/raw_files.tsv"
echo ALL_DONE >> "$S/raw_hits/timing.log"
