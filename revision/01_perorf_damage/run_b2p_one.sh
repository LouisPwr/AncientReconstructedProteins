#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# bam2prof: the March-2025 AdDeam build, $ANCPROT_ADDEAM/src/bam2prof; scratch below $ANCPROT_TMP.
# Logic unchanged.
# Run the March-2025 AdDeam bam2prof (the binary used for the paper) at 25 positions on one
# KapK ORF-mapping BAM, collapse the tiny per-ORF files into one gzipped long TSV, delete them.
# Options = those addeam-bam2prof.py passes by default (-minl 35, -minAligned 10000000, -q 1,
# -meta), except -length 25 instead of the default 5.
# Usage: run_b2p_one.sh <bam_base>
# A lock directory per BAM lets two runners (e.g. one on the list, one on the reversed list) share work.
set -euo pipefail
b="$1"
P=${ANCPROT_PROJECT:?}
B2P=${ANCPROT_ADDEAM:?}/src/bam2prof
OUT=${ANCPROT_WORK:?}/01_perorf_damage
SCR=${ANCPROT_TMP:?}/a1
final="$SCR/prof25/$b.prof25.tsv.gz"
tmpd="$SCR/b2p/$b"
[ -s "$final" ] && exit 0
[ -d "$tmpd" ] && exit 0            # in progress by another runner
mkdir -p "$SCR/locks"
mkdir "$SCR/locks/$b" 2>/dev/null || exit 0
mkdir -p "$tmpd" "$SCR/prof25" "$OUT/logs/b2p"
t0=$(date +%s)
nice -n 19 ionice -c 3 "$B2P" -minl 35 -length 25 -minAligned 10000000 -o "$tmpd" -q 1 -meta \
    "$P/data/results/assembly-orf-map/$b.sorted.bam" 2> "$OUT/logs/b2p/$b.bam2prof.stderr"
t1=$(date +%s)
nice -n 19 ionice -c 3 python3 -I "$(dirname "$(readlink -f "$0")")/collapse_b2p.py" "$tmpd" "$b" "$final.tmp" \
    > "$OUT/logs/b2p/$b.collapse.stats" 2> "$OUT/logs/b2p/$b.collapse.stderr"
t2=$(date +%s)
mv "$final.tmp" "$final"
rm -rf "$tmpd"
echo -e "$b\t$((t1-t0))\t$((t2-t1))" >> "$OUT/logs/b2p_timing.tsv"
