#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# For ORFs whose 25-position profile differs from the March 2025 file in positions 1-5, re-run the same bam2prof
# with -length 5 and -length 25 on the current BAM for that ORF only (-ref-id) and compare:
#  (a) -length 5 (current BAM) vs the March 2025 file   -> tests whether the BAM changed
#  (b) -length 25 rows 1-5 vs -length 5 (current BAM)   -> tests whether -length changes positions 1-5
# Usage: test_len5_vs_len25.sh <tsv: bam_base orf_id n>   (writes to the scratch dir, then deletes)
P=${ANCPROT_PROJECT:?}
B2P=${ANCPROT_ADDEAM:?}/src/bam2prof
S=${ANCPROT_TMP:?}/a1/len5test
while IFS=$'\t' read b o n; do
  for L in 5 25; do rm -rf $S/L$L; mkdir -p $S/L$L
    nice -n 19 ionice -c 3 $B2P -minl 35 -length $L -minAligned 10000000 -o $S/L$L -q 1 -meta -ref-id $o \
      $P/data/results/assembly-orf-map/$b.sorted.bam 2>/dev/null; done
  m=$P/data/results/addeam-orf-clustering/$b.sorted_profiles/$b.sorted_${o}_n${n}_5p.prof
  f5=$S/L5/$b.sorted_${o}_n${n}_5p.prof; f25=$S/L25/$b.sorted_${o}_n${n}_5p.prof
  echo -e "$o\tL5_vs_March=$(cmp -s $m $f5 && echo identical || echo DIFFERENT)\tL25rows1-5_vs_L5=$(diff -q <(head -6 $f25) $f5 >/dev/null && echo identical || echo DIFFERENT)"
done < "$1"
rm -rf $S
