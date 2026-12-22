#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# Compare the published merged table of run 69_B2_100_L0_KapK-12-1-36_0 (written 2025-03-03 17:28 by an older
# notebook version) with the rerun (s01): rows, distinct ORFs per assembler, rows per ORF, min alignment length,
# distinct targets per assembler.
set -euo pipefail
OLD=${ANCPROT_RESULTS:?}/assembly-prokka-mmseqs-nr/merged/69_B2_100_L0_KapK-12-1-36_0_merged.tsv
NEW=out/step1/69_B2_100_L0_KapK-12-1-36_0_merged.tsv
for f in $OLD $NEW; do
  echo "== $f"; head -1 $f | tr '\t' ' '
  nice -n 19 ionice -c 3 mawk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="assembler") a=i; next}
    { n++; k=$a SUBSEP $1; if(!(k in q)){q[k]=1; nq[$a]++}; t=$a SUBSEP $2; if(!(t in tt)){tt[t]=1; nt[$a]++}; r[$a]++;
      if(min==""||$4+0<min) min=$4+0 }
    END { printf "rows %d  min_alnlen %s\n", n, min; for (x in r) printf "  %s rows %d  ORFs %d  targets %d  rows/ORF %.2f\n", x, r[x], nq[x], nt[x], r[x]/nq[x] }' $f
done
