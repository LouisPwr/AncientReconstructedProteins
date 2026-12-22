#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# Number of ORFs per run and assembler configuration (input of build_table_s1_661.py;
# run as: bash make_orf_counts.sh > $ANCPROT_WORK/00_runs_and_controls/orf_counts.tsv):
# records in the ORF files that were searched against nr (ORFs on contigs that passed the contig-level damage screen).
D=${ANCPROT_RESULTS:?}/assembly-prokka-mmseqs-nr
for f in "$D"/*KapK*.raw-derep.prokka.*.ancient.orf.faa; do
  b=$(basename "$f"); run=${b%%.raw-derep.*}; asm=${b#*.raw-derep.prokka.}; asm=${asm%.ancient.orf.faa}
  printf '%s\t%s\t%s\n' "$run" "$asm" "$(nice -n 19 grep -c '>' "$f")"
done
