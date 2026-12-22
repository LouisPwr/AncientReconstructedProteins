#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# s20e: eggNOG annotation of the 17 newly folded sequences, in one run on all 663 selected sequences (input_663.fasta =
# input_17.fasta + validation_646/input_646.fasta), i.e. a batch closer in size to the original 2,004. s20f writes the
# rows of the 17 to eggnog_17/out/; the other 646 keep the annotation of the original run.
# eggNOG-mapper 2.1.12, original eggNOG 5.0.2 DB (read only), original options. 6 threads, cores 122-127, nice 19.
set -euo pipefail
B=${ANCPROT_WORK:?}/03_selection
E=${ANCPROT_EMAPPER_ENV:?}   # eggNOG-mapper 2.1.12 environment
DMD=${ANCPROT_DIAMOND_ROOT:?}   # one folder diamond_<version>/ per DIAMOND release
DB=${ANCPROT_RESULTS:?}/eggnog/db
RUN="nice -n 19 ionice -c 3"
out=$B/eggnog_17/run663_diamond2.1.11; mkdir -p $out/tmp
export PATH=$DMD/diamond_2.1.11:$E/bin:/usr/bin:/bin
echo "[$(date)] $($E/bin/emapper.py --version 2>&1 | tr '\n' ' ')"
echo "[$(date)] diamond used: $(which diamond) $(diamond version)"
$RUN $E/bin/python3 $E/bin/emapper.py -i $out/input_663.fasta \
    --itype proteins -o eggnog_663 --cpu 6 --data_dir $DB --output_dir $out --temp_dir $out/tmp \
    --go_evidence all --target_orthologs all > $out/emapper.log 2>&1
rmdir $out/tmp 2>/dev/null || true
grep -o "diamond blastp.*" $out/emapper.log | head -1
echo "[$(date)] done: $(grep -vc '^#' $out/eggnog_663.emapper.annotations) annotated of 663"
