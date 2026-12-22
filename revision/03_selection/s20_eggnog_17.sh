#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Superseded production run (bundled DIAMOND 2.0.11) and the validation run on the first batch.
# Logic unchanged.
# s20: eggNOG-mapper 2.1.12 (pip, revision/env/emapper_2.1.12, bundled DIAMOND 2.0.11) against the ORIGINAL
# eggNOG 5.0.2 database (P3/data/results/eggnog/db, read only), with the original options
# (--itype proteins --go_evidence all --target_orthologs all; emapper sets diamond --sensitive --iterate -e 0.001 --top 3).
#  1. production: the 17 newly folded sequences -> eggnog_17/out/eggnog_17.emapper.* [SUPERSEDED: output moved to
#     eggnog_17/out_diamond2.0.11_bundled/; the production annotation is now s20e (DIAMOND 2.1.11) + s20f]
#  2. validation: the 646 already-annotated sequences -> eggnog_17/validation_646/ (compared to the original output by s20b)
# 6 threads, cores 122-127, nice 19, ionice idle.
set -euo pipefail
B=${ANCPROT_WORK:?}/03_selection
E=${ANCPROT_EMAPPER_ENV:?}
DB=${ANCPROT_RESULTS:?}/eggnog/db
RUN="nice -n 19 ionice -c 3"
export PATH=$E/bin:/usr/bin:/bin   # no other diamond on PATH -> emapper uses its bundled diamond
echo "[$(date)] $($E/bin/emapper.py --version 2>&1 | tr '\n' ' ')"
echo "[$(date)] diamond used: $($E/lib/python3.8/site-packages/eggnogmapper/bin/diamond version)"
run() {  # $1 input  $2 outdir  $3 name
  mkdir -p $2/tmp
  $RUN $E/bin/python3 $E/bin/emapper.py -i $1 --itype proteins -o $3 --cpu 6 --data_dir $DB \
      --output_dir $2 --temp_dir $2/tmp --go_evidence all --target_orthologs all
  rmdir $2/tmp 2>/dev/null || true
}
run $B/eggnog_17/input_17.fasta $B/eggnog_17/out eggnog_17
echo "[$(date)] production done: $(grep -vc '^#' $B/eggnog_17/out/eggnog_17.emapper.annotations) annotated of 17"
run $B/eggnog_17/validation_646/input_646.fasta $B/eggnog_17/validation_646 eggnog_646
echo "[$(date)] validation done: $(grep -vc '^#' $B/eggnog_17/validation_646/eggnog_646.emapper.annotations) annotated of 646"
