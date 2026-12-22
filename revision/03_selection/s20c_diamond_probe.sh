#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# s20c: which DIAMOND version reproduces the original eggNOG run? eggNOG-mapper 2.1.12 takes `diamond` from PATH
# first (as the conda environment of the original run did: its bin/diamond, version not logged),
# else its bundled 2.0.11. Probe set: 55 of the 646 (all 10 with a KO difference under 2.0.11, 30 with a score
# difference, 15 with identical score). Comparison to the original by s20d.
set -euo pipefail
B=${ANCPROT_WORK:?}/03_selection
E=${ANCPROT_EMAPPER_ENV:?}   # eggNOG-mapper 2.1.12 environment
DMD=${ANCPROT_DIAMOND_ROOT:?}   # one folder diamond_<version>/ per DIAMOND release
DB=${ANCPROT_RESULTS:?}/eggnog/db
RUN="nice -n 19 ionice -c 3"
for v in "$@"; do
  out=$B/eggnog_17/diamond_probe/v$v; mkdir -p $out/tmp
  export PATH=$DMD/diamond_$v:$E/bin:/usr/bin:/bin
  echo "[$(date)] probe diamond $v: $(which diamond) $(diamond version)"
  $RUN $E/bin/python3 $E/bin/emapper.py -i $B/eggnog_17/diamond_probe/probe.fasta \
      --itype proteins -o probe --cpu 6 --data_dir $DB --output_dir $out --temp_dir $out/tmp \
      --go_evidence all --target_orthologs all > $out/emapper.log 2>&1
  grep -o "diamond blastp.*" $out/emapper.log | head -1 | cut -c1-120
  rmdir $out/tmp 2>/dev/null || true
done
