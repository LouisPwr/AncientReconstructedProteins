#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# A4 step 6 (NEW code, GBE revision, Dec 2026): evidence for how the two ID lists were built.
# One sequential pass over the Feb-2025 MMseqs2 header DB nr_h (86.6 GB), 1 process, idle I/O priority:
#   grep -a -i -e ethanogen -e methan  -> every nr_h record that contains 'ethanogen' or 'methan' in any case
# (superset of both candidate commands and of a true "methan" filter). 06b_list_evidence.py then tests whether
# `grep -a ethanogen nr_h` and `grep -a methanotroph nr_h` reproduce the two lists byte-for-byte, and counts
# what case-insensitive or "methan" variants would have selected.
# Usage: bash 06_list_evidence.sh SCRATCHDIR OUTDIR
set -euo pipefail
S=$1; O=$2
DB=${ANCPROT_NR_DB:?}
t0=$(date +%s)
LC_ALL=C nice -n 19 ionice -c 3 grep -a -i -e ethanogen -e methan "$DB/nr_h" > "$S/nr_h_methan_or_ethanogen_ci.txt"
echo "grep pass over nr_h: $(( $(date +%s) - t0 )) s, $(wc -l < "$S/nr_h_methan_or_ethanogen_ci.txt") lines"
nice -n 19 ionice -c 3 python3 -I "$(dirname "$(readlink -f "$0")")/06b_list_evidence.py" "$S/nr_h_methan_or_ethanogen_ci.txt" "$O"
