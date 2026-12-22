#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Runner: scripts are called from the folder of this script; the calls of 05_compare_2004.py and
# 07_crosscheck_A1_tophits.py (checks) and 06_summary_663.py (superseded by a4b_06_summary_661.py) are
# left out; no table written by the remaining steps changes.
# Logic unchanged.
# A4b: what the candidate filter matched, for the NEW selected set of 663 sequences. Driver with the commands run on
# 2026-12-12, one at a time (1 thread). Every process: nice -n 19 ionice -c 3.
# P3 (${ANCPROT_PROJECT:?}) and ${ANCPROT_NR_DB:?} were only read; A4_filter_export only read.
# Wall times are those observed.
set -euo pipefail
D=$(dirname "$(readlink -f "$0")")   # folder of the deposited scripts
O=${ANCPROT_WORK:?}/04_filter_provenance/a4b_663
S=${SCRATCH:-${ANCPROT_TMP:?}/a4b}
PY="python3 -I"
N="nice -n 19 ionice -c 3"
mkdir -p "$O/logs" "$S"
# 0: 663 keys from new_set.tsv (checked against step4_exact), in_2004 flag; grep patterns for the 17 new ORFs (<1 s)
$N $PY "$D/00_keys_663.py" "$O" "$S" | tee "$O/logs/00_keys_663.log"
# 1: raw MMseqs2 hits of the 17 new ORFs from 13 raw TSVs (34.9 GB; A4 script unchanged)                  (~4 min)
$N bash "$D/01_extract_raw_hits.sh" "$S"; cp "$S/raw_hits/timing.log" "$O/logs/01_extract_raw_hits_timing.log"
# 2: raw_hits_663.tsv.gz (646 copied from A4 raw_hits_2004.tsv.gz, 17 ranked with A4 code); missing accessions (~4 s)
$N $PY "$D/02_collect_raw_hits_663.py" "$O" "$S" | tee "$O/logs/02_collect_raw_hits.log"
# 3: Feb-2025 nr record of the 1 accession not in A4 nr_feb2025_records.tsv (A4 scripts, output to scratch)  (~9 min)
{ time $N bash "$D/03_nr_lookup.sh" "$S" "$S"; echo "exit=$?"; } > "$O/logs/03_nr_lookup.log" 2>&1
$N $PY "$D/03c_taxonomy_fallback.py" "$S" | tee "$O/logs/03c_taxonomy_fallback.log"
$N $PY "$D/03d_merge_nr_records.py" "$O" "$S" | tee "$O/logs/03d_merge_nr_records.log"
# 4: filter_per_orf_663.tsv, filter_matches_663.tsv, accessions_matched_663.tsv + logs/04_checks.tsv          (~10 s)
$N $PY "$D/04_build_tables_663.py" "$O" > "$O/logs/04_build_tables.log" 2>&1
# (steps 5 and 7 were comparisons with the first-version tables and with A1; step 6 summarized the 663.
#  They are not part of the deposit. The 661 subset and its summary are written afterwards by:
#  python3 -I "$D/a4b_06_summary_661.py" "${ANCPROT_WORK:?}/04_filter_provenance/a4b_661")
# cleanup of intermediates
rm -rf "$S/raw_hits" "$S/patterns" "$S"/nr_*.tsv "$S"/nr_ids.txt
# Table S2 (separate step, after a4b_06_summary_661.py): python3 -I "$D/build_table_s2_661.py"
