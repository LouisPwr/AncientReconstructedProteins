#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# A1b step 2: accession -> MMseqs2 id, one pass over nr.lookup (single process, nice 19, idle I/O).
# Same method as A4_filter_export/scripts/03_nr_lookup.sh (grep -F -w -f, then exact match on column 2).
# Usage: bash 02_nr_lookup.sh SCRATCH
set -euo pipefail
export OMP_NUM_THREADS=1
S=$1
DB=${ANCPROT_NR_DB:?}
LC_ALL=C nice -n 19 ionice -c 3 grep -F -w -f "$S/accessions.txt" "$DB/nr.lookup" > "$S/nr_lookup_hits.tsv" || true
nice -n 19 ionice -c 3 mawk -F'\t' 'NR==FNR{w[$1];next} ($2 in w){print $1"\t"$2}' "$S/accessions.txt" "$S/nr_lookup_hits.tsv" > "$S/nr_acc2id.tsv"
wc -l "$S/nr_lookup_hits.tsv" "$S/nr_acc2id.tsv"
# id -> header offset/length (nr_h.index) and id -> taxid (nr_mapping): sequential filter passes, as in A4 03_nr_lookup.sh
awk -F'\t' '{print $1}' "$S/nr_acc2id.tsv" | sort -n -u > "$S/nr_ids.txt"
nice -n 19 ionice -c 3 mawk -F'\t' 'NR==FNR{w[$1];next} ($1 in w)' "$S/nr_ids.txt" ${ANCPROT_NR_DB:?}/nr_h.index > "$S/nr_h_index_hits.tsv"
nice -n 19 ionice -c 3 mawk -F'\t' 'NR==FNR{w[$1];next} ($1 in w)' "$S/nr_ids.txt" ${ANCPROT_NR_DB:?}/nr_mapping > "$S/nr_mapping_hits.tsv"
wc -l "$S/nr_h_index_hits.tsv" "$S/nr_mapping_hits.tsv"
