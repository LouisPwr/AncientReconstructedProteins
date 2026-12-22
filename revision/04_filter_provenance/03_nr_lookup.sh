#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# A4b step 3: copy of A4 scripts/03_nr_lookup.sh (GBE revision, Dec 2026). Changes: python interpreter path
# (python3) and OUTDIR = SCRATCHDIR (03b writes SCRATCHDIR/nr_feb2025_records.tsv
# for the accessions missing from A4; 03d merges). Original header follows.
# A4 step 3 (NEW code, GBE revision, Dec 2026).
# Retrieves Feb-2025 nr records (MMseqs2 DB ${ANCPROT_NR_DB:?}, `mmseqs databases NR`, nr.version
# 1739893852 = 2025-02-18 15:50:52 UTC, 707,028,945 entries) for the accessions in SCRATCHDIR/accessions_for_nr.txt.
# Three sequential passes, one process at a time (thread budget 1), idle I/O priority:
#   a) nr.lookup   (id \t accession \t file)   -> accession -> MMseqs2 id   (fixed-string word grep, exactness re-checked in 03b)
#   b) nr_h.index  (id \t offset \t length)     -> id -> header offset in nr_h
#   c) nr_mapping  (id \t taxid)                -> id -> NCBI taxid
# then 03b_nr_records.py seeks into nr_h and resolves the lineage from the taxonomy dump of the same download.
# Usage: bash 03_nr_lookup.sh SCRATCHDIR OUTDIR
set -euo pipefail
S=$1; O=$2
DB=${ANCPROT_NR_DB:?}
SCR=$(dirname "$0")
LC_ALL=C nice -n 19 ionice -c 3 grep -F -w -f "$S/accessions_for_nr.txt" "$DB/nr.lookup" > "$S/nr_lookup_hits.tsv"
# exact accession match on column 2 -> ids
nice -n 19 ionice -c 3 mawk -F'\t' 'NR==FNR{w[$1];next} ($2 in w){print $1"\t"$2}' "$S/accessions_for_nr.txt" "$S/nr_lookup_hits.tsv" > "$S/nr_acc2id.tsv"
cut -f1 "$S/nr_acc2id.tsv" > "$S/nr_ids.txt"
nice -n 19 ionice -c 3 mawk -F'\t' 'NR==FNR{w[$1];next} ($1 in w)' "$S/nr_ids.txt" "$DB/nr_h.index" > "$S/nr_h_index_hits.tsv"
nice -n 19 ionice -c 3 mawk -F'\t' 'NR==FNR{w[$1];next} ($1 in w)' "$S/nr_ids.txt" "$DB/nr_mapping" > "$S/nr_mapping_hits.tsv"
nice -n 19 ionice -c 3 python3 -I "$SCR/03b_nr_records.py" "$S" "$O"
