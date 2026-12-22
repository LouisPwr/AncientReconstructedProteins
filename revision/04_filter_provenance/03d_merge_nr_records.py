#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""
A4b step 3d (NEW, GBE revision, Dec 2026).
Writes OUTDIR/nr_feb2025_records_663.tsv: the Feb-2025 nr record + taxonomy (A4 format, same columns) of every accession
needed for the 663 (SCRATCHDIR/accessions_needed.txt: top raw hit, top alnlen>=100 hit, matched target).
Rows are taken unchanged from A4_filter_export/nr_feb2025_records.tsv when present; the others from
SCRATCHDIR/nr_feb2025_records.tsv (made by 03_nr_lookup.sh + 03b + 03c on the missing accessions only). If no accession
was missing, step 3 is skipped and only the A4 rows are used.
Usage: python3 -I 03d_merge_nr_records.py OUTDIR SCRATCHDIR
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os, sys

O, S = sys.argv[1], sys.argv[2]
A4 = paths.WORK + "/04_filter_provenance/a4_2004"
need = [l.strip() for l in open(f"{S}/accessions_needed.txt") if l.strip()]
miss = [l.strip() for l in open(f"{S}/accessions_for_nr.txt") if l.strip()]
rows, hdr = {}, None
with open(f"{A4}/nr_feb2025_records.tsv") as fh:
    hdr = fh.readline()
    for l in fh:
        a = l.split("\t", 1)[0]
        rows[a] = ("A4", l)
n_new = 0
if miss:
    with open(f"{S}/nr_feb2025_records.tsv") as fh:
        h2 = fh.readline()
        assert h2 == hdr, (h2, hdr)
        for l in fh:
            a = l.split("\t", 1)[0]
            assert a not in rows, a
            rows[a] = ("new", l)
            n_new += 1
assert n_new == len(miss), (n_new, len(miss))
absent = [a for a in need if a not in rows]
assert not absent, absent[:5]
na_title = [a for a in need if rows[a][1].rstrip("\n").split("\t")[-1] == "NA"]
with open(f"{O}/nr_feb2025_records_663.tsv", "w") as fo:
    fo.write(hdr)
    for a in sorted(need):
        fo.write(rows[a][1])
print(f"accessions written {len(need)}: from A4 {sum(rows[a][0] == 'A4' for a in need)}, newly looked up {n_new}; "
      f"without nr_h title: {len(na_title)}")
