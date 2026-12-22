#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""
A1b step 1: define the three ORF groups from A1_damage_identity/orf_table_kapk.tsv.gz.
  Population: in_k3_report True (the N >= 100 population). The table also carries ancient_own_config False for
          ORFs with < 100 reads (no NA in this file), so the N >= 100 restriction is applied explicitly.
  P100  : ancient_own_config True (1) and top_fident == 1.000 (printed as '1' in the table; test float >= 0.9995,
          the README bin edge; 0.999 is NOT included)
  F100  : ancient_own_config False (0) and top_fident == 1.000
  Pbase : ancient_own_config True, has a top hit, top_fident < 0.99; random sample of 20,000 (random.Random(1))
ancient_own_config is written as True/False in the table (NA/empty ignored).
Outputs:
  OUT/orf_groups.tsv.gz   (one row per selected ORF: group, bam_base, orf_id, ancient_own_config, top_target,
                           top_fident, top_qcov, orf_len, n_idx)
  SCRATCH/accessions.txt  (distinct top_target of the three groups, one per line)
Usage: python3 -I 01_select_groups.py OUT SCRATCH
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import csv, gzip, random, sys

SRC = paths.WORK + "/01_perorf_damage/orf_table_kapk.tsv.gz"
OUT, SCR = sys.argv[1], sys.argv[2]
N_BASE = 20000
CFG = {"True": "1", "False": "0", "1": "1", "0": "0"}

P100, F100, PBASE = [], [], []
n_rows = n_na = 0
with gzip.open(SRC, "rt") as fh:
    rd = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
    for r in rd:
        n_rows += 1
        a = CFG.get(r["ancient_own_config"].strip())
        if a is None:
            n_na += 1
            continue
        if r["in_k3_report"].strip() not in ("True", "1"):
            continue
        fid = r["top_fident"].strip()
        tgt = r["top_target"].strip()
        if not fid or not tgt:
            continue
        rec = (r["bam_base"], r["orf_id"], a, tgt, fid, r["top_qcov"], r["orf_len"], r["n_idx"])
        v = float(fid)
        if v >= 0.9995:
            (P100 if a == "1" else F100).append(rec)
        elif a == "1" and v < 0.99:
            PBASE.append(rec)

print(f"rows {n_rows}; ancient NA/empty (ignored) {n_na}; (N>=100 filter applied via in_k3_report)")
print(f"P100 {len(P100)}  F100 {len(F100)}  Pbase eligible {len(PBASE)}")
rng = random.Random(1)
PBASE_S = rng.sample(PBASE, N_BASE)
print(f"Pbase sampled {len(PBASE_S)}")

hdr = ["group", "bam_base", "orf_id", "ancient_own_config", "top_target", "top_fident", "top_qcov", "orf_len", "n_idx"]
accs = set()
with gzip.open(f"{OUT}/orf_groups.tsv.gz", "wt") as fo:
    fo.write("\t".join(hdr) + "\n")
    for g, lst in (("P100", P100), ("F100", F100), ("Pbase", PBASE_S)):
        for rec in lst:
            fo.write(g + "\t" + "\t".join(rec) + "\n")
            accs.add(rec[3])
with open(f"{SCR}/accessions.txt", "w") as fo:
    for a in sorted(accs):
        fo.write(a + "\n")
print(f"distinct top_target accessions: {len(accs)}")
