#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Logic unchanged.
"""Session 2, report only: for each of the 17 unmodeled sequences of the new set, which ORF held its
(assembler, target) in the ORIGINAL step-2 table (R/merged/grouped/KapK_merged.tsv, read only)?
Output: out/s14_unmodelled_original_holders.tsv and stdout."""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import pandas as pd
G = paths.RESULTS + "/assembly-prokka-mmseqs-nr/merged/grouped/KapK_merged.tsv"
O = paths.WORK + "/03_selection/out"
nm = pd.read_csv(O + "/new_set_not_modelled.tsv", sep="\t")
print(nm.columns.tolist())
targets = set(nm.target)
rows = []
for ch in pd.read_csv(G, sep="\t", usecols=["query", "target", "evalue", "assembler"], chunksize=2_000_000):
    rows.append(ch[ch.target.isin(targets)])
orig = pd.concat(rows)
print("original step-2 rows with these targets:", len(orig), "| assembler values:", sorted(orig.assembler.unique()))
nm2 = nm[["list", "assembler", "run", "orf_id", "target", "evalue"]].copy()
amap = {"megahit": None, "configSafe": None, "configUnsafe": None}
out = []
for _, r in nm2.iterrows():
    cand = orig[orig.target == r.target]
    # match the assembler label used in the grouped table
    sub = cand[cand.assembler.astype(str).str.contains({"megahit": "mega", "configSafe": "Safe", "configUnsafe": "Unsafe"}[r.assembler])]
    for _, c in sub.iterrows():
        out.append({"orf_id_new": r.orf_id, "assembler": r.assembler, "target": r.target, "evalue_new": r.evalue,
                    "holder_original": c["query"], "evalue_original": c.evalue,
                    "holder_run": c["query"].split("_carpe_")[0].split("_mh_")[0]})
    if len(sub) == 0:
        out.append({"orf_id_new": r.orf_id, "assembler": r.assembler, "target": r.target, "evalue_new": r.evalue,
                    "holder_original": "", "evalue_original": None, "holder_run": "(target absent)"})
df = pd.DataFrame(out)
df.to_csv(O + "/s14_unmodelled_original_holders.tsv", sep="\t", index=False)
print(df.to_string())
print(df.holder_run.value_counts().to_string())
