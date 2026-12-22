#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Extended check of positions 1-5 (25-position bam2prof re-run vs the March 2025 5-position files):
a random sample of 20,000 N >= 100 ORFs (seed 1) plus every report ORF of the one BAM whose cluster curve
did not round to the stored value (119_B3_116_L1_KapK-12-1-41_1 configSafe).
Output: OUT/checks/prof25_vs_march_large_sample.tsv (one row per ORF with any difference recorded per type)
and a printed summary.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import numpy as np
import pandas as pd

P = paths.RESULTS + "/addeam-orf-clustering"
OUT = paths.WORK + "/01_perorf_damage"
TYPES = ["A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "G>A", "G>C", "G>T", "T>A", "T>C", "T>G"]
SPECIAL = "119_B3_116_L1_KapK-12-1-41_1.raw-derep.mapping.carpedeam.configSafe"

t = pd.read_csv(OUT + "/membership_kapk.tsv.gz", sep="\t",
                usecols=["bam_base", "orf_id", "n_march", "in_k3_report"])
rep = t[t.in_k3_report]
samp = pd.concat([rep.sample(n=20000, random_state=1), rep[rep.bam_base == SPECIAL]]).drop_duplicates(
    ["bam_base", "orf_id"])
rows = []
for b, sub in samp.groupby("bam_base"):
    d = pd.read_csv("%s/profiles25/%s.prof25.tsv.gz" % (OUT, b), sep="\t")
    d = d[(d.pos <= 5) & d.orf_id.isin(set(sub.orf_id))]
    g = {k: v for k, v in d.groupby(["orf_id", "end"])}
    for r in sub.itertuples():
        row = {"bam_base": b, "orf_id": r.orf_id, "n": int(r.n_march)}
        if (r.orf_id, "5p") not in g:
            row["in_prof25"] = False
            rows.append(row)
            continue
        row["in_prof25"] = True
        for end in ("5p", "3p"):
            m = pd.read_csv("%s/%s.sorted_profiles/%s.sorted_%s_n%d_%s.prof" % (P, b, b, r.orf_id, r.n_march, end),
                            sep="\t").values.astype(float)
            x = g[(r.orf_id, end)].sort_values("pos")[TYPES].values.astype(float)
            dif = np.abs(m - x)
            row["maxabs_" + end] = dif.max()
            row["n_cells_diff_" + end] = int((dif > 0).sum())
            row["CT_or_GA_pos1_diff_" + end] = dif[0, TYPES.index("C>T" if end == "5p" else "G>A")]
            row["CT_or_GA_pos1to5_maxdiff_" + end] = dif[:, TYPES.index("C>T" if end == "5p" else "G>A")].max()
        rows.append(row)
res = pd.DataFrame(rows)
res.to_csv(OUT + "/checks/prof25_vs_march_large_sample.tsv", sep="\t", index=False, float_format="%.6g")
ok = res[res.in_prof25]
anyd = (ok.maxabs_5p > 0) | (ok.maxabs_3p > 0)
print("ORFs checked with a 25-pos profile:", len(ok), "of", len(res))
print("ORFs with any difference in positions 1-5 (12 types, both ends):", int(anyd.sum()))
print("ORFs with a difference in C>T 5' pos 1-5 or G>A 3' pos 1-5:",
      int(((ok.CT_or_GA_pos1to5_maxdiff_5p > 0) | (ok.CT_or_GA_pos1to5_maxdiff_3p > 0)).sum()))
print("ORFs with a difference in C>T 5' pos 1:", int((ok.CT_or_GA_pos1_diff_5p > 0).sum()),
      " max", ok.CT_or_GA_pos1_diff_5p.max())
print("max abs difference overall:", float(np.nanmax(ok[["maxabs_5p", "maxabs_3p"]].values)))
print(ok[anyd].to_string())
