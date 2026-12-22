#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Rows that are not used for the paper were dropped; logic otherwise unchanged.
"""Extra numbers quoted in summary.md that are not in summarize.py's tables.
Writes summary_tables/extra_numbers.tsv (quantity, value). Population = N >= 100 (in_k3_report)."""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import numpy as np
import pandas as pd

OUT = paths.WORK + "/01_perorf_damage"
cols = ["bam_base", "orf_id", "assembler", "in_k3_report", "ancient_own_config", "CT5_1", "CT5_1to5_max",
        "max_any_5p_1to5", "top_fident", "top_target", "top_qcov", "besti100_fident", "besti100_qcov", "n_idx"]
t = pd.read_csv(OUT + "/orf_table_kapk.tsv.gz", sep="\t", usecols=cols)
pop = t[t.in_k3_report].copy()
P = pop.ancient_own_config
rows = []
def add(q, v):
    rows.append((q, v)); print(q, "\t", v)
# per-ORF rule vs published (cluster) status
r = pop.CT5_1to5_max > 0.05
add("N>=100 ORFs", len(pop))
add("passed & per-ORF rule (max C>T 5' pos1-5 > 0.05) true", int((P & r).sum()))
add("passed & per-ORF rule false", int((P & ~r).sum()))
add("failed & per-ORF rule true", int((~P & r).sum()))
add("failed & per-ORF rule false", int((~P & ~r).sum()))
add("agreement per-ORF rule vs published status", round(float((P == r).mean()), 4))
add("passed with CT5_1 <= 0.05", int((P & (pop.CT5_1 <= 0.05)).sum()))
add("passed with CT5_1 == 0", int((P & (pop.CT5_1 == 0)).sum()))
# bimodality: ORFs in the gray zone
for lo, hi in [(0.02, 0.05), (0.05, 0.10), (0.02, 0.10)]:
    m = (pop.CT5_1 > lo) & (pop.CT5_1 <= hi)
    add("frac of N>=100 ORFs with %.2f < CT5_1 <= %.2f" % (lo, hi), round(float(m.mean()), 4))
# discreteness: exact ratios
add("passed ORFs with CT5_1 exactly 0.25", int((P & np.isclose(pop.CT5_1, 0.25)).sum()))
add("passed ORFs with CT5_1 exactly 0.5", int((P & np.isclose(pop.CT5_1, 0.5)).sum()))
add("passed ORFs with CT5_1 exactly 1/3 (0.333..)", int((P & (np.abs(pop.CT5_1 - 1 / 3) < 5e-4)).sum()))
# 100% cohort: accession classes of the top target (RefSeq WP_ vs 3-letter WGS/MAG-style vs other)
c1 = pop[pop.top_fident >= 0.9995].copy()
acc = c1.top_target.astype(str)
c1["acc_class"] = np.select([acc.str.startswith("WP_"), acc.str.match(r"^(NP|YP)_\d+\.\d+$"),
                             acc.str.match(r"^XP_\d+\.\d+$"), acc.str.match(r"^[A-Z]{2}_\d+\.\d+$"),
                             acc.str.match(r"^[A-Z]{3}\d{5}\.\d+$"), acc.str.match(r"^[A-Z]{3}\d{7}\.\d+$")],
                            ["RefSeq WP_", "RefSeq NP_/YP_", "RefSeq XP_", "other RefSeq",
                             "GenBank 3 letters + 5 digits", "GenBank 3 letters + 7 digits"], "other")
for st, sub in [("passed", c1[c1.ancient_own_config]), ("failed", c1[~c1.ancient_own_config])]:
    vc = sub.acc_class.value_counts(normalize=True)
    for k, v in vc.items():
        add("100%% cohort %s: frac top target %s" % (st, k), round(float(v), 4))
    tops = sub.top_target.value_counts().head(5)
    add("100%% cohort %s: 5 most frequent top targets (n ORFs)" % st, "; ".join("%s=%d" % kv for kv in tops.items()))
# passed ORFs whose top hit is < 0.99 but that have another hit (alnlen >= 100) of >= 0.99
m = P & (pop.top_fident < 0.99) & (pop.besti100_fident >= 0.99)
add("passed ORFs with top hit < 0.99 but a >= 0.99 hit with alnlen >= 100", int(m.sum()))
add("  same, fraction of passed ORFs with any hit", round(float(m.sum() / (P & pop.top_fident.notna()).sum()), 4))
# overall pass fraction
add("pass fraction, all N>=100", round(float(P.mean()), 4))
add("pass fraction, top-hit fident = 1.000", round(float(c1.ancient_own_config.mean()), 4))
pd.DataFrame(rows, columns=["quantity", "value"]).to_csv(OUT + "/summary_tables/extra_numbers.tsv", sep="\t", index=False)
