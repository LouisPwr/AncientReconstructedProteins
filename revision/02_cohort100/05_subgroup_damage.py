#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Damage (per-ORF C>T at 5' position 1) of the taxonomic subgroups of P100/F100/Pbase, and organelle fraction of plant hits.
Usage: 05_subgroup_damage.py <A1b dir> <A1 orf_table_kapk.tsv.gz>"""
import sys
import pandas as pd
D, T = sys.argv[1], sys.argv[2]
g = pd.read_csv(D + "/orf_groups.tsv.gz", sep="\t")
a = pd.read_csv(D + "/accession_annotation.tsv", sep="\t", dtype=str)
w = pd.read_csv(D + "/block_accession_wgs.tsv", sep="\t")
pfl = set(w.accession[w.isolate == "PFL68"])
t = pd.read_csv(T, sep="\t", usecols=["bam_base", "orf_id", "CT5_1"])
m = g.merge(a, left_on="top_target", right_on="accession", how="left").merge(t, on=["bam_base", "orf_id"], how="left")
assert len(m) == len(g), (len(m), len(g))
m["sub"] = "other"
m.loc[m.domain == "Bacteria", "sub"] = "Bacteria"
m.loc[(m.domain == "Archaea"), "sub"] = "other Archaea"
m.loc[m.top_target.isin(pfl), "sub"] = "PFL68"
m.loc[m.kingdom_euk == "Viridiplantae", "sub"] = "plants"
org = (m.organelle_kw.astype(str) == "1") | (m.top_target.str.startswith("YP_") & m.kingdom_euk.isin(["Viridiplantae", "Metazoa"]))
m["organelle"] = org
rows = []
for (grp, sub), x in m.groupby(["group", "sub"]):
    rows.append(dict(group=grp, subgroup=sub, n=len(x), missing_damage=int(x.CT5_1.isna().sum()),
                     median_CT5_1=round(x.CT5_1.median(), 4), pct_above_0_05=round(100 * (x.CT5_1 > 0.05).mean(), 1),
                     organelle_n=int(x.organelle.sum())))
r = pd.DataFrame(rows); r.to_csv(D + "/subgroup_damage.tsv", sep="\t", index=False); print(r.to_string(index=False))
