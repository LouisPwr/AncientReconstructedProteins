#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
"""Step 1: per-ORF membership table for all KapK ORFs in the 115 non-empty ORF-mapping BAMs.

Reads (read-only, deterministic paths, no directory listing):
  P/data/results/addeam-orf-clustering/<bam_base>.sorted_clustersMin100/GMM/k3/cluster_report_k3.tsv
  P/data/results/addeam-orf-clustering/<bam_base>.sorted_clustersMin100/outsourced_samples.tsv
  P/data/results/addeam-orf-clustering/<bam_base>.sorted_clustersMin100/GMM/k3/cluster_{c}_weighted_profile_{5p,3p}.prof
  P/data/results/other-evals/ancientness/ancient_orfs_min100.tsv
  recon_damage/kapk_orf_idxstats.tsv.gz, recon_damage/folded_2004_ids.tsv
Writes:
  OUT/membership_kapk.tsv.gz      one row per (bam_base, orf_id) of the BAM idxstats (1,931,752 rows)
  OUT/cluster_stored_k3.tsv       one row per (bam_base, cluster): stored weighted 5-position profiles + pass flag
  OUT/logs/step1_checks.txt       consistency checks
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd

P = paths.PROJECT
ADD = P + "/data/results/addeam-orf-clustering"
OUT = paths.WORK + "/01_perorf_damage"
RECON = paths.FIRST_VERSION + "/recon_damage"
ASM = {"megahit.config0": "megahit", "carpedeam.configSafe": "configSafe",
       "carpedeam.configUnsafe": "configUnsafe"}
ASM_INV = {v: k for k, v in ASM.items()}
NRE = re.compile(r"^(.*)_n(\d+)$")

checks = []


def chk(name, ok, detail=""):
    checks.append("%s\t%s\t%s" % ("PASS" if ok else "FAIL", name, detail))
    print(checks[-1], flush=True)


def split_name(sample_name, bam_base):
    pre = bam_base + ".sorted_"
    assert sample_name.startswith(pre), sample_name
    m = NRE.match(sample_name[len(pre):])
    assert m, sample_name
    return m.group(1), int(m.group(2))


bams = [l.split("\t")[0] for l in open(OUT + "/bam_bases_115_by_mapped.tsv").read().splitlines()]
assert len(bams) == 115

rep_rows, out_rows, clu_rows = [], [], []
for b in bams:
    d = "%s/%s.sorted_clustersMin100" % (ADD, b)
    rep = pd.read_csv(d + "/GMM/k3/cluster_report_k3.tsv", sep="\t", dtype={"SampleID": str})
    parsed = [split_name(s, b) for s in rep["SampleName"]]
    orf = [p[0] for p in parsed]
    nfn = np.array([p[1] for p in parsed])
    assert (nfn == rep["AlignedFrags"].values).all(), b
    probs = rep[["Cluster1", "Cluster2", "Cluster3"]].values.astype(float)
    best = probs.argmax(axis=1) + 1  # first index wins ties, as in the notebook
    # stored weighted profiles and pass flags
    passes = {}
    for c in (1, 2, 3):
        w5 = pd.read_csv("%s/GMM/k3/cluster_%d_weighted_profile_5p.prof" % (d, c), sep="\t")
        w3 = pd.read_csv("%s/GMM/k3/cluster_%d_weighted_profile_3p.prof" % (d, c), sep="\t")
        passes[c] = bool((w5.values > 0.05).any())
        row = {"bam_base": b, "cluster": c, "pass_stored": passes[c],
               "n_members_argmax": int((best == c).sum()),
               "sum_posterior": float(probs[:, c - 1].sum())}
        for i in range(5):
            row["stored_CT5_%d" % (i + 1)] = w5["C>T"].iloc[i]
        for i in range(5):
            row["stored_GA3_%d" % (i + 1)] = w3["G>A"].iloc[i]
        # verify that only C>T (5p) / G>A (3p) are non-zero, as stated by the recon
        row["stored_other_nonzero"] = int((w5.drop(columns=["C>T"]).values != 0).sum()
                                          + (w3.drop(columns=["G>A"]).values != 0).sum())
        clu_rows.append(row)
    rep_rows.append(pd.DataFrame({
        "bam_base": b, "orf_id": orf, "n_march": nfn,
        "p1": probs[:, 0], "p2": probs[:, 1], "p3": probs[:, 2],
        "k3_best": best, "k3_best_post": probs.max(axis=1),
        "best_pass": [passes[c] for c in best],
        "center_dist": rep["ClusterCenterDist"].values}))
    os_ = pd.read_csv(d + "/outsourced_samples.tsv", sep="\t")
    parsed = [split_name(s, b) for s in os_["SampleName"]]
    out_rows.append(pd.DataFrame({"bam_base": b, "orf_id": [p[0] for p in parsed],
                                  "n_march": [p[1] for p in parsed]}))
    print("read", b, len(rep), len(os_), flush=True)

rep = pd.concat(rep_rows, ignore_index=True)
osd = pd.concat(out_rows, ignore_index=True)
clu = pd.DataFrame(clu_rows)
rep["in_k3_report"] = True
osd["in_k3_report"] = False
prof = pd.concat([rep, osd], ignore_index=True, sort=False)
prof["has_profile_march"] = True
chk("no duplicate (bam_base,orf_id) among March-profiled ORFs",
    not prof.duplicated(["bam_base", "orf_id"]).any())
chk("ORFs in k3 reports (N>=100) = 993,281", len(rep) == 993281, str(len(rep)))
chk("March-profiled ORFs (report + outsourced) = 1,678,479", len(prof) == 1678479, str(len(prof)))
chk("outsourced all have n<100 and report all n>=100",
    bool((osd.n_march < 100).all() and (rep.n_march >= 100).all()))
chk("cluster profiles = 345", len(clu) == 345, str(len(clu)))
chk("passing cluster profiles = 227", int(clu.pass_stored.sum()) == 227, str(int(clu.pass_stored.sum())))
chk("stored weighted profiles non-zero only in C>T(5p)/G>A(3p)", int(clu.stored_other_nonzero.sum()) == 0,
    str(int(clu.stored_other_nonzero.sum())))

# idxstats (all ORFs of the BAM references)
idx = pd.read_csv(RECON + "/kapk_orf_idxstats.tsv.gz", sep="\t")
idx = idx.rename(columns={"mapped": "n_idx", "unmapped": "n_idx_unmapped"})
chk("idxstats rows = 1,931,752", len(idx) == 1931752, str(len(idx)))
chk("idxstats has 115 bam_bases", idx.bam_base.nunique() == 115)
m = idx.merge(prof, on=["bam_base", "orf_id"], how="left", indicator=True)
chk("every March-profiled ORF is a BAM reference (no right-only)", len(m) == len(idx)
    and (m["_merge"] != "right_only").all() and int((m["_merge"] == "both").sum()) == len(prof),
    "both=%d" % int((m["_merge"] == "both").sum()))
m = m.drop(columns="_merge")
m["has_profile_march"] = m["has_profile_march"].fillna(False).astype(bool)
m["in_k3_report"] = m["in_k3_report"].fillna(False).astype(bool)
m["best_pass"] = m["best_pass"].fillna(False).astype(bool)
m["ancient_own_config"] = m["in_k3_report"] & m["best_pass"]
m["run"] = m["bam_base"].str.replace(r"\.raw-derep\.mapping\..*$", "", regex=True)
m["asm_cfg"] = m["bam_base"].str.replace(r"^.*\.raw-derep\.mapping\.", "", regex=True)
m["assembler"] = m["asm_cfg"].map(ASM)
chk("orf_id starts with run", all(o.startswith(r + "_") for o, r in zip(m.orf_id, m.run)))
nd = m[m.has_profile_march]
chk("March N equals June BAM idxstats mapped count (profiled ORFs)",
    bool((nd.n_march == nd.n_idx).all()),
    "%d of %d differ" % (int((nd.n_march != nd.n_idx).sum()), len(nd)))

# published ancient list (pooled, all datasets)
anc = pd.read_csv(P + "/data/results/other-evals/ancientness/ancient_orfs_min100.tsv", sep="\t")
chk("ancient_orfs_min100.tsv rows = 726,353", len(anc) == 726353, str(len(anc)))
anc = anc[anc.Subdir.str.contains("KapK")].copy()
anc["bam_base"] = anc.Subdir.str.replace(r"\.sorted_clustersMin100$", "", regex=True)
anc["orf_id"] = anc.SampleName.str.replace(r"_n\d+$", "", regex=True)
anc["n_pub"] = anc.SampleName.str.extract(r"_n(\d+)$")[0].astype(int)
chk("KapK rows of ancient_orfs_min100.tsv = 568,158", len(anc) == 568158, str(len(anc)))
own = m[m.ancient_own_config]
chk("own-config ancient count = 568,158", len(own) == 568158, str(len(own)))
k_own = set(zip(own.bam_base, own.orf_id))
k_pub = set(zip(anc.bam_base, anc.orf_id))
chk("own-config ancient set == KapK published set (keyed on bam_base, orf_id)", k_own == k_pub,
    "own-pub=%d pub-own=%d" % (len(k_own - k_pub), len(k_pub - k_own)))
x = own.merge(anc[["bam_base", "orf_id", "Cluster", "n_pub"]], on=["bam_base", "orf_id"])
chk("published Cluster == recomputed argmax cluster, and n equal", bool(((x.Cluster == x.k3_best)
    & (x.n_pub == x.n_march)).all()), str(len(x)))
m["in_published_ancient_list_own"] = [k in k_pub for k in zip(m.bam_base, m.orf_id)]
pub_ids = set(anc.orf_id)
m["in_published_ancient_configblind"] = m.orf_id.isin(pub_ids)
m["id_collision_other_mode"] = m.in_published_ancient_configblind & ~m.ancient_own_config
chk("id collisions only in CarpeDeam modes", bool((m[m.id_collision_other_mode].assembler != "megahit").all()),
    "n=%d" % int(m.id_collision_other_mode.sum()))

# folded 2004
fo = pd.read_csv(RECON + "/folded_2004_ids.tsv", sep="\t")
fo["run"] = fo.orf_id.str.replace(r"_(mh|carpe)_\d+_\d+$", "", regex=True)
fo["bam_base"] = fo.run + ".raw-derep.mapping." + fo.assembler.map(ASM_INV)
k_fold = set(zip(fo.bam_base, fo.orf_id))
chk("folded_2004 rows = 2,004 unique", len(k_fold) == 2004, str(len(k_fold)))
m["folded_2004"] = [k in k_fold for k in zip(m.bam_base, m.orf_id)]
chk("all folded_2004 found among BAM ORFs", int(m.folded_2004.sum()) == 2004, str(int(m.folded_2004.sum())))
fc = pd.read_csv(RECON + "/folded_2004_id_collision.tsv", sep="\t")
nfc = int((m.folded_2004 & m.id_collision_other_mode).sum())
chk("folded_2004 with id collision = 185 (recon list)", nfc == 185 and len(fc) == 185, str(nfc))

cols = ["bam_base", "run", "asm_cfg", "assembler", "orf_id", "orf_len", "n_idx", "n_idx_unmapped",
        "has_profile_march", "n_march", "in_k3_report", "p1", "p2", "p3", "k3_best", "k3_best_post",
        "center_dist", "best_pass", "ancient_own_config", "in_published_ancient_list_own",
        "in_published_ancient_configblind", "id_collision_other_mode", "folded_2004"]
m = m[cols]
m["n_march"] = m["n_march"].astype("Int64")
m["k3_best"] = m["k3_best"].astype("Int64")
m.to_csv(OUT + "/membership_kapk.tsv.gz", sep="\t", index=False, compression="gzip")
clu.to_csv(OUT + "/cluster_stored_k3.tsv", sep="\t", index=False)
with open(OUT + "/logs/step1_checks.txt", "w") as fh:
    fh.write("\n".join(checks) + "\n")
print("done", len(m))
