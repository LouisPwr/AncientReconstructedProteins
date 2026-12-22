#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
"""Step 5: summaries of the joint distribution of per-ORF damage, read support, nr identity and coverage.

Input : OUT/orf_table_kapk.tsv.gz, OUT/cluster_profiles_25pos.tsv
Output: OUT/summary_tables/*.tsv and OUT/summary_tables/summary_autogen.md (markdown versions of all
        tables + key numbers), OUT/logs/step5_checks.txt
Population: KapK ORFs evaluated by the published filter = ORFs in the clustersMin100 k3 reports
(N >= 100 reads). passed = ancient in own config (argmax k3 cluster passes the 5% rule);
failed = the rest of that population. Damage metric = per-ORF C>T at 5' position 1 (CT5_1),
from bam2prof -length 25 (positions 1-5 identical to the March 2025 files).
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os

import numpy as np
import pandas as pd
from scipy import stats

OUT = paths.WORK + "/01_perorf_damage"
TD = OUT + "/summary_tables"
os.makedirs(TD, exist_ok=True)

usecols = None
t = pd.read_csv(OUT + "/orf_table_kapk.tsv.gz", sep="\t", low_memory=False)
md = []
checks = []


def chk(name, ok, detail=""):
    checks.append("%s\t%s\t%s" % ("PASS" if ok else "FAIL", name, detail))
    print(checks[-1], flush=True)


def mdtable(df, title, floatfmt="%.3f"):
    md.append("\n### " + title + "\n")
    cols = list(df.columns)
    md.append("| " + " | ".join(map(str, cols)) + " |")
    md.append("|" + "|".join(["---"] * len(cols)) + "|")
    for r in df.itertuples(index=False):
        cells = []
        for v in r:
            if isinstance(v, (bool, np.bool_)):
                cells.append(str(v))
            elif isinstance(v, (int, np.integer)):
                cells.append("{:,}".format(int(v)))
            elif isinstance(v, (float, np.floating)):
                if np.isnan(v):
                    cells.append("NA")
                elif abs(v) >= 100 and float(v).is_integer():
                    cells.append("{:,}".format(int(v)))
                elif abs(v) >= 100:
                    cells.append("{:,.1f}".format(v))
                else:
                    cells.append(floatfmt % v)
            else:
                cells.append(str(v))
        md.append("| " + " | ".join(cells) + " |")


def save(df, name, title, floatfmt="%.3f"):
    df.to_csv(TD + "/" + name, sep="\t", index=False, float_format="%.6g")
    mdtable(df, title + "  (`summary_tables/%s`)" % name, floatfmt)


# ------------------------------------------------------------------ funnel
pop = t[t.in_k3_report].copy()
pop["status"] = np.where(pop.ancient_own_config, "passed", "failed")
chk("population N>=100 (k3 report) = 993,281", len(pop) == 993281, str(len(pop)))
chk("passed = 568,158", int(pop.ancient_own_config.sum()) == 568158)
miss25 = int((~pop.has_profile25).sum())
chk("population ORFs with a 25-position profile (info)", True,
    "%d of %d lack one" % (miss25, len(pop)))


def fbin(x):
    edges = [-np.inf, 0.5, 0.7, 0.9, 0.99, 0.9995, np.inf]
    labs = ["<0.50", "0.50-0.70", "0.70-0.90", "0.90-0.99", "0.99-<1.00", "1.000"]
    out = pd.cut(x, edges, right=False, labels=labs).astype(object)
    out[x.isna()] = "no hit"
    return out


BIN_ORDER = ["no hit", "<0.50", "0.50-0.70", "0.70-0.90", "0.90-0.99", "0.99-<1.00", "1.000"]
# fident is printed by MMseqs to 3 decimals, so "1.000" means >= 0.9995 (bin edge 0.9995)
t["top_fident_bin"] = fbin(t.top_fident)
pop["top_fident_bin"] = fbin(pop.top_fident)

fun = []
def addf(step, mask, note=""):
    sub = t[mask]
    row = {"step": step, "n": int(mask.sum())}
    for a in ["megahit", "configSafe", "configUnsafe"]:
        row[a] = int((sub.assembler == a).sum())
    row["note"] = note
    fun.append(row)

addf("KapK ORFs in the 115 ORF-mapping BAMs (= ORFs searched against nr)", t.n_idx.notna())
addf(">= 1 mapped read", t.n_idx >= 1)
addf("with a March-2025 per-ORF profile (bam2prof -length 5)", t.has_profile_march)
addf("with a 25-position profile (this analysis)", t.has_profile25)
addf("N >= 100 ORFs without a 25-position profile (positions 1-5 taken from the March files)",
     t.in_k3_report & ~t.has_profile25)
addf(">= 100 mapped reads (idxstats)", t.n_idx >= 100)
addf("in the clustersMin100 k3 reports (N >= 100, profiled) = analysed population", t.in_k3_report)
addf("ancient, own config (published filter)", t.ancient_own_config)
addf("failed the ORF-level filter (N >= 100)", t.in_k3_report & ~t.ancient_own_config)
addf("any nr hit (all ORFs)", t.nr_any_hit)
addf("any nr hit, N >= 100", t.nr_any_hit & t.in_k3_report)
addf("any nr hit, passed", t.nr_any_hit & t.ancient_own_config)
addf("any nr hit, failed", t.nr_any_hit & t.in_k3_report & ~t.ancient_own_config)
addf("in published Fig. 2B table", t.in_fig2b)
addf("in Fig. 2B but not ancient in own config (ID collision)", t.fig2b_id_collision_row)
for bname in BIN_ORDER:
    addf("top-hit fident bin %s (all ORFs)" % bname, t.top_fident_bin == bname)
for bname in BIN_ORDER:
    addf("top-hit fident bin %s, N >= 100" % bname, (t.top_fident_bin == bname) & t.in_k3_report)
fun = pd.DataFrame(fun)
chk("ORFs searched = 1,931,752", int(fun.n.iloc[0]) == 1931752)
chk("bins sum to total (all ORFs)", int(fun[fun.step.str.contains(r"\(all ORFs\)") & fun.step.str.startswith("top-hit")].n.sum()) == len(t))
save(fun, "funnel.tsv", "Funnel (counts of (run, assembler, ORF) rows)", "%.0f")


# ------------------------------------------------------------------ identity bins x status
def cellstats(sub):
    x = sub.CT5_1.dropna()
    return {"n": len(sub), "n_with_CT5_1": len(x),
            "CT5_1_median": x.median() if len(x) else np.nan,
            "CT5_1_q25": x.quantile(0.25) if len(x) else np.nan,
            "CT5_1_q75": x.quantile(0.75) if len(x) else np.nan,
            "frac_CT5_1_gt_0.05": (x > 0.05).mean() if len(x) else np.nan,
            "frac_CT5_1_gt_0.10": (x > 0.10).mean() if len(x) else np.nan,
            "CT5_1_excess_median": sub.CT5_1_excess.median(),
            "reads_median": sub.n_idx.median(),
            "top_qcov_median": sub.top_qcov.median()}


rows = []
for st in ["passed", "failed"]:
    for bname in BIN_ORDER:
        sub = pop[(pop.status == st) & (pop.top_fident_bin == bname)]
        r = {"status": st, "top_fident_bin": bname}
        r.update(cellstats(sub))
        rows.append(r)
    r = {"status": st, "top_fident_bin": "all"}
    r.update(cellstats(pop[pop.status == st]))
    rows.append(r)
ib = pd.DataFrame(rows)
chk("identity-bin cells sum to population", int(ib[ib.top_fident_bin != "all"].n.sum()) == len(pop))
save(ib, "identity_bins_by_status.tsv",
     "Top-hit identity bin x damage-filter status (N >= 100 ORFs); damage = per-ORF C>T 5' pos 1")

# fraction failing the filter per identity bin (all N >= 100, and top-hit qcov >= 0.9 only)
rows = []
for bname in BIN_ORDER + ["all"]:
    for lab, msk in [("all", pd.Series(True, index=pop.index)), ("top_qcov>=0.9", pop.top_qcov >= 0.9)]:
        if bname == "no hit" and lab != "all":
            continue
        sub = pop[msk & ((pop.top_fident_bin == bname) if bname != "all" else True)]
        rows.append({"top_fident_bin": bname, "subset": lab, "n": len(sub), "n_passed": int(sub.ancient_own_config.sum()),
                     "n_failed": int((~sub.ancient_own_config).sum()), "frac_failed": (~sub.ancient_own_config).mean(),
                     "frac_CT5_1_gt_0.05_all": (sub.CT5_1 > 0.05).mean()})
save(pd.DataFrame(rows), "fail_fraction_by_identity_bin.tsv",
     "Fraction of N >= 100 ORFs failing the damage filter, per top-hit identity bin")

# same with the Fig 2B-parity hit (first hit with alnlen >= 100) for robustness
pop["top100_fident_bin"] = fbin(pop.top100_fident)
rows = []
for st in ["passed", "failed"]:
    for bname in BIN_ORDER:
        sub = pop[(pop.status == st) & (pop.top100_fident_bin == bname)]
        r = {"status": st, "top100_fident_bin": bname}
        r.update(cellstats(sub))
        rows.append(r)
save(pd.DataFrame(rows), "identity_bins_by_status_top100.tsv",
     "Same, binned on the first hit with alnlen >= 100 (the hit notebook 02.AA kept)")

# ------------------------------------------------------------------ identity x qcov x status (R2.1h)
pop["top_qcov_bin"] = pd.cut(pop.top_qcov, [-np.inf, 0.5, 0.9, np.inf], right=False,
                             labels=["<0.5", "0.5-0.9", ">=0.9"]).astype(object)
pop.loc[pop.top_qcov.isna(), "top_qcov_bin"] = "no hit"
rows = []
for st in ["passed", "failed"]:
    for bname in BIN_ORDER:
        for qb in (["no hit"] if bname == "no hit" else ["<0.5", "0.5-0.9", ">=0.9"]):
            sub = pop[(pop.status == st) & (pop.top_fident_bin == bname) & (pop.top_qcov_bin == qb)]
            x = sub.CT5_1.dropna()
            rows.append({"status": st, "top_fident_bin": bname, "top_qcov_bin": qb, "n": len(sub),
                         "CT5_1_median": x.median() if len(x) else np.nan,
                         "frac_CT5_1_gt_0.05": (x > 0.05).mean() if len(x) else np.nan,
                         "reads_median": sub.n_idx.median()})
iq = pd.DataFrame(rows)
chk("identity x qcov cells sum to population", int(iq.n.sum()) == len(pop))
save(iq, "identity_qcov_status.tsv", "Joint identity x query coverage x status (N >= 100)")

# ------------------------------------------------------------------ read support bins (R2.1g)
pop["reads_bin"] = pd.cut(pop.n_idx, [100, 200, 500, 1000, 5000, np.inf], right=False,
                          labels=["100-199", "200-499", "500-999", "1000-4999", ">=5000"]).astype(object)
rows = []
for st in ["passed", "failed"]:
    for rb in ["100-199", "200-499", "500-999", "1000-4999", ">=5000"]:
        sub = pop[(pop.status == st) & (pop.reads_bin == rb)]
        x = sub.CT5_1.dropna()
        rows.append({"status": st, "reads_bin": rb, "n": len(sub),
                     "CT5_1_median": x.median(), "CT5_1_q25": x.quantile(.25), "CT5_1_q75": x.quantile(.75),
                     "frac_CT5_1_gt_0.05": (x > 0.05).mean(), "frac_CT5_1_gt_0.10": (x > 0.10).mean(),
                     "frac_CT5_1_le_bg": (sub.CT5_1_excess <= 0).mean(),
                     "frac_ORF_rule_pass(CT5_1to5_max>0.05)": (sub.CT5_1to5_max > 0.05).mean(),
                     "frac_any_type_5p_1to5_gt_0.05": (sub.max_any_5p_1to5 > 0.05).mean(),
                     "best_post_median": sub.k3_best_post.median(),
                     "frac_best_post_lt_0.9": (sub.k3_best_post < 0.9).mean()})
save(pd.DataFrame(rows), "read_support_bins_by_status.tsv",
     "Per-ORF damage by read support (N >= 100); frac_CT5_1_le_bg = C>T pos1 not above the ORF's own "
     "interior (pos 6-25) C>T mean; frac_ORF_rule_pass = the published 5% rule applied to the single ORF (the stored "
     "weighted 5p profile carries only C>T, so the rule is max C>T 5' pos 1-5 > 0.05); frac_any_type_5p_1to5_gt_0.05 "
     "= any of the 12 substitution types > 0.05 at 5' pos 1-5 (noise indicator)")

# ------------------------------------------------------------------ 100% identity cohort (R3.5, R3.14)
def cohort_rows(mask, label):
    out = []
    for st in ["passed", "failed", "all"]:
        sub = pop[mask & ((pop.status == st) if st != "all" else True)]
        rest = pop[~mask & ((pop.status == st) if st != "all" else True)]
        x = sub.CT5_1.dropna(); y = rest.CT5_1.dropna()
        if len(x) and len(y):
            u = stats.mannwhitneyu(x, y, alternative="two-sided")
            auc = u.statistic / (len(x) * len(y))  # P(cohort > rest) + 0.5 P(tie)
            p = u.pvalue
        else:
            auc = p = np.nan
        out.append({"cohort": label, "status": st, "n_cohort": len(sub), "n_rest": len(rest),
                    "cohort_CT5_1_median": x.median(), "cohort_CT5_1_q25": x.quantile(.25),
                    "cohort_CT5_1_q75": x.quantile(.75),
                    "rest_CT5_1_median": y.median(), "rest_CT5_1_q25": y.quantile(.25),
                    "rest_CT5_1_q75": y.quantile(.75),
                    "cohort_frac_gt_0.05": (x > 0.05).mean(), "rest_frac_gt_0.05": (y > 0.05).mean(),
                    "cohort_frac_gt_0.10": (x > 0.10).mean(), "rest_frac_gt_0.10": (y > 0.10).mean(),
                    "cohort_excess_median": sub.CT5_1_excess.median(),
                    "rest_excess_median": rest.CT5_1_excess.median(),
                    "cohort_reads_median": sub.n_idx.median(), "rest_reads_median": rest.n_idx.median(),
                    "AUC_cohort_gt_rest": auc, "MWU_p": p,
                    "cohort_in_fig2b": int(sub.in_fig2b.sum()),
                    "cohort_fig2b_id_collision": int(sub.fig2b_id_collision_row.sum())})
    return out


c100 = pop.top_fident >= 0.9995
c99 = (pop.top_fident >= 0.99) & (pop.top_qcov >= 0.9)
rows = cohort_rows(c100, "top-hit fident = 1.000") + cohort_rows(c99, "top-hit fident >= 0.99 & qcov >= 0.9")
coh = pd.DataFrame(rows)
save(coh, "cohort_100pct.tsv", "100%-identity cohort vs the rest (N >= 100, query-centric top hit)", "%.3g")

# redundancy of the cohort's top targets (is the 100% peak made of many ORFs hitting the same nr entries?)
allt = t[t.top_target.notna()]
tcount = allt.groupby("top_target").size()
rows = []
for lab, msk in [("top-hit fident = 1.000", c100), ("top-hit fident >= 0.99 & qcov >= 0.9", c99)]:
    for st in ["passed", "failed"]:
        sub = pop[msk & (pop.status == st)]
        ntg = sub.top_target.map(tcount)
        rows.append({"cohort": lab, "status": st, "n_orfs": len(sub), "n_distinct_top_targets": sub.top_target.nunique(),
                     "frac_orfs_whose_target_is_top_hit_of_>=2_KapK_ORFs": (ntg >= 2).mean(),
                     "median_KapK_ORFs_per_target": ntg.median(),
                     "n_runs": sub.run.nunique(),
                     "frac_megahit": (sub.assembler == "megahit").mean(),
                     "frac_configSafe": (sub.assembler == "configSafe").mean(),
                     "frac_configUnsafe": (sub.assembler == "configUnsafe").mean(),
                     "median_orf_len_nt": sub.orf_len.median(),
                     "median_top_alnlen": sub.top_alnlen.median()})
save(pd.DataFrame(rows), "cohort_100pct_targets.tsv",
     "100%-identity cohort: target redundancy and composition (top target counted over all KapK ORFs)")

# published Fig. 2B rows (204,052) at fident 1.000: own-config ancient vs ID-collision rows
f2 = t[t.in_fig2b].copy()
chk("Fig 2B rows = 204,052 in table", len(f2) == 204052)
f2["fig2b_class"] = np.where(f2.fig2b_id_collision_row, "ID collision (not ancient in own config)",
                             "ancient in own config")
rows = []
for lab, m in [("Fig2B fident = 1.000", f2.fig2b_fident >= 0.9995), ("Fig2B fident < 1.000", f2.fig2b_fident < 0.9995),
               ("Fig2B all", f2.fig2b_fident.notna())]:
    for cl in ["ancient in own config", "ID collision (not ancient in own config)"]:
        sub = f2[m & (f2.fig2b_class == cl)]
        x = sub.CT5_1.dropna()
        rows.append({"fig2b_subset": lab, "class": cl, "n": len(sub), "n_with_CT5_1": len(x),
                     "n_N_ge_100": int(sub.in_k3_report.sum()),
                     "CT5_1_median": x.median() if len(x) else np.nan,
                     "CT5_1_q25": x.quantile(.25) if len(x) else np.nan,
                     "CT5_1_q75": x.quantile(.75) if len(x) else np.nan,
                     "frac_gt_0.05": (x > 0.05).mean() if len(x) else np.nan,
                     "reads_median": sub.n_idx.median(),
                     "frac_raw_top_fident_1.000": (sub.top_fident >= 0.9995).mean()})
fb = pd.DataFrame(rows)
chk("Fig 2B fident=1.000 rows = 4,226", int(fb[fb.fig2b_subset == "Fig2B fident = 1.000"].n.sum()) == 4226,
    str(int(fb[fb.fig2b_subset == "Fig2B fident = 1.000"].n.sum())))
chk("Fig 2B fident=1.000 ID-collision rows = 1,088",
    int(fb[(fb.fig2b_subset == "Fig2B fident = 1.000") & fb["class"].str.startswith("ID")].n.sum()) == 1088)
save(fb, "fig2b_published_100pct.tsv",
     "Published Fig. 2B rows: damage of the plotted ORF itself, own-config ancient vs ID-collision rows")

# ------------------------------------------------------------------ per-BAM library damage
rows = []
for b, sub in pop.groupby("bam_base"):
    a = sub[sub.ancient_own_config].CT5_1.dropna(); f = sub[~sub.ancient_own_config].CT5_1.dropna()
    rows.append({"bam_base": b, "run": sub.run.iloc[0], "assembler": sub.assembler.iloc[0],
                 "n_N_ge_100": len(sub), "n_passed": int(sub.ancient_own_config.sum()),
                 "passed_CT5_1_median": a.median() if len(a) else np.nan,
                 "passed_CT5_1_q25": a.quantile(.25) if len(a) else np.nan,
                 "passed_CT5_1_q75": a.quantile(.75) if len(a) else np.nan,
                 "failed_CT5_1_median": f.median() if len(f) else np.nan,
                 "all_CT5_1_median": sub.CT5_1.median()})
lib = pd.DataFrame(rows).sort_values("passed_CT5_1_median", ascending=False)
lib["rank_by_passed_median"] = np.arange(1, len(lib) + 1)
chk("per-BAM table has 115 rows", len(lib) == 115)
save(lib, "per_bam_library_damage.tsv", "Library-level damage: per-BAM median C>T 5' pos 1 of passed ORFs")

# ------------------------------------------------------------------ cluster-level vs ORF-level
cl = pd.read_csv(OUT + "/cluster_profiles_25pos.tsv", sep="\t")
rows = []
for ps in [True, False]:
    s = cl[cl.pass_stored == ps]
    rows.append({"cluster_pass": ps, "n_clusters": len(s), "n_members_argmax": int(s.n_members_argmax.sum()),
                 "CT5_1_median": s.CT5_1.median(), "CT5_1_min": s.CT5_1.min(), "CT5_1_max": s.CT5_1.max(),
                 "CT5_interior_6_25_median": s[["CT5_%d" % i for i in range(6, 26)]].mean(axis=1).median(),
                 "GA3_1_median": s.GA3_1.median(),
                 "GA3_interior_6_25_median": s[["GA3_%d" % i for i in range(6, 26)]].mean(axis=1).median()})
save(pd.DataFrame(rows), "cluster_level_summary.tsv", "Cluster-level (k3, clustersMin100) curves, pass vs fail")

# ------------------------------------------------------------------ member heterogeneity of clusters (R2.1g)
rows = []
for (b, c), sub in pop.groupby(["bam_base", "k3_best"]):
    x = sub.CT5_1
    rows.append({"bam_base": b, "cluster": int(c), "pass": bool(sub.best_pass.iloc[0]), "n_members_argmax": len(sub),
                 "member_CT5_1_median": x.median(), "member_CT5_1_q25": x.quantile(.25),
                 "member_CT5_1_q75": x.quantile(.75), "frac_members_CT5_1_le_0.05": (x <= 0.05).mean(),
                 "frac_members_CT5_1_gt_0.05": (x > 0.05).mean(),
                 "member_posterior_median": sub.k3_best_post.median()})
het = pd.DataFrame(rows).merge(cl[["bam_base", "cluster", "CT5_1"]].rename(columns={"CT5_1": "cluster_CT5_1"}),
                               on=["bam_base", "cluster"], how="left")
het = het.sort_values(["pass", "frac_members_CT5_1_le_0.05"], ascending=[False, False])
chk("member heterogeneity: members sum to population", int(het.n_members_argmax.sum()) == len(pop))
het.to_csv(TD + "/cluster_member_damage.tsv", sep="\t", index=False, float_format="%.6g")
hp = het[het["pass"]]
rows = []
for lab, m in [("all passing clusters", hp.n_members_argmax > 0),
               ("passing clusters with > 50% of members at CT5_1 <= 0.05", hp["frac_members_CT5_1_le_0.05"] > 0.5),
               ("passing clusters with 10-50% of members at CT5_1 <= 0.05",
                (hp["frac_members_CT5_1_le_0.05"] > 0.1) & (hp["frac_members_CT5_1_le_0.05"] <= 0.5)),
               ("passing clusters with <= 10% of members at CT5_1 <= 0.05", hp["frac_members_CT5_1_le_0.05"] <= 0.1)]:
    sub = hp[m]
    nlow = int((sub.n_members_argmax * sub["frac_members_CT5_1_le_0.05"]).round().sum())
    rows.append({"group": lab, "n_clusters": len(sub), "n_BAMs": sub.bam_base.nunique(),
                 "n_member_ORFs": int(sub.n_members_argmax.sum()), "n_members_CT5_1_le_0.05": nlow,
                 "cluster_CT5_1_median": sub.cluster_CT5_1.median()})
save(pd.DataFrame(rows), "passing_cluster_heterogeneity.tsv",
     "Passing clusters: how many of their member ORFs are individually undamaged (CT5_1 <= 0.05)")
pl = pop[pop.ancient_own_config & (pop.CT5_1 <= 0.05)]
top5 = pl.groupby("bam_base").size().sort_values(ascending=False)
chk("passed ORFs with CT5_1 <= 0.05 (info)", True,
    "%d (%.2f%% of passed); top 5 BAMs hold %d (%.1f%%): %s" % (len(pl), 100 * len(pl) / 568158, top5.head(5).sum(),
                                                             100 * top5.head(5).sum() / len(pl),
                                                             "; ".join("%s=%d" % (k, v) for k, v in top5.head(5).items())))

md.insert(0, "# A1 auto-generated summary tables\n\nGenerated by scripts/summarize.py from orf_table_kapk.tsv.gz.\n")
with open(TD + "/summary_autogen.md", "w") as fh:
    fh.write("\n".join(md) + "\n")
with open(OUT + "/logs/step5_checks.txt", "w") as fh:
    fh.write("\n".join(checks) + "\n")
print("done")
