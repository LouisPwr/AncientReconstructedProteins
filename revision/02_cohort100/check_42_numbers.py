#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py);
# the inputs are read from the work folders of 01_perorf_damage and 02_cohort100. Logic unchanged.
# Paper items: Supplementary Section S3, "The 100% identity cohort" (read support median 241 reads, query coverage
# median 0.99; 1,341 of the 1,518 undamaged bacterial-hit ORFs (88.3%) from the five BAM files) and "Best hits"
# (78.5% of the ORFs with a hit covered over >= 90% of their length; 110,180 distinct identifiers without a hit).
"""Check Results 4.2 numbers (Louis's replacement text) against the per-ORF table.

Reads, read-only:
  $ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz  (per-ORF table, 1,931,752 rows)
  $ANCPROT_WORK/02_cohort100/orf_groups.tsv.gz, accession_annotation.tsv  (cohort groups P100/F100/Pbase,
      written by 01_select_groups.py and 03_annotate_summarize.py)
Writes only to the output folder given as argv[1].
Usage: python3 -I check_42_numbers.py OUTDIR
Computes what no existing table has:
  (1) which five BAM files hold most undamaged authenticated ORFs, and their share of the
      47,684 undamaged authenticated ORFs and of the 1,518 undamaged bacterial-hit cohort ORFs;
  (2) read support and query coverage of the 100% cohort versus the other authenticated ORFs with a hit.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import numpy as np, pandas as pd

A1 = paths.WORK + "/01_perorf_damage"
A1B = paths.WORK + "/02_cohort100"
out = sys.argv[1]
os.makedirs(out, exist_ok=True)
log = open(os.path.join(out, "check_42_numbers.log"), "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")

cols = ["bam_base", "run", "assembler", "orf_id", "n_idx", "ancient_own_config", "in_k3_report",
        "CT5_1", "nr_any_hit", "top_fident", "top_qcov", "top_evalue", "top_alnlen"]
t = pd.read_csv(f"{A1}/orf_table_kapk.tsv.gz", sep="\t", usecols=cols, low_memory=False)
P("rows", len(t))
a = t[t.ancient_own_config.astype(str).isin(["True", "1"])].copy()
P("authenticated", len(a))
a["undam"] = a.CT5_1 <= 0.05
und = a[a.undam]
P("authenticated with CT5_1 <= 0.05", len(und), round(100 * len(und) / len(a), 2))

# (1) five BAM files
c = und.groupby("bam_base").size().sort_values(ascending=False)
top5 = c.head(5)
P("\nTop 10 BAM files by number of undamaged authenticated ORFs:")
for k, v in c.head(10).items():
    P(f"  {v:6d}  {100*v/len(und):5.1f}%  {k}")
P("top5 sum", top5.sum(), "share of undamaged", round(100 * top5.sum() / len(und), 1))
top5_set = set(top5.index)
top5.rename("n_undamaged_authenticated").to_frame().to_csv(os.path.join(out, "top5_bam_files_undamaged.tsv"), sep="\t")

# cohort groups
g = pd.read_csv(f"{A1B}/orf_groups.tsv.gz", sep="\t", low_memory=False)
P("\norf_groups columns:", list(g.columns))

# ---- cohort: bacterial-hit undamaged ORFs from the five BAM files
a_ = pd.read_csv(f"{A1B}/accession_annotation.tsv", sep="\t", dtype=str, usecols=["accession", "domain"])
p100 = g[g.group == "P100"].merge(a_, left_on="top_target", right_on="accession", how="left")
p100 = p100.merge(t[["bam_base", "orf_id", "CT5_1", "n_idx", "top_qcov"]].rename(columns={"n_idx": "n_idx_t", "top_qcov": "qcov_t"}),
                  on=["bam_base", "orf_id"], how="left")
P("\nP100 rows", len(p100), "missing CT5_1", int(p100.CT5_1.isna().sum()))
bact = p100[p100.domain == "Bacteria"]
bu = bact[bact.CT5_1 <= 0.05]
P("P100 bacterial best hit", len(bact), "of which CT5_1 <= 0.05:", len(bu), f"({100*len(bu)/len(bact):.1f}% of bacterial)")
P("P100 undamaged (CT5_1 <= 0.05) all domains", int((p100.CT5_1 <= 0.05).sum()))
in5 = bu.bam_base.isin(top5_set)
P("undamaged bacterial P100 ORFs from the five BAM files:", int(in5.sum()), f"{100*in5.mean():.1f}%")
# the five files named in S3
named = {"119_B3_116_L0_KapK-12-1-27_0.raw-derep.mapping.carpedeam.configSafe",
         "119_B3_116_L0_KapK-12-1-27_0.raw-derep.mapping.carpedeam.configUnsafe",
         "69_B2_97_L0_KapK-12-1-33_0.raw-derep.mapping.carpedeam.configSafe",
         "69_B2_97_L0_KapK-12-1-33_0.raw-derep.mapping.carpedeam.configUnsafe",
         "69_B2_97_L0_KapK-12-1-31_0.raw-derep.mapping.carpedeam.configUnsafe"}
P("five BAM files named in S3 == top5 by undamaged count:", named == top5_set)
bc = bu.groupby("bam_base").size().sort_values(ascending=False)
bc.rename("n_undamaged_bacterial_P100").to_frame().to_csv(os.path.join(out, "undamaged_bacterial_P100_by_bam.tsv"), sep="\t")
P("top 8 BAM files for the 1,518:"); [P(f"  {v:5d} {k}") for k, v in bc.head(8).items()]
# share of all P100 undamaged
P("share of the 1,518 in top-5 files:", f"{100*bc[bc.index.isin(top5_set)].sum()/len(bu):.1f}%")
P("share of ALL authenticated ORFs that sit in these five BAM files:",
  f"{100*a.bam_base.isin(top5_set).mean():.1f}% ({int(a.bam_base.isin(top5_set).sum())} of {len(a)})")

# ---- (2) cohort vs other authenticated ORFs WITH a hit: read support and query coverage
ah = a[a.nr_any_hit.astype(str).isin(["True", "1"])].copy()
ah["coh"] = ah.top_fident >= 0.9995
P("\nauthenticated with hit", len(ah), "cohort", int(ah.coh.sum()))
def q(s): return f"median {s.median():.3f} (IQR {s.quantile(.25):.3f}-{s.quantile(.75):.3f})"
rows = []
for name, x in [("100% cohort, authenticated", ah[ah.coh]), ("other authenticated with hit", ah[~ah.coh]),
                ("all authenticated with hit", ah)]:
    P(f"{name:32s} n={len(x):7d} reads {q(x.n_idx)}; qcov {q(x.top_qcov)}; qcov>=0.9 {100*(x.top_qcov>=0.9).mean():.1f}%")
    rows.append(dict(group=name, n=len(x), reads_median=x.n_idx.median(), reads_q25=x.n_idx.quantile(.25), reads_q75=x.n_idx.quantile(.75),
                     qcov_median=x.top_qcov.median(), qcov_q25=x.top_qcov.quantile(.25), qcov_q75=x.top_qcov.quantile(.75),
                     frac_qcov_ge_09=(x.top_qcov >= 0.9).mean()))
pd.DataFrame(rows).to_csv(os.path.join(out, "cohort_reads_qcov.tsv"), sep="\t", index=False)
# E-value / qcov / identity summaries (cross-check of fig2_numbers.tsv)
ev = ah.top_evalue
P("\nE-value median", f"{ev.median():.3g}", "E==0:", int((ev == 0).sum()), f"E<=1e-10: {100*(ev<=1e-10).mean():.1f}%")
P("qcov median", f"{ah.top_qcov.median():.4f}", "qcov>=0.9", f"{100*(ah.top_qcov>=0.9).mean():.2f}%", int((ah.top_qcov >= 0.9).sum()))
P("identity median", f"{ah.top_fident.median():.4f}", "IQR", f"{ah.top_fident.quantile(.25):.4f}-{ah.top_fident.quantile(.75):.4f}",
  "<0.5:", int((ah.top_fident < .5).sum()), f"{100*(ah.top_fident<.5).mean():.2f}%", " 1 in", f"{1/(ah.top_fident<.5).mean():.2f}")
P("identity==1.000 n", int(ah.coh.sum()), f"{100*ah.coh.mean():.2f}% of with-hit;", f"{100*ah.coh.sum()/len(a):.2f}% of all authenticated")
nh = a[~a.nr_any_hit.astype(str).isin(["True", "1"])]
P("no hit:", len(nh), f"{100*len(nh)/len(a):.2f}%", "distinct orf_id", nh.orf_id.nunique())
# does a median qcov/reads difference matter? Mann-Whitney
from scipy.stats import mannwhitneyu
for col in ["n_idx", "top_qcov"]:
    u = mannwhitneyu(ah[ah.coh][col], ah[~ah.coh][col])
    P(f"MWU cohort vs other, {col}: AUC={u.statistic/(ah.coh.sum()*(~ah.coh).sum()):.3f} p={u.pvalue:.2g}")
# failed cohort for comparison of qcov/reads
f = t[(t.in_k3_report.astype(str).isin(["True","1"])) & (~t.ancient_own_config.astype(str).isin(["True","1"])) & (t.top_fident >= 0.9995)]
P("failed 100% cohort n", len(f), "reads", q(f.n_idx), "qcov", q(f.top_qcov))
log.close()

# ---- appended: why 110,180 distinct identifiers among 111,361 ORFs without a hit
log = open(os.path.join(out, "check_42_numbers.log"), "a")
nh = a[~a.nr_any_hit.astype(str).isin(["True", "1"])]
dup = nh[nh.duplicated("orf_id", keep=False)]
log.write(f"\nno-hit ORFs {len(nh)}; distinct orf_id {nh.orf_id.nunique()}; rows sharing an orf_id with another no-hit row {len(dup)}\n")
log.write("assemblers of the duplicated rows: " + str(dup.assembler.value_counts().to_dict()) + "\n")
log.write("duplicated orf_ids occurring in exactly 2 rows with both configSafe and configUnsafe: "
          + str(int((dup.groupby("orf_id").assembler.apply(lambda s: set(s) == {"configSafe", "configUnsafe"})).sum())) + "\n")
log.close()
print(open(os.path.join(out, "check_42_numbers.log")).read()[-500:])
