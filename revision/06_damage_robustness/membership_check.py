#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Do AdDeam's membership probabilities flag the authenticated ORFs that are undamaged on their
own reads?

Read-only. Run, for example:
    python3 membership_check.py --outdir <folder>            # defaults below = the paper clustering
    python3 membership_check.py --clusters <rerun folder> --suffix _clusters --outdir <folder>

Population (as in the paper; logic of threshold_check_rerun.py, see "Origin" below):
  - ORF-level clustering: <clusters>/<list><suffix>/GMM/k<K>/cluster_report_k<K>.tsv for the BAM lists
    in --lists whose BAM is in the ORF table (the paper's 115 lists).
  - Assigned cluster of an ORF: the first maximum of the columns Cluster1..ClusterK (np.argmax, as in
    AdDeam; the report has no separate column for it).
  - A cluster passes if its representative profile (cluster_<c>_weighted_profile_5p.prof) has C->T
    above --threshold (0.05) at any of the first five 5' positions. ORFs assigned to a passing cluster
    are authenticated (paper: 993,281 clustered, 568,158 authenticated).
  - Undamaged on its own reads: CT5_1 <= --undamaged (0.05) in the ORF table (individual C->T at the
    first 5' position; A1_damage_identity). Others: every other authenticated ORF (paper: 47,684
    undamaged, 520,474 others).
  - Mixed cluster: a passing cluster in which more than --mixed-share (0.5) of the assigned ORFs are
    undamaged on their own reads (paper clustering: 11 clusters).

Per authenticated ORF it takes
  - p_assigned: the probability of the assigned cluster (Cluster<c> of the report);
  - dist_norm: ClusterCenterDist divided by the largest ClusterCenterDist among the ORFs assigned to
    the same cluster (0-1). In the AdDeam version used for the paper (see the README) ClusterCenterDist is
    already divided by that maximum (and rounded to 4 decimals); the script checks this and divides
    again, which then changes nothing.
and compares undamaged vs others: median, quartiles, IQR, share below the probability cut-offs
(--prob-cuts) and above the distance cut-offs (--dist-cuts), and the AUC (Mann-Whitney U / n1 n2:
probability that a random undamaged ORF has a lower probability, or a larger distance, than a random
other ORF; ties count one half; 0.5 = no difference). Scopes: all authenticated ORFs, the mixed
clusters, and the other passing clusters. It also counts what a cut-off on p_assigned (ORFs with
p_assigned below the cut-off are removed) would remove.

Self-checks (printed as PASS/FAIL; the paper values are given for orientation):
  - recomputed authentication agrees with the ORF table's ancient_own_config for every clustered ORF;
  - optional (--membership): probabilities, assigned cluster and ClusterCenterDist agree with the
    earlier membership table of A1_damage_identity (p1-p3, k3_best, k3_best_post, center_dist).

Writes (in --outdir):
  membership_check_summary.tsv   scope x group: n, medians, quartiles, IQR, shares, AUC
  membership_check_cutoffs.tsv   per probability cut-off and scope: ORFs removed, by group
  membership_check_clusters.tsv  one row per passing cluster: members, undamaged, mixed flag,
                                 per-group medians and shares
  membership_check_orfs.tsv.gz   one row per authenticated ORF (--no-orf-table to skip)
  membership_check.md            the main numbers as markdown tables
  membership_check_checks.tsv    the self-checks

Origin: the list handling, folder lookup, report reading (first maximum), representative profile
(ct_column) and sample-name parsing are copied from threshold_check_rerun.py (Louis Kraft,
December 2026; also used by compare_addeam_runs.py). Changes: the probability of the assigned
cluster, all Cluster<c> values and ClusterCenterDist are kept per ORF; pandas/numpy/scipy are used
for the statistics; the threshold sweep and the part on the 661 selected sequences are left out;
checks and the tables above are added.

Requires Python >= 3.8, pandas, numpy, scipy.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import argparse
import csv
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

RES = paths.RESULTS

# Values of the paper clustering (for the self-checks; not used in any computation).
PAPER = {"lists": 115, "clusters": 345, "passing": 227, "clustered": 993281,
         "authenticated": 568158, "undamaged": 47684, "others": 520474, "mixed": 11}

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--clusters", default=RES + "/addeam-orf-clustering",
                help="folder with <list><suffix>/GMM/k<K>/ (default: the paper clustering)")
ap.add_argument("--suffix", default="_clustersMin100",
                help="_clustersMin100 (paper, default) or _clusters (reruns)")
ap.add_argument("--lists", default=RES + "/addeam-orf-clustering-rerun/lists",
                help="folder with the <list>.txt BAM lists (names and BAM file names)")
ap.add_argument("--orf-table", default=paths.WORK + "/01_perorf_damage/orf_table_kapk.tsv.gz")
ap.add_argument("--membership", default=paths.WORK + "/01_perorf_damage/membership_kapk.tsv.gz",
                help="optional cross-check table (p1-p3, k3_best, k3_best_post, center_dist); '' to skip")
ap.add_argument("--k", type=int, default=3)
ap.add_argument("--threshold", type=float, default=0.05,
                help="cluster passes if representative C->T > threshold at 5' positions 1-5")
ap.add_argument("--undamaged", type=float, default=0.05,
                help="ORF undamaged on its own reads if CT5_1 <= this value")
ap.add_argument("--mixed-share", type=float, default=0.5,
                help="mixed cluster: passing, and more than this share of its ORFs undamaged")
ap.add_argument("--prob-cuts", type=float, nargs="+", default=[0.99, 0.95, 0.90])
ap.add_argument("--dist-cuts", type=float, nargs="+", default=[0.5, 0.8])
ap.add_argument("--outdir", default=".")
ap.add_argument("--no-orf-table", action="store_true", help="do not write membership_check_orfs.tsv.gz")
args = ap.parse_args()
K = args.k
csv.field_size_limit(10**9)
os.makedirs(args.outdir, exist_ok=True)

checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "result": "PASS" if ok else "FAIL", "detail": detail})
    print("{}  {}  {}".format("PASS" if ok else "FAIL", name, detail), flush=True)


def pct(a, b):
    return "{:.1f}%".format(100.0 * a / b) if b else "n/a"


# ------------------------------------------------- copied from threshold_check_rerun.py
def ct_column(path, nrows=5):
    with open(path) as fh:
        rows = [ln.split() for ln in fh if ln.strip()]
    head = rows[0]
    j = head.index("C>T") if "C>T" in head else 5
    return [float(r[j]) for r in rows[1:1 + nrows]]


def cluster_dir(name):
    exact = os.path.join(args.clusters, name + args.suffix)
    if os.path.isdir(exact):
        return exact
    hits = [d for d in glob.glob(os.path.join(glob.escape(args.clusters), glob.escape(name) + ".*" + args.suffix))
            if os.path.isdir(d)]
    if len(hits) > 1:
        sys.exit("More than one folder for %s: %s" % (name, ", ".join(sorted(hits))))
    return hits[0] if hits else exact


# ------------------------------------------------- ORF table
print("Reading the ORF table ...", file=sys.stderr, flush=True)
tab = pd.read_csv(args.orf_table, sep="\t",
                  usecols=["bam_base", "orf_id", "in_k3_report", "ancient_own_config", "CT5_1"],
                  dtype={"bam_base": str, "orf_id": str, "in_k3_report": str,
                         "ancient_own_config": str, "CT5_1": float})
for c in ("in_k3_report", "ancient_own_config"):
    tab[c] = tab[c].str.strip().str.lower().isin(["true", "1", "yes"])
table_bases = set(tab["bam_base"].unique())
if tab.duplicated(["bam_base", "orf_id"]).any():
    sys.exit("ORF table has duplicate (bam_base, orf_id) keys")


def table_base_for(fb):
    best = None
    for b in table_bases:
        if (fb == b or fb.startswith(b + ".")) and (best is None or len(b) > len(best)):
            best = b
    return best


# ------------------------------------------------- clusterings (logic of threshold_check_rerun.py)
rep = {}        # (bam_base, c) -> representative max C->T, 5' positions 1-5
rows = []       # one per clustered ORF
n_lists = n_missing = 0
n_unsorted = 0  # reports whose rows are not ordered by assigned cluster (AdDeam writes them so)
for lf in sorted(glob.glob(os.path.join(args.lists, "*.txt"))):
    name = os.path.basename(lf)[:-4]
    fbs = []
    with open(lf) as fh:
        for ln in fh:
            ln = ln.strip()
            if ln:
                b = os.path.basename(ln)
                fbs.append(b[:b.rfind(".")] if "." in b else b)
    tbase = None
    for fb in fbs:
        tbase = tbase or table_base_for(fb)
    if tbase is None:
        continue  # not a list of the paper
    n_lists += 1
    kdir = os.path.join(cluster_dir(name), "GMM", "k%d" % K)
    rp = os.path.join(kdir, "cluster_report_k%d.tsv" % K)
    if not os.path.isfile(rp):
        n_missing += 1
        continue
    with open(rp) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        ccols = [c for c in rd.fieldnames if re.fullmatch(r"Cluster\d+", c)]
        for c in range(1, len(ccols) + 1):
            p = os.path.join(kdir, "cluster_%d_weighted_profile_5p.prof" % c)
            if os.path.isfile(p):
                rep[(tbase, c)] = max(ct_column(p))
        last_a = 0
        for row in rd:
            probs = [float(row[c]) for c in ccols]
            a = max(range(len(probs)), key=lambda i: probs[i]) + 1   # first maximum, like np.argmax
            if a < last_a:
                n_unsorted += 1
            last_a = a
            m = re.match(r"^(.*)_n(\d+)$", row["SampleName"])
            stem, n = (m.group(1), int(m.group(2))) if m else (row["SampleName"], None)
            orf = stem
            for fb in fbs:
                if stem.startswith(fb + "_"):
                    orf = stem[len(fb) + 1:]
                    break
            pmax = probs[a - 1]
            d = row.get("ClusterCenterDist")
            rec = {"bam_base": tbase, "orf_id": orf, "cluster": a, "n_mapped": n,
                   "p_assigned": pmax,
                   "n_tied_max": sum(1 for v in probs if v == pmax),
                   "center_dist_stored": float(d) if d not in (None, "") else np.nan}
            for i in range(K):
                rec["p%d" % (i + 1)] = probs[i] if i < len(probs) else np.nan
            rows.append(rec)

orf = pd.DataFrame(rows)
del rows
print("\n== {}  ({} lists of the paper, {} without a cluster report)".format(args.clusters, n_lists, n_missing))
check("paper lists found", n_lists == PAPER["lists"] and n_missing == 0,
      "{} lists, {} without report (paper {})".format(n_lists, n_missing, PAPER["lists"]))
check("reports ordered by assigned cluster (first maximum = AdDeam's assignment)", n_unsorted == 0,
      "{} out-of-order rows".format(n_unsorted))
check("ORF keys unique", not orf.duplicated(["bam_base", "orf_id"]).any())

# ------------------------------------------------- authentication
orf["cluster_max15"] = [rep.get((b, c), np.nan) for b, c in zip(orf["bam_base"], orf["cluster"])]
orf["authenticated"] = orf["cluster_max15"] > args.threshold
n_pass = sum(v > args.threshold for v in rep.values())
check("clusters / passing clusters", len(rep) == PAPER["clusters"] and n_pass == PAPER["passing"],
      "{} clusters, {} pass (paper {} / {})".format(len(rep), n_pass, PAPER["clusters"], PAPER["passing"]))

orf = orf.merge(tab, on=["bam_base", "orf_id"], how="left", validate="one_to_one")
n_notab = int(orf["in_k3_report"].isna().sum())
known = orf["in_k3_report"].fillna(False).astype(bool)
agree = int((orf.loc[known, "authenticated"] == orf.loc[known, "ancient_own_config"]).sum())
check("authentication agrees with ORF table ancient_own_config", n_notab == 0 and agree == len(orf),
      "{:,} of {:,} agree; {:,} not in the table's k3 population".format(agree, len(orf), len(orf) - int(known.sum())))
n_auth = int(orf["authenticated"].sum())
check("clustered / authenticated ORFs",
      len(orf) == PAPER["clustered"] and n_auth == PAPER["authenticated"],
      "{:,} / {:,} (paper {:,} / {:,})".format(len(orf), n_auth, PAPER["clustered"], PAPER["authenticated"]))

# ------------------------------------------------- normalized distance
# Divide by the largest ClusterCenterDist among the ORFs assigned to the same cluster.
gmax = orf.groupby(["bam_base", "cluster"])["center_dist_stored"].transform("max")
orf["dist_norm"] = np.where(gmax > 0, orf["center_dist_stored"] / gmax, 0.0)
cl_max = orf.groupby(["bam_base", "cluster"])["center_dist_stored"].max()
n_cl_nonempty = len(cl_max)
n_cl_max1 = int((cl_max == 1.0).sum())
n_cl_max0 = int((cl_max == 0.0).sum())
cl_size = orf.groupby(["bam_base", "cluster"]).size()
size0 = cl_size[cl_max[cl_max == 0.0].index]
auth0 = int(orf.loc[orf["authenticated"] & (gmax == 0.0)].shape[0])
check("stored ClusterCenterDist already normalized (max = 1 in every non-empty cluster)",
      n_cl_max1 + n_cl_max0 == n_cl_nonempty,
      "{} of {} non-empty clusters have max 1.0; {} have max 0 (all their ORFs at the center; "
      "{}-{} ORFs each, {} ORFs in all, {} of them authenticated; dist_norm set to 0 as in AdDeam)".format(
          n_cl_max1, n_cl_nonempty, n_cl_max0, int(size0.min()) if len(size0) else 0,
          int(size0.max()) if len(size0) else 0, int(size0.sum()), auth0))
check("ClusterCenterDist present for every clustered ORF", int(orf["center_dist_stored"].isna().sum()) == 0,
      "{} missing".format(int(orf["center_dist_stored"].isna().sum())))
n_ties = int((orf["n_tied_max"] > 1).sum())
n_ties_auth = int(((orf["n_tied_max"] > 1) & orf["authenticated"]).sum())
print("ORFs with a tie at the highest probability: {:,} clustered, {:,} authenticated".format(n_ties, n_ties_auth))

# ------------------------------------------------- optional cross-check with the earlier membership table
if args.membership and os.path.isfile(args.membership) and K == 3:
    mem = pd.read_csv(args.membership, sep="\t",
                      usecols=["bam_base", "orf_id", "in_k3_report", "p1", "p2", "p3", "k3_best",
                               "k3_best_post", "center_dist"],
                      dtype={"bam_base": str, "orf_id": str, "in_k3_report": str})
    mem = mem[mem["in_k3_report"].str.strip().str.lower().isin(["true", "1", "yes"])]
    mem = mem.rename(columns={"p%d" % i: "p%d_mem" % i for i in range(1, K + 1)})
    x = orf.merge(mem.drop(columns="in_k3_report"), on=["bam_base", "orf_id"], how="left", indicator=True)
    found = int((x["_merge"] == "both").sum())
    same_c = int((x["k3_best"] == x["cluster"]).sum())
    same_p = int(np.isclose(x["k3_best_post"], x["p_assigned"], atol=5e-5, rtol=0).sum())
    same_d = int(np.isclose(x["center_dist"], x["center_dist_stored"], atol=5e-5, rtol=0).sum())
    same_all_p = int(np.logical_and.reduce([np.isclose(x["p%d_mem" % i], x["p%d" % i], atol=5e-5, rtol=0)
                                            for i in range(1, K + 1)]).sum())
    check("cross-check with membership table (found / cluster / p_assigned / all p / distance)",
          found == len(orf) == same_c == same_p == same_d == same_all_p and len(mem) == len(orf),
          "{:,} rows in table; found {:,}; same cluster {:,}; same p_assigned {:,}; same p1-p3 {:,}; "
          "same distance {:,} (of {:,})".format(len(mem), found, same_c, same_p, same_all_p, same_d, len(orf)))
    del mem, x
else:
    print("(no membership table, or K != 3: cross-check skipped)")

# ------------------------------------------------- groups and mixed clusters
auth = orf[orf["authenticated"]].copy()
auth["undamaged"] = auth["CT5_1"].notna() & (auth["CT5_1"] <= args.undamaged)
auth["group"] = np.where(auth["undamaged"], "undamaged", "other")
n_und = int(auth["undamaged"].sum())
n_oth = len(auth) - n_und
n_oth_nan = int(auth["CT5_1"].isna().sum())
check("undamaged / other authenticated ORFs",
      n_und == PAPER["undamaged"] and n_oth == PAPER["others"],
      "{:,} undamaged ({}) / {:,} other, of which {:,} without CT5_1 (paper {:,} / {:,})".format(
          n_und, pct(n_und, len(auth)), n_oth, n_oth_nan, PAPER["undamaged"], PAPER["others"]))

cl = (auth.groupby(["bam_base", "cluster"])
      .agg(cluster_max15=("cluster_max15", "first"), n_members=("orf_id", "size"),
           n_undamaged=("undamaged", "sum"), center_dist_max=("center_dist_stored", "max"))
      .reset_index())
cl["share_undamaged"] = cl["n_undamaged"] / cl["n_members"]
cl["mixed"] = cl["share_undamaged"] > args.mixed_share
mixed_keys = set(zip(cl.loc[cl["mixed"], "bam_base"], cl.loc[cl["mixed"], "cluster"]))
auth["mixed_cluster"] = [(b, c) in mixed_keys for b, c in zip(auth["bam_base"], auth["cluster"])]
n_mixed = len(mixed_keys)
mx = cl[cl["mixed"]]
check("mixed clusters (passing, > {:.0%} of members undamaged)".format(args.mixed_share),
      n_mixed == PAPER["mixed"],
      "{} clusters, {:,} ORFs, {:,} undamaged; representative max C->T {:.3f}-{:.3f} (paper {})".format(
          n_mixed, int(mx["n_members"].sum()), int(mx["n_undamaged"].sum()),
          mx["cluster_max15"].min() if n_mixed else float("nan"),
          mx["cluster_max15"].max() if n_mixed else float("nan"), PAPER["mixed"]))
nxt = cl.loc[~cl["mixed"], "share_undamaged"].max()
print("Highest undamaged share among the other passing clusters: {:.1%}".format(nxt))


# ------------------------------------------------- statistics
def q(x, f):
    return float(np.quantile(x, f)) if len(x) else np.nan


def auc(a, b, lower):
    """P(random a < random b) + 0.5 ties if lower, else P(a > b) + 0.5 ties."""
    if len(a) == 0 or len(b) == 0:
        return np.nan
    u = mannwhitneyu(a, b, alternative="two-sided", method="asymptotic").statistic  # U of a: P(a > b) + ties/2
    s = u / (len(a) * len(b))
    return 1.0 - s if lower else s


scopes = [("all authenticated", np.ones(len(auth), bool)),
          ("mixed clusters", auth["mixed_cluster"].values),
          ("other passing clusters", ~auth["mixed_cluster"].values)]
summ = []
for sname, smask in scopes:
    sub = auth[smask]
    und_p = sub.loc[sub["undamaged"], "p_assigned"].values
    oth_p = sub.loc[~sub["undamaged"], "p_assigned"].values
    und_d = sub.loc[sub["undamaged"], "dist_norm"].values
    oth_d = sub.loc[~sub["undamaged"], "dist_norm"].values
    auc_p = auc(und_p, oth_p, lower=True)
    auc_d = auc(und_d, oth_d, lower=False)
    for gname, p, d in (("undamaged", und_p, und_d), ("other", oth_p, oth_d)):
        r = {"scope": sname, "group": gname, "n": len(p),
             "p_median": q(p, .5), "p_q1": q(p, .25), "p_q3": q(p, .75)}
        r["p_iqr"] = r["p_q3"] - r["p_q1"]
        r["p_mean"] = float(np.mean(p)) if len(p) else np.nan
        for c in args.prob_cuts:
            k = int((p < c).sum())
            r["n_p_lt_%g" % c] = k
            r["share_p_lt_%g" % c] = k / len(p) if len(p) else np.nan
        r.update({"d_median": q(d, .5), "d_q1": q(d, .25), "d_q3": q(d, .75)})
        r["d_iqr"] = r["d_q3"] - r["d_q1"]
        r["d_mean"] = float(np.mean(d)) if len(d) else np.nan
        for c in args.dist_cuts:
            k = int((d > c).sum())
            r["n_d_gt_%g" % c] = k
            r["share_d_gt_%g" % c] = k / len(d) if len(d) else np.nan
        r["auc_undamaged_lower_p"] = auc_p
        r["auc_undamaged_larger_d"] = auc_d
        summ.append(r)
summ = pd.DataFrame(summ)

cut = []
for c in args.prob_cuts:
    for sname, smask in scopes:
        sub = auth[smask]
        rem = sub["p_assigned"] < c
        ru = int((rem & sub["undamaged"]).sum())
        ro = int((rem & ~sub["undamaged"]).sum())
        nu = int(sub["undamaged"].sum())
        no = len(sub) - nu
        kept = len(sub) - ru - ro
        cut.append({"p_cutoff": c, "scope": sname, "n_authenticated": len(sub),
                    "n_undamaged": nu, "removed_undamaged": ru,
                    "share_of_undamaged_removed": ru / nu if nu else np.nan,
                    "n_other": no, "removed_other": ro,
                    "share_of_other_removed": ro / no if no else np.nan,
                    "removed_total": ru + ro,
                    "undamaged_share_of_removed": ru / (ru + ro) if ru + ro else np.nan,
                    "kept": kept, "undamaged_kept": nu - ru,
                    "undamaged_share_before": nu / len(sub) if len(sub) else np.nan,
                    "undamaged_share_after": (nu - ru) / kept if kept else np.nan})
cut = pd.DataFrame(cut)

# per passing cluster
def grp_stats(g):
    u, o = g[g["undamaged"]], g[~g["undamaged"]]
    out = {}
    for lab, s in (("undamaged", u), ("other", o)):
        out["p_median_" + lab] = s["p_assigned"].median() if len(s) else np.nan
        out["share_p_lt_0.95_" + lab] = (s["p_assigned"] < 0.95).mean() if len(s) else np.nan
        out["d_median_" + lab] = s["dist_norm"].median() if len(s) else np.nan
        out["share_d_gt_0.5_" + lab] = (s["dist_norm"] > 0.5).mean() if len(s) else np.nan
    return pd.Series(out)


per = auth.groupby(["bam_base", "cluster"])[["undamaged", "p_assigned", "dist_norm"]].apply(grp_stats).reset_index()
cl = cl.merge(per, on=["bam_base", "cluster"]).sort_values(["mixed", "share_undamaged"], ascending=[False, False])

# ------------------------------------------------- write
def w(df, fn, **kw):
    p = os.path.join(args.outdir, fn)
    df.to_csv(p, sep="\t", index=False, float_format="%.6g", **kw)
    return p


w(summ, "membership_check_summary.tsv")
w(cut, "membership_check_cutoffs.tsv")
w(cl, "membership_check_clusters.tsv")
if not args.no_orf_table:
    cols = ["bam_base", "orf_id", "cluster", "cluster_max15", "mixed_cluster", "n_mapped", "CT5_1", "group",
            "p_assigned"] + ["p%d" % (i + 1) for i in range(K)] + ["n_tied_max", "center_dist_stored", "dist_norm"]
    w(auth[cols], "membership_check_orfs.tsv.gz", compression={"method": "gzip", "mtime": 0})
w(pd.DataFrame(checks), "membership_check_checks.tsv")


def f3(v):
    return "{:.3f}".format(v)


def fp(k, n):
    return "{:,} ({:.1f}%)".format(k, 100.0 * k / n) if n else "n/a"


md = ["# Do AdDeam's membership probabilities flag the undamaged ORFs?", "",
      "Generated by `membership_check.py` (clustering: `{}`, suffix `{}`).".format(args.clusters, args.suffix),
      "Authenticated ORFs: {:,}; undamaged on their own reads (CT5_1 <= {:g}): {:,} ({}); other: {:,}.".format(
          len(auth), args.undamaged, n_und, pct(n_und, len(auth)), n_oth),
      "Probability = AdDeam's probability of the assigned cluster; distance = ClusterCenterDist / the largest "
      "ClusterCenterDist in that cluster (0-1).",
      "Mixed clusters: passing clusters with more than {:.0%} of their ORFs undamaged ({} clusters, {:,} ORFs).".format(
          args.mixed_share, n_mixed, int(auth["mixed_cluster"].sum())),
      "AUC: probability that a random undamaged ORF has a lower probability (or a larger distance) than a "
      "random other ORF; 0.5 = no difference.", "",
      "## (a, b) Probability of the assigned cluster", "",
      "| Scope | Group | n | Median (Q1-Q3) | IQR | " + " | ".join("< %g" % c for c in args.prob_cuts) + " | AUC |",
      "|---|---|---|---|---|" + "---|" * len(args.prob_cuts) + "---|"]
for _, r in summ.iterrows():
    md.append("| {} | {} | {:,} | {} ({}-{}) | {} | {} | {} |".format(
        r["scope"], r["group"], r["n"], f3(r["p_median"]), f3(r["p_q1"]), f3(r["p_q3"]), f3(r["p_iqr"]),
        " | ".join(fp(int(r["n_p_lt_%g" % c]), r["n"]) for c in args.prob_cuts),
        f3(r["auc_undamaged_lower_p"]) if r["group"] == "undamaged" else ""))
md += ["", "## (a, b) Normalized distance to the cluster center", "",
       "| Scope | Group | n | Median (Q1-Q3) | IQR | " + " | ".join("> %g" % c for c in args.dist_cuts) + " | AUC |",
       "|---|---|---|---|---|" + "---|" * len(args.dist_cuts) + "---|"]
for _, r in summ.iterrows():
    md.append("| {} | {} | {:,} | {} ({}-{}) | {} | {} | {} |".format(
        r["scope"], r["group"], r["n"], f3(r["d_median"]), f3(r["d_q1"]), f3(r["d_q3"]), f3(r["d_iqr"]),
        " | ".join(fp(int(r["n_d_gt_%g" % c]), r["n"]) for c in args.dist_cuts),
        f3(r["auc_undamaged_larger_d"]) if r["group"] == "undamaged" else ""))
md += ["", "## (c) Removing ORFs with probability below a cut-off", "",
       "| Cut-off | Scope | Undamaged removed | Other (damaged) removed | Undamaged share of removed | "
       "Undamaged share before -> after |",
       "|---|---|---|---|---|---|"]
for _, r in cut.iterrows():
    md.append("| {:g} | {} | {:,} of {:,} ({:.1f}%) | {:,} of {:,} ({:.1f}%) | {} | {:.1f}% -> {:.1f}% |".format(
        r["p_cutoff"], r["scope"], r["removed_undamaged"], r["n_undamaged"], 100 * r["share_of_undamaged_removed"],
        r["removed_other"], r["n_other"], 100 * r["share_of_other_removed"],
        "{:.1f}%".format(100 * r["undamaged_share_of_removed"]) if r["removed_total"] else "n/a",
        100 * r["undamaged_share_before"], 100 * r["undamaged_share_after"]))
md += ["", "## The mixed clusters", "",
       "| bam_base | Cluster | Representative max C->T (pos 1-5) | ORFs | Undamaged | Median p (undamaged / other) "
       "| Median distance (undamaged / other) |", "|---|---|---|---|---|---|---|"]
for _, r in cl[cl["mixed"]].sort_values("cluster_max15").iterrows():
    md.append("| {} | {} | {:.3f} | {:,} | {:,} ({:.1f}%) | {} / {} | {} / {} |".format(
        r["bam_base"], r["cluster"], r["cluster_max15"], r["n_members"], r["n_undamaged"],
        100 * r["share_undamaged"], f3(r["p_median_undamaged"]), f3(r["p_median_other"]),
        f3(r["d_median_undamaged"]), f3(r["d_median_other"])))
md += ["", "## Self-checks", "", "| Result | Check | Detail |", "|---|---|---|"]
md += ["| {} | {} | {} |".format(c["result"], c["check"], c["detail"]) for c in checks]
md.append("")
with open(os.path.join(args.outdir, "membership_check.md"), "w") as fh:
    fh.write("\n".join(md))

print("\n" + "\n".join(md))
n_fail = sum(c["result"] == "FAIL" for c in checks)
print("\n{} self-check(s) failed".format(n_fail) if n_fail else "\nAll self-checks passed.")
print("Wrote membership_check_{{summary,cutoffs,clusters,checks}}.tsv, membership_check.md{} in {}".format(
    "" if args.no_orf_table else ", membership_check_orfs.tsv.gz", os.path.abspath(args.outdir)))
sys.exit(1 if n_fail else 0)
