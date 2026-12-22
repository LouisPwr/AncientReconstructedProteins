#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
"""Steps 2 (check), 3 (attach) and 4: join membership, 25-position per-ORF profiles, query-centric nr
top hits and the published Fig. 2B values into one row per (bam_base, orf_id). Also computes the
posterior-weighted 25-position cluster curves and checks them against the stored 5-position files.

Inputs
  OUT/membership_kapk.tsv.gz, OUT/cluster_stored_k3.tsv           (build_membership.py)
  SCR/prof25/<bam_base>.prof25.tsv.gz                              (run_b2p_one.sh -> collapse_b2p.py)
  SCR/nrtop/<bam_base>.nrtop.tsv                                   (run_nr_stream.sh -> nr_tophit.awk)
  (optional args: build_orf_table.py [PROF25_DIR] [NRTOP_DIR]; the archived copies are OUT/profiles25 and
   OUT/nr_tophits/*.nrtop.tsv.gz)
  P/.../merged/groupedAncientOnly/besthits/KapK_merged_besthits.tsv (published Fig. 2B input)
  recon_damage/fig2b_besthits_id_collision.tsv
  P/.../addeam-orf-clustering/<bam_base>.sorted_profiles/<bam_base>.sorted_<orf>_n<N>_{5p,3p}.prof
      (March 2025 5-position per-ORF profiles; read only for the random check sample)
Outputs
  OUT/orf_table_kapk.tsv.gz             one row per KapK ORF (1,931,752)
  OUT/cluster_profiles_25pos.tsv        one row per (bam_base, cluster) (345)
  OUT/checks/prof25_vs_march_sample.tsv per-ORF result of the positions 1-5 check
  OUT/logs/step4_checks.txt
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import glob
import os
import sys

import numpy as np
import pandas as pd

P = paths.PROJECT
ADD = P + "/data/results/addeam-orf-clustering"
OUT = paths.WORK + "/01_perorf_damage"
SCR = paths.TMP + "/a1"
RECON = paths.FIRST_VERSION + "/recon_damage"
PROF25_DIR = sys.argv[1] if len(sys.argv) > 1 else SCR + "/prof25"
NRTOP_DIR = sys.argv[2] if len(sys.argv) > 2 else SCR + "/nrtop"
TYPES = ["A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "G>A", "G>C", "G>T", "T>A", "T>C", "T>G"]
L = 25
SEED = 20261204
ASM_INV = {"megahit": "megahit.config0", "configSafe": "carpedeam.configSafe",
           "configUnsafe": "carpedeam.configUnsafe"}
os.makedirs(OUT + "/checks", exist_ok=True)
checks = []


def chk(name, ok, detail=""):
    checks.append("%s\t%s\t%s" % ("PASS" if ok else "FAIL", name, detail))
    print(checks[-1], flush=True)


mem = pd.read_csv(OUT + "/membership_kapk.tsv.gz", sep="\t")
clu_st = pd.read_csv(OUT + "/cluster_stored_k3.tsv", sep="\t")
bams = [l.split("\t")[0] for l in open(OUT + "/bam_bases_115_by_mapped.tsv").read().splitlines()]

# ---- random check sample: 2,000 ORFs with N>=100 + 500 with N<100 (March-profiled)
rng = np.random.RandomState(SEED)
prof = mem[mem.has_profile_march]
s1 = prof[prof.in_k3_report].sample(n=2000, random_state=rng)
s2 = prof[~prof.in_k3_report].sample(n=500, random_state=rng)
samp = pd.concat([s1, s2]).drop_duplicates(["bam_base", "orf_id"])
samp_keys = {}
for r in samp.itertuples():
    samp_keys.setdefault(r.bam_base, {})[r.orf_id] = int(r.n_march)


def read_march(b, orf, n, end):
    f = "%s/%s.sorted_profiles/%s.sorted_%s_n%d_%s.prof" % (ADD, b, b, orf, n, end)
    return pd.read_csv(f, sep="\t").values.astype(float)  # 5 x 12


wide_parts, clu_rows, chk_rows = [], [], []
stats = []
for b in bams:
    f = "%s/%s.prof25.tsv.gz" % (PROF25_DIR, b)
    d = pd.read_csv(f, sep="\t")
    assert (d.bam_base == b).all()
    assert set(d.pos.unique()) == set(range(1, L + 1)), b
    # keep ORFs with both ends (bam2prof writes the pair or nothing)
    both = d.groupby("orf_id").end.nunique()
    assert (both == 2).all(), b
    d5 = d[d.end == "5p"].sort_values(["orf_id", "pos"])
    d3 = d[d.end == "3p"].sort_values(["orf_id", "pos"])
    orfs = d5.orf_id.values[::L]
    assert (d3.orf_id.values[::L] == orfs).all()
    a5 = d5[TYPES].values.reshape(len(orfs), L, 12)
    a3 = d3[TYPES].values.reshape(len(orfs), L, 12)
    n25 = d5.n.values[::L]
    ct = TYPES.index("C>T"); ga = TYPES.index("G>A"); ag = TYPES.index("A>G"); tc = TYPES.index("T>C")
    w = pd.DataFrame({"bam_base": b, "orf_id": orfs, "n_prof25": n25})
    for i in range(L):
        w["CT5_%d" % (i + 1)] = a5[:, i, ct]
    for i in range(L):
        w["GA3_%d" % (i + 1)] = a3[:, i, ga]
    w["bg_CT5_6_25"] = a5[:, 5:, ct].mean(axis=1)
    w["bg_GA3_6_25"] = a3[:, 5:, ga].mean(axis=1)
    w["bg_AG_TC_5p_6_25"] = (a5[:, 5:, ag].mean(axis=1) + a5[:, 5:, tc].mean(axis=1)) / 2
    w["bg_GA5_6_25"] = a5[:, 5:, ga].mean(axis=1)   # G>A on the 5' side (not damage-related in ds libs)
    w["CT5_1_excess"] = w["CT5_1"] - w["bg_CT5_6_25"]
    w["GA3_1_excess"] = w["GA3_1"] - w["bg_GA3_6_25"]
    w["max_any_5p_1to5"] = a5[:, :5, :].max(axis=(1, 2))   # any of 12 types > 0.05 at 5' pos 1-5 (noise indicator)
    w["CT5_1to5_max"] = a5[:, :5, ct].max(axis=1)  # per-ORF analogue of the published 5% rule (stored weighted 5p
    #                                                profiles carry only C>T, so the cluster rule = max C>T 5' pos 1-5 > 0.05)
    w["profile_source"] = "bam2prof_len25"
    # report ORFs (N >= 100) without a 25-position profile (bam2prof writes nothing when any ratio
    # over the 25 positions is NaN): take positions 1-5 from the March 2025 files
    rep_b = mem[(mem.bam_base == b) & mem.in_k3_report]
    miss = rep_b[~rep_b.orf_id.isin(set(orfs))]
    fill = []
    for r in miss.itertuples():
        m5 = read_march(b, r.orf_id, int(r.n_march), "5p"); m3 = read_march(b, r.orf_id, int(r.n_march), "3p")
        row = {"bam_base": b, "orf_id": r.orf_id, "profile_source": "march_len5"}
        for i in range(5):
            row["CT5_%d" % (i + 1)] = m5[i, ct]
            row["GA3_%d" % (i + 1)] = m3[i, ga]
        row["max_any_5p_1to5"] = m5.max()
        row["CT5_1to5_max"] = m5[:, ct].max()
        fill.append(row)
    if fill:
        w = pd.concat([w, pd.DataFrame(fill)], ignore_index=True, sort=False)
    wide_parts.append(w)

    # ---- check positions 1-5 against March 5-position files for the sampled ORFs
    idx = {o: k for k, o in enumerate(orfs)}
    for orf, n in samp_keys.get(b, {}).items():
        row = {"bam_base": b, "orf_id": orf, "n_march": n, "in_prof25": orf in idx}
        if orf in idx:
            k = idx[orf]
            m5 = read_march(b, orf, n, "5p"); m3 = read_march(b, orf, n, "3p")
            row["n_prof25"] = int(n25[k])
            row["maxabs_5p"] = float(np.abs(m5 - a5[k, :5, :]).max())
            row["maxabs_3p"] = float(np.abs(m3 - a3[k, :5, :]).max())
            row["exact_equal"] = bool((m5 == a5[k, :5, :]).all() and (m3 == a3[k, :5, :]).all())
            row["CT5_1_march"] = m5[0, ct]; row["CT5_1_new"] = a5[k, 0, ct]
            row["GA3_1_march"] = m3[0, ga]; row["GA3_1_new"] = a3[k, 0, ga]
        chk_rows.append(row)

    # ---- posterior-weighted cluster curves (k3, clustersMin100 posteriors, report ORFs only)
    mb = mem[(mem.bam_base == b) & mem.in_k3_report][["orf_id", "p1", "p2", "p3", "k3_best"]]
    j = mb.merge(w, on="orf_id", how="left")
    assert j.CT5_1.notna().all(), b  # every report ORF has positions 1-5
    have = (j.profile_source == "bam2prof_len25").values
    X = j[["CT5_%d" % (i + 1) for i in range(L)] + ["GA3_%d" % (i + 1) for i in range(L)]].values
    for c in (1, 2, 3):
        p = j["p%d" % c].values
        row = {"bam_base": b, "cluster": c,
               "n_members_argmax": int((j.k3_best == c).sum()),
               "n_members_argmax_with_prof25": int(((j.k3_best == c) & have).sum()),
               "n_report_orfs_missing_prof25": int((~have).sum()),
               "sum_posterior": float(p.sum()),
               "sum_posterior_missing_prof25": float(p[~have].sum())}
        # positions 1-5: all report ORFs; positions 6-25: ORFs with a 25-position profile
        ok = ~np.isnan(X)
        num = np.where(ok, X, 0.0).T @ p
        den = ok.T.astype(float) @ p
        cur = np.where(den > 0, num / np.where(den > 0, den, 1), np.nan)
        for i in range(L):
            row["CT5_%d" % (i + 1)] = cur[i]
        for i in range(L):
            row["GA3_%d" % (i + 1)] = cur[L + i]
        clu_rows.append(row)
    stats.append((b, len(orfs)))
    print("prof25", b, len(orfs), flush=True)

wide = pd.concat(wide_parts, ignore_index=True)
chk("prof25 covers 115 BAMs", len(stats) == 115)
chk("report ORFs without a 25-pos profile, filled from March 5-pos files (info)", True,
    str(int((wide.profile_source == "march_len5").sum())))
chk("no duplicate (bam_base, orf_id) in prof25", not wide.duplicated(["bam_base", "orf_id"]).any())

# ---- step 2 check summary
ck = pd.DataFrame(chk_rows)
ck.to_csv(OUT + "/checks/prof25_vs_march_sample.tsv", sep="\t", index=False)
ckp = ck[ck.in_prof25]
chk("check sample size >= 2,000 with a 25-pos profile", len(ckp) >= 2000,
    "sampled=%d with_prof25=%d (N>=100: %d)" % (len(ck), len(ckp), int((ckp.n_march >= 100).sum())))
chk("positions 1-5, all 12 types, 5p+3p: exactly equal to March files", bool(ckp.exact_equal.all()),
    "exact=%d/%d; max abs diff=%.3g" % (int(ckp.exact_equal.sum()), len(ckp),
                                       float(np.nanmax(ckp[["maxabs_5p", "maxabs_3p"]].values))))
chk("n in prof25 filename == March n for sampled ORFs", bool((ckp.n_prof25 == ckp.n_march).all()))
miss_s = ck[~ck.in_prof25]
chk("sampled March-profiled ORFs lacking a 25-pos profile (info)", True,
    "%d of %d (N>=100: %d)" % (len(miss_s), len(ck), int((miss_s.n_march >= 100).sum())))

# ---- cluster curves
clu = pd.DataFrame(clu_rows).merge(clu_st.drop(columns=["sum_posterior"]), on=["bam_base", "cluster", "n_members_argmax"], how="left",
                                   validate="1:1")
chk("cluster curve rows = 345 and all matched stored", len(clu) == 345 and clu.pass_stored.notna().all())
dif = []
for i in range(1, 6):
    dif.append(np.abs(clu["CT5_%d" % i].round(3) - clu["stored_CT5_%d" % i]))
    dif.append(np.abs(clu["GA3_%d" % i].round(3) - clu["stored_GA3_%d" % i]))
dif = np.vstack(dif).T
clu["match_stored_3dp"] = (dif < 1e-9).all(axis=1)
clu["maxabs_vs_stored_pos1to5"] = np.abs(np.vstack(
    [clu["CT5_%d" % i] - clu["stored_CT5_%d" % i] for i in range(1, 6)]
    + [clu["GA3_%d" % i] - clu["stored_GA3_%d" % i] for i in range(1, 6)]).T).max(axis=1)
chk("cluster curves pos 1-5 equal stored weighted profiles at 3 decimals",
    bool(clu.match_stored_3dp.all()),
    "%d/345 match; max abs diff (unrounded vs stored) %.4g; clusters with report ORFs lacking prof25: %d"
    % (int(clu.match_stored_3dp.sum()), clu.maxabs_vs_stored_pos1to5.max(),
       int((clu.n_report_orfs_missing_prof25 > 0).sum())))
clu["run"] = clu.bam_base.str.replace(r"\.raw-derep\.mapping\..*$", "", regex=True)
clu["asm_cfg"] = clu.bam_base.str.replace(r"^.*\.raw-derep\.mapping\.", "", regex=True)
ccols = (["bam_base", "run", "asm_cfg", "cluster", "pass_stored", "n_members_argmax",
          "n_members_argmax_with_prof25", "sum_posterior", "n_report_orfs_missing_prof25",
          "sum_posterior_missing_prof25"]
         + ["CT5_%d" % i for i in range(1, L + 1)] + ["GA3_%d" % i for i in range(1, L + 1)]
         + ["stored_CT5_%d" % i for i in range(1, 6)] + ["stored_GA3_%d" % i for i in range(1, 6)]
         + ["match_stored_3dp", "maxabs_vs_stored_pos1to5"])
clu[ccols].to_csv(OUT + "/cluster_profiles_25pos.tsv", sep="\t", index=False, float_format="%.6g")

# ---- nr query-centric top hits
NRCOLS = (["orf_id", "nr_n_hits", "nr_n_hits_aln100"]
          + ["top_" + c for c in ["target", "fident", "alnlen", "mismatch", "gapopen", "qstart", "qend",
                                  "tstart", "tend", "evalue", "bits", "qlen", "tlen", "qcov", "tcov"]]
          + ["top100_" + c for c in ["target", "fident", "alnlen", "evalue", "bits", "qcov", "tcov", "rank"]]
          + ["besti100_" + c for c in ["target", "fident", "alnlen", "evalue", "bits", "qcov", "tcov", "rank"]]
          + ["nr_n_rows_higher_bits_than_top", "nr_n_evalue_inversions"])
nparts = []
for b in bams:
    fn = "%s/%s.nrtop.tsv" % (NRTOP_DIR, b)
    if not os.path.exists(fn):
        fn += ".gz"
    x = pd.read_csv(fn, sep="\t", header=None, names=NRCOLS,
                    na_values=["NA"], keep_default_na=False, dtype={"top_target": str})
    x.insert(0, "bam_base", b)
    nparts.append(x)
nr = pd.concat(nparts, ignore_index=True)
chk("nr: one row per (bam_base, query)", not nr.duplicated(["bam_base", "orf_id"]).any(), str(len(nr)))
chk("nr: zero E-value inversions and zero rows with bits > top row",
    int(nr.nr_n_evalue_inversions.sum()) == 0 and int(nr.nr_n_rows_higher_bits_than_top.sum()) == 0)
nst = pd.read_csv(OUT + "/logs/nr_stream_stats.tsv", sep="\t", header=None,
                  names=["bam_base", "rows", "queries", "reentries", "inv", "hb", "sec"])
chk("nr: 115 files streamed, no query re-entries (blocks contiguous)",
    len(nst) == 115 and int(nst.reentries.sum()) == 0 and int(nst.queries.sum()) == len(nr),
    "rows=%d queries=%d" % (int(nst.rows.sum()), int(nst.queries.sum())))
chk("nr: sum of n_hits == total rows streamed", int(nr.nr_n_hits.sum()) == int(nst.rows.sum()))
k_mem = set(zip(mem.bam_base, mem.orf_id))
orph = sum(1 for k in zip(nr.bam_base, nr.orf_id) if k not in k_mem)
chk("nr: every query is an ORF of the BAM (no orphans)", orph == 0, "orphans=%d" % orph)

# ---- published Fig. 2B values
bh = pd.read_csv(P + "/data/results/assembly-prokka-mmseqs-nr/merged/groupedAncientOnly/besthits/"
                 "KapK_merged_besthits.tsv", sep="\t", dtype={"target": str})
chk("Fig 2B table rows = 204,052", len(bh) == 204052, str(len(bh)))
bh["run"] = bh["query"].str.replace(r"_(mh|carpe)_\d+_\d+$", "", regex=True)
bh["bam_base"] = bh.run + ".raw-derep.mapping." + bh.assembler.map(ASM_INV)
chk("Fig 2B (query, assembler) unique", not bh.duplicated(["query", "assembler"]).any())
bh = bh.rename(columns={"query": "orf_id"})
bsel = bh[["bam_base", "orf_id", "target", "fident", "alnlen", "evalue", "bits", "qcov", "tcov"]].copy()
bsel.columns = ["bam_base", "orf_id"] + ["fig2b_" + c for c in ["target", "fident", "alnlen", "evalue",
                                                                  "bits", "qcov", "tcov"]]
bsel["in_fig2b"] = True
miss_b = sum(1 for k in zip(bsel.bam_base, bsel.orf_id) if k not in k_mem)
chk("all Fig 2B rows map to a BAM ORF on (bam_base, orf_id)", miss_b == 0, "missing=%d" % miss_b)
col = pd.read_csv(RECON + "/fig2b_besthits_id_collision.tsv", sep="\t")
col["bam_base"] = (col.orf_id.str.replace(r"_(mh|carpe)_\d+_\d+$", "", regex=True)
                   + ".raw-derep.mapping." + col.assembler.map(ASM_INV))
k_col = set(zip(col.bam_base, col.orf_id))
bsel["fig2b_id_collision_row_recon"] = [k in k_col for k in zip(bsel.bam_base, bsel.orf_id)]

# ---- join everything
t = mem.merge(wide, on=["bam_base", "orf_id"], how="left", validate="1:1", indicator="_w")
chk("every profile row (25-pos + March fill-ins) is a BAM ORF", int((t._w == "both").sum()) == len(wide),
    "%d of %d" % (int((t._w == "both").sum()), len(wide)))
t["has_profile25"] = (t._w == "both") & (t.profile_source == "bam2prof_len25")
t["has_pos1to5"] = t._w == "both"
t = t.drop(columns="_w")
t = t.merge(nr, on=["bam_base", "orf_id"], how="left", validate="1:1")
t["nr_n_hits"] = t.nr_n_hits.fillna(0).astype(int)
t["nr_n_hits_aln100"] = t.nr_n_hits_aln100.fillna(0).astype(int)
t["nr_any_hit"] = t.nr_n_hits > 0
t = t.merge(bsel, on=["bam_base", "orf_id"], how="left", validate="1:1")
t["in_fig2b"] = t.in_fig2b.fillna(False).astype(bool)
t["fig2b_id_collision_row_recon"] = t.fig2b_id_collision_row_recon.fillna(False).astype(bool)
t["fig2b_id_collision_row"] = t.in_fig2b & ~t.ancient_own_config
chk("Fig 2B id-collision rows (recomputed: in Fig 2B but not own-config ancient) = 47,191 = recon list",
    int(t.fig2b_id_collision_row.sum()) == 47191
    and bool((t.fig2b_id_collision_row == t.fig2b_id_collision_row_recon).all()),
    str(int(t.fig2b_id_collision_row.sum())))
chk("Fig 2B rows are all config-blind ancient", bool(t[t.in_fig2b].in_published_ancient_configblind.all()))
chk("n in prof25 filename == idxstats mapped", bool((t[t.has_profile25].n_prof25 == t[t.has_profile25].n_idx).all()))
chk("every N>=100 report ORF has positions 1-5", bool(t[t.in_k3_report].has_pos1to5.all()))
t = t.drop(columns=["fig2b_id_collision_row_recon"])
t["N_ge_100"] = t.n_idx >= 100
for c in ["n_march", "k3_best", "n_prof25", "top_alnlen", "top_mismatch", "top_gapopen", "top_qstart",
          "top_qend", "top_tstart", "top_tend", "top_qlen", "top_tlen", "top100_alnlen", "top100_rank",
          "besti100_alnlen", "besti100_rank", "nr_n_rows_higher_bits_than_top", "nr_n_evalue_inversions",
          "fig2b_alnlen"]:
    t[c] = t[c].astype("Int64")
t.to_csv(OUT + "/orf_table_kapk.tsv.gz", sep="\t", index=False, compression="gzip", float_format="%.6g")
with open(OUT + "/logs/step4_checks.txt", "w") as fh:
    fh.write("\n".join(checks) + "\n")
print("done", len(t), t.shape)
