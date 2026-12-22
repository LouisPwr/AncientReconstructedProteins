#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Compare the AdDeam rerun (rerun_addeam.sh) with the original ORF clustering.

Read-only; standard library only. Run on the server, e.g.
    python3 compare_addeam_runs.py                       # defaults below
    python3 compare_addeam_runs.py --new <rerun folder> --lists A B   # only some lists
    python3 compare_addeam_runs.py --profiles            # also compare the per-ORF profiles
    python3 compare_addeam_runs.py --old-rerun <rerun A> --new <rerun B>   # two reruns

For each list (one per <name>.txt in NEW/lists) it compares
  - ORFs clustered (rows of GMM/k<K>/cluster_report_k<K>.tsv), old vs new;
  - ORFs authenticated: ORFs whose assigned cluster (highest probability) has a representative
    C->T above THRESHOLD at any of the first five 5' positions (the paper's rule; the
    representative is AdDeam's cluster_<c>_weighted_profile_5p.prof);
  - whether the cluster report and the representative profiles are byte-identical (expected
    when the rerun used the original setup, WRAP_ARGS= CLUSTER_ALL=1, and gives the same
    profiles);
  - with --profiles: whether each ORF's 5p/3p profile has the same numbers (nan == -nan).

Then, over the lists of the paper (those whose BAM is in the ORF table), it gives the totals,
the share of authenticated ORFs that are undamaged on their own reads (own C->T at position 1
<= 0.05, from the ORF table, i.e. the paper's 8.4%), and what happens to the 661 selected
sequences (--set661, e.g. damage_661.tsv).

Self-check: the old clustering, read the same way, must reproduce the ORF table's
ancient_own_config for every clustered ORF (the paper: 993,281 clustered, 568,158
authenticated). If it does not, the script says so and the comparison must not be trusted.

--old-rerun DIR: compare two reruns instead (e.g. the original-setup rerun as "old" and the
new-settings rerun as "new", both with the same AdDeam version, to see the effect of the
settings alone). The old clustering is read from DIR/<list>_clusters, the self-check is
skipped, and the 661 get their status in both runs.

Writes (in --outdir, default .):
  compare_per_list.tsv     one row per list
  compare_changed_orfs.tsv every ORF whose status changed (authenticated / not authenticated /
                           not clustered), with its own damage and read count
  compare_661.tsv          the 661 with their old and new status
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import argparse
import csv
import glob
import gzip
import math
import os
import re
import statistics
import sys
from collections import Counter, defaultdict

RES = paths.RESULTS

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--old", default=RES + "/addeam-orf-clustering", help="original output folder")
ap.add_argument("--new", default=RES + "/addeam-orf-clustering-rerun", help="rerun output folder (DIR_B)")
ap.add_argument("--old-clusters-suffix", default="_clustersMin100")
ap.add_argument("--new-clusters-suffix", default="_clusters")
ap.add_argument("--old-profiles-suffix", default="_profiles",
                help="only used with --profiles (old per-ORF profiles: OLD/<name><suffix>)")
ap.add_argument("--orf-table", default=paths.WORK + "/01_perorf_damage/orf_table_kapk.tsv.gz")
ap.add_argument("--set661", default="damage_661.tsv",
                help="TSV with run, assembler (safe/unsafe/megahit) and orf_id of the 661")
ap.add_argument("--k", type=int, default=3)
ap.add_argument("--threshold", type=float, default=0.05)
ap.add_argument("--lists", nargs="*", help="only these list names (without .txt)")
ap.add_argument("--profiles", action="store_true", help="also compare every per-ORF profile (slow)")
ap.add_argument("--outdir", default=".")
ap.add_argument("--old-rerun", metavar="DIR",
                help="old = this rerun folder (clusters in <list>_clusters), not the paper run; "
                     "skips the self-check")
args = ap.parse_args()
if args.old_rerun:
    args.old = args.old_rerun
    args.old_clusters_suffix = "_clusters"

K, T = args.k, args.threshold
csv.field_size_limit(10**9)


def truthy(x):
    return str(x).strip().lower() in ("true", "1", "yes")


def fnum(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def pct(a, b):
    return "{:.1f}%".format(100.0 * a / b) if b else "n/a"


def read_bytes(p):
    try:
        with open(p, "rb") as fh:
            return fh.read()
    except OSError:
        return None


def ct_column(path, nrows=5):
    """C>T values of the first nrows rows of a .prof file (header with 'C>T')."""
    with open(path) as fh:
        rows = [ln.split() for ln in fh if ln.strip()]
    head = rows[0]
    j = head.index("C>T") if "C>T" in head else 5
    return [float(r[j]) for r in rows[1:1 + nrows]]


def read_clustering(cdir):
    """cluster report + representative max C->T (pos 1-5) per cluster, or None if missing.

    Returns dict with: samples {name: (assigned 1-based, prob of assigned, dist)},
    rep {c: max15}, report_bytes, rep_bytes."""
    kdir = os.path.join(cdir, "GMM", "k%d" % K)
    rep_path = os.path.join(kdir, "cluster_report_k%d.tsv" % K)
    if not os.path.isfile(rep_path):
        return None
    samples = {}
    with open(rep_path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        ccols = [c for c in rd.fieldnames if re.fullmatch(r"Cluster\d+", c)]
        for row in rd:
            probs = [float(row[c]) for c in ccols]
            a = max(range(len(probs)), key=lambda i: probs[i])  # first maximum, like np.argmax
            samples[row["SampleName"]] = (a + 1, probs[a], fnum(row.get("ClusterCenterDist")))
    rep, rep_bytes = {}, b""
    for c in range(1, len(ccols) + 1):
        p = os.path.join(kdir, "cluster_%d_weighted_profile_5p.prof" % c)
        if os.path.isfile(p):
            rep[c] = max(ct_column(p))
            rep_bytes += read_bytes(p) or b""
    return {"samples": samples, "rep": rep, "ncl": len(ccols),
            "report_bytes": read_bytes(rep_path), "rep_bytes": rep_bytes}


def authenticated(cl):
    if cl is None:
        return set()
    return {s for s, (a, _, _) in cl["samples"].items() if cl["rep"].get(a, 0) > T}


def strip_n(sample):
    m = re.match(r"^(.*)_n(\d+)$", sample)
    return (m.group(1), int(m.group(2))) if m else (sample, None)


def prof_numbers(path):
    """All tokens of a .prof file, numbers as floats; nan and -nan count as equal."""
    out = []
    with open(path) as fh:
        for tok in fh.read().split():
            if tok.lower() in ("nan", "-nan"):
                out.append("nan")
            else:
                try:
                    out.append(float(tok))
                except ValueError:
                    out.append(tok)
    return out


# ------------------------------------------------------------------ lists
list_files = sorted(glob.glob(os.path.join(args.new, "lists", "*.txt")))
if not list_files:
    sys.exit("No lists in %s/lists (is --new the rerun's DIR_B?)" % args.new)
names = [os.path.basename(f)[:-4] for f in list_files]
if args.lists:
    missing = set(args.lists) - set(names)
    if missing:
        sys.exit("Not in %s/lists: %s" % (args.new, ", ".join(sorted(missing))))
    names = [n for n in names if n in set(args.lists)]


def bam_file_bases(name):
    out = []
    with open(os.path.join(args.new, "lists", name + ".txt")) as fh:
        for ln in fh:
            ln = ln.strip()
            if ln:
                b = os.path.basename(ln)
                out.append(b[:b.rfind(".")] if "." in b else b)
    return out


# ------------------------------------------------------------------ ORF table
print("Reading the ORF table ...", file=sys.stderr)
table = {}  # (bam_base, orf_id) -> (own CT5_1, n_idx, ancient_own_config)
table_bases = set()
with gzip.open(args.orf_table, "rt") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        table_bases.add(row["bam_base"])
        table[(row["bam_base"], row["orf_id"])] = (
            fnum(row["CT5_1"]), fnum(row["n_idx"]),
            truthy(row["ancient_own_config"]) if truthy(row["in_k3_report"]) else None)


def table_base_for(file_base):
    """Longest ORF-table bam_base that the BAM file name starts with (None if not in paper)."""
    best = None
    for b in table_bases:
        if (file_base == b or file_base.startswith(b + ".")) and (best is None or len(b) > len(best)):
            best = b
    return best


def orf_key(sample, file_bases, tbase):
    """(bam_base, orf_id) of a profile / report sample name."""
    stem, _ = strip_n(sample)
    for fb in file_bases:
        if stem.startswith(fb + "_"):
            return (tbase, stem[len(fb) + 1:])
    return (tbase, stem)


def old_dir(name, suffix):
    """<old>/<name><suffix>, or the one folder <old>/<name>.<something><suffix> (the paper run's
    folders can carry e.g. '.sorted' after the list name). Exits if that is ambiguous."""
    exact = os.path.join(args.old, name + suffix)
    if os.path.isdir(exact):
        return exact
    hits = [d for d in glob.glob(os.path.join(glob.escape(args.old), glob.escape(name) + ".*" + suffix))
            if os.path.isdir(d)]
    if len(hits) > 1:
        sys.exit("More than one old folder for %s: %s" % (name, ", ".join(sorted(hits))))
    return hits[0] if hits else exact


# ------------------------------------------------------------------ per list
per_list, changed = [], []
status_new = {}   # (bam_base, orf_id) -> "auth" / "not_auth" / "not_clustered"
status_old = {}   # the same for the old clustering
newrep_of = {}    # (bam_base, orf_id) -> representative max of its new cluster
self_ok = self_bad = self_missing = 0
tot = Counter()
prof_tot = Counter()

for name in names:
    fbs = bam_file_bases(name)
    tbase = None
    for fb in fbs:
        tbase = tbase or table_base_for(fb)
    in_paper = tbase is not None
    old = read_clustering(old_dir(name, args.old_clusters_suffix))
    new = read_clustering(os.path.join(args.new, name + args.new_clusters_suffix))
    newprof = os.path.join(args.new, name + "_profiles")
    n_conv = len(glob.glob(os.path.join(newprof, "*_5p.prof")))
    n_nconv = len(glob.glob(os.path.join(newprof + "_notConverged", "*_5p.prof")))
    a_old, a_new = authenticated(old), authenticated(new)
    s_old = set(old["samples"]) if old else set()
    s_new = set(new["samples"]) if new else set()
    row = {
        "list": name, "bam_base": tbase or "", "in_paper": in_paper,
        "old_found": old is not None, "new_found": new is not None,
        "new_converged": n_conv, "new_not_converged": n_nconv,
        "old_clustered": len(s_old), "new_clustered": len(s_new),
        "clustered_both": len(s_old & s_new),
        "old_auth": len(a_old), "new_auth": len(a_new), "auth_both": len(a_old & a_new),
        "auth_lost": len(a_old - a_new), "auth_gained": len(a_new - a_old),
        "old_cluster_max15": ",".join("%.3f" % v for v in sorted(old["rep"].values())) if old else "",
        "new_cluster_max15": ",".join("%.3f" % v for v in sorted(new["rep"].values())) if new else "",
        "report_identical": bool(old and new and old["report_bytes"] == new["report_bytes"]),
        "rep_profiles_identical": bool(old and new and old["rep_bytes"] and old["rep_bytes"] == new["rep_bytes"]),
    }

    # --profiles: same numbers in every per-ORF profile?
    if args.profiles:
        oldprof = old_dir(name, args.old_profiles_suffix)
        old_dirs = (oldprof, oldprof + "_notConverged") if args.old_rerun else (oldprof,)
        old_files = {os.path.basename(p): p for d in old_dirs for p in glob.glob(os.path.join(d, "*.prof"))}
        new_files = {os.path.basename(p): p for d in (newprof, newprof + "_notConverged")
                     for p in glob.glob(os.path.join(d, "*.prof"))}
        same = diff = 0
        for f in old_files.keys() & new_files.keys():
            if prof_numbers(old_files[f]) == prof_numbers(new_files[f]):
                same += 1
            else:
                diff += 1
        row.update({"prof_old_files": len(old_files), "prof_new_files": len(new_files),
                    "prof_same": same, "prof_different": diff,
                    "prof_only_old": len(old_files.keys() - new_files.keys()),
                    "prof_only_new": len(new_files.keys() - old_files.keys())})
        for k in ("prof_old_files", "prof_new_files", "prof_same", "prof_different",
                  "prof_only_old", "prof_only_new"):
            prof_tot[k] += row[k]
        if not old_files:
            print("  no old profiles in %s (set --old-profiles-suffix)" % oldprof, file=sys.stderr)
    per_list.append(row)

    if not in_paper:
        continue
    for k in ("old_clustered", "new_clustered", "clustered_both", "old_auth", "new_auth",
              "auth_both", "auth_lost", "auth_gained", "new_converged", "new_not_converged"):
        tot[k] += row[k]
    tot["lists"] += 1
    tot["lists_old_missing"] += old is None
    tot["lists_new_missing"] += new is None
    tot["report_identical"] += row["report_identical"]

    # self-check of the old clustering against the ORF table (paper run only)
    for s in (s_old if not args.old_rerun else ()):
        key = orf_key(s, fbs, tbase)
        t = table.get(key)
        if t is None or t[2] is None:
            self_missing += 1
        elif t[2] == (s in a_old):
            self_ok += 1
        else:
            self_bad += 1

    def st(s, cl, a):
        if cl is None or s not in cl["samples"]:
            return "not_clustered"
        return "auth" if s in a else "not_auth"

    by_key_old = {orf_key(s, fbs, tbase): s for s in s_old}
    by_key_new = {orf_key(s, fbs, tbase): s for s in s_new}
    for key in by_key_old:
        status_old[key] = st(by_key_old[key], old, a_old)
    for key in by_key_new:
        s = by_key_new[key]
        status_new[key] = st(s, new, a_new)
        newrep_of[key] = new["rep"].get(new["samples"][s][0])
    for key in set(by_key_old) | set(by_key_new):
        so = st(by_key_old[key], old, a_old) if key in by_key_old else "not_clustered"
        sn = status_new.get(key, "not_clustered")
        if so != sn:
            t = table.get(key, (None, None, None))
            n_new = strip_n(by_key_new[key])[1] if key in by_key_new else None
            n_old = strip_n(by_key_old[key])[1] if key in by_key_old else None
            changed.append({"list": name, "bam_base": key[0], "orf_id": key[1], "old": so, "new": sn,
                            "own_CT5_1": t[0], "n_mapped": n_new if n_new is not None else n_old})

# ------------------------------------------------------------------ write
os.makedirs(args.outdir, exist_ok=True)


def write(fn, rows):
    p = os.path.join(args.outdir, fn)
    with open(p, "w", newline="") as fh:
        if rows:
            w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    return p


write("compare_per_list.tsv", per_list)
write("compare_changed_orfs.tsv", changed)

# ------------------------------------------------------------------ report
print("== Lists: {} compared ({} in the paper's ORF table)".format(len(per_list), tot["lists"]))
print("   old clustering missing: {}   new clustering missing (FEW / FAIL / not run): {}".format(
    tot["lists_old_missing"], tot["lists_new_missing"]))
print("   cluster report byte-identical: {} of {}".format(tot["report_identical"], tot["lists"]))
if args.old_rerun:
    print("Old = rerun %s (not the paper run): self-check skipped; the 'paper' figures below are "
          "for orientation only." % args.old_rerun)
elif self_bad == 0 and self_ok > 0:
    print("Self-check: old clustering read here agrees with the ORF table for {:,} ORFs (ok){}".format(
        self_ok, "; {:,} not found in the table".format(self_missing) if self_missing else ""))
else:
    print("Self-check FAILED: {:,} agree, {:,} disagree, {:,} not found in the ORF table. "
          "Do not trust the numbers below.".format(self_ok, self_bad, self_missing))

print("\n== Paper lists, totals            old          new")
print("ORFs clustered            {:>12,} {:>12,}   (both: {:,}; paper 993,281)".format(
    tot["old_clustered"], tot["new_clustered"], tot["clustered_both"]))
print("ORFs authenticated        {:>12,} {:>12,}   (both: {:,}; paper 568,158)".format(
    tot["old_auth"], tot["new_auth"], tot["auth_both"]))
print("   lost: {:,}   gained: {:,}".format(tot["auth_lost"], tot["auth_gained"]))
print("New run: {:,} converged + {:,} not converged ORFs (profiles written)".format(
    tot["new_converged"], tot["new_not_converged"]))


def undamaged_share(status):
    a = [k for k, s in status.items() if s == "auth"]
    und = sum(1 for k in a if table.get(k, (None,))[0] is not None and table[k][0] <= 0.05)
    return und, len(a)


u, n = undamaged_share(status_new)
print("New authenticated ORFs undamaged on their own reads (own CT5_1 <= 0.05): {:,} of {:,} ({}; "
      "paper 8.4%)".format(u, n, pct(u, n)))

tr = Counter((c["old"], c["new"]) for c in changed)
print("\nStatus changes (old -> new):")
for (o, nw), c in sorted(tr.items(), key=lambda x: -x[1]):
    sub = [x for x in changed if x["old"] == o and x["new"] == nw]
    und = sum(1 for x in sub if x["own_CT5_1"] is not None and x["own_CT5_1"] <= 0.05)
    reads = [x["n_mapped"] for x in sub if x["n_mapped"] is not None]
    print("  {:>14} -> {:<14} {:>9,}   own CT5_1 <= 0.05: {:>7,}   median mapped reads: {}".format(
        o, nw, c, und, int(statistics.median(reads)) if reads else "n/a"))
if not changed:
    print("  none")

# ------------------------------------------------------------------ the 661
ASM = {"safe": "carpedeam.configSafe", "unsafe": "carpedeam.configUnsafe", "megahit": "megahit.config0"}
if os.path.isfile(args.set661):
    rows = []
    with open(args.set661) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            asm = r["assembler"].strip().lower()
            asm = "unsafe" if "unsafe" in asm else "safe" if "safe" in asm else "megahit" if "mega" in asm else asm
            key = ("%s.raw-derep.mapping.%s" % (r["run"], ASM.get(asm, asm)), r["orf_id"])
            t = table.get(key)
            rows.append({"run": r["run"], "assembler": asm, "orf_id": r["orf_id"],
                         "n_mapped": r.get("n_reads", ""),
                         "in_orf_table": t is not None,
                         "old_auth": (t[2] if t else None),
                         "old_run": status_old.get(key, "not_clustered"),
                         "new": status_new.get(key, "not_clustered"),
                         "new_cluster_max15": newrep_of.get(key)})
    write("compare_661.tsv", rows)
    c = Counter(r["new"] for r in rows)
    print("\n== The {} selected sequences ({}); {} found in the ORF table, {} authenticated in the "
          "paper (should be all)".format(len(rows), args.set661, sum(r["in_orf_table"] for r in rows),
                                         sum(1 for r in rows if r["old_auth"])))
    if args.old_rerun:
        co = Counter(r["old_run"] for r in rows)
        print("  old rerun: " + "   ".join("{} {}".format(s, co.get(s, 0))
                                          for s in ("auth", "not_auth", "not_clustered")))
        tr661 = Counter((r["old_run"], r["new"]) for r in rows if r["old_run"] != r["new"])
        print("  old rerun -> new: " + ("; ".join("{} -> {}: {}".format(o, n, k)
                                                   for (o, n), k in tr661.most_common()) or "no change"))
    for s in ("auth", "not_auth", "not_clustered"):
        print("  new: {:<14} {:>4}".format(s, c.get(s, 0)))
    lost = [r for r in rows if r["new"] != "auth"]
    if lost:
        reads = sorted(int(float(r["n_mapped"])) for r in lost if r["n_mapped"])
        print("  lost sequences, mapped reads: median {}, range {}-{}".format(
            int(statistics.median(reads)), reads[0], reads[-1]) if reads else "")
        byrun = Counter((r["run"], r["assembler"]) for r in lost)
        print("  lost by run and assembler (top 10):")
        for (run, asm), k in byrun.most_common(10):
            print("    {:<40} {:<8} {}".format(run, asm, k))
else:
    print("\n(no --set661 file {}: the 661 are skipped)".format(args.set661))

if args.profiles:
    print("\n== Per-ORF profiles: {prof_same:,} same, {prof_different:,} different numbers; "
          "{prof_only_old:,} only old, {prof_only_new:,} only new "
          "({prof_old_files:,} old / {prof_new_files:,} new files)".format(**prof_tot))
print("\nWrote compare_per_list.tsv, compare_changed_orfs.tsv{} in {}".format(
    ", compare_661.tsv" if os.path.isfile(args.set661) else "", os.path.abspath(args.outdir)))
