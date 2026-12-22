#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""threshold_check.py for an AdDeam clustering folder: what changes if the cluster damage
threshold is raised from 0.05 (0.075, 0.10, 0.15)?

Read-only; standard library only. Run on the server, next to damage_661.tsv:
    python3 threshold_check_rerun.py                       # the new-settings rerun
    python3 threshold_check_rerun.py --clusters $R/addeam-orf-clustering --suffix _clustersMin100
                                                           # the paper clustering (self-check:
                                                           # must give the 14 Dec output)

Reads only the cluster reports and the representative profiles (GMM/k3/), not the per-ORF
profiles, so it is much faster than compare_addeam_runs.py.

Criterion as in the paper: a cluster passes if its representative C->T
(cluster_<c>_weighted_profile_5p.prof) exceeds the threshold at any of the first five 5'
positions; every ORF assigned to it (highest probability) is authenticated.

Own damage per ORF (CT5_1, CT5_1to5_max) comes from the ORF table, i.e. from the per-ORF
profiles of the paper analysis; for the 661 from damage_661.tsv (positions 1-5).
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import argparse
import csv
import glob
import gzip
import os
import re
import statistics
import sys
from collections import Counter, defaultdict

RES = paths.RESULTS
THRESHOLDS = [0.05, 0.075, 0.10, 0.15]

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--clusters", default=RES + "/addeam-orf-clustering-rerun",
                help="folder with <list><suffix>/GMM/k3/ (default: the new-settings rerun)")
ap.add_argument("--suffix", default="_clusters", help="_clusters (reruns) or _clustersMin100 (paper)")
ap.add_argument("--lists", default=RES + "/addeam-orf-clustering-rerun/lists",
                help="folder with the <list>.txt BAM lists (names and BAM file names)")
ap.add_argument("--orf-table", default=paths.WORK + "/01_perorf_damage/orf_table_kapk.tsv.gz")
ap.add_argument("--set661", default="damage_661.tsv")
ap.add_argument("--k", type=int, default=3)
ap.add_argument("--out", default=None, help="per-sequence TSV of the 661 (default: threshold_check_661_<folder>.tsv)")
args = ap.parse_args()
K = args.k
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


# ---------------------------------------------------------------- ORF table
print("Reading the ORF table ...", file=sys.stderr)
table = {}
table_bases = set()
has_max15 = None
with gzip.open(args.orf_table, "rt") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    has_max15 = "CT5_1to5_max" in rd.fieldnames
    for row in rd:
        table_bases.add(row["bam_base"])
        table[(row["bam_base"], row["orf_id"])] = (
            fnum(row["CT5_1"]), fnum(row["CT5_1to5_max"]) if has_max15 else None,
            truthy(row["ancient_own_config"]) if truthy(row["in_k3_report"]) else None)


def table_base_for(fb):
    best = None
    for b in table_bases:
        if (fb == b or fb.startswith(b + ".")) and (best is None or len(b) > len(best)):
            best = b
    return best


# ---------------------------------------------------------------- clusterings
clusters = {}   # (bam_base, c) -> max C->T pos 1-5
orfs = []       # (bam_base, orf_id, cluster key, n_mapped)
n_lists = n_missing = 0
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
    rep = os.path.join(kdir, "cluster_report_k%d.tsv" % K)
    if not os.path.isfile(rep):
        n_missing += 1
        continue
    with open(rep) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        ccols = [c for c in rd.fieldnames if re.fullmatch(r"Cluster\d+", c)]
        for c in range(1, len(ccols) + 1):
            p = os.path.join(kdir, "cluster_%d_weighted_profile_5p.prof" % c)
            if os.path.isfile(p):
                clusters[(tbase, c)] = max(ct_column(p))
        for row in rd:
            probs = [float(row[c]) for c in ccols]
            a = max(range(len(probs)), key=lambda i: probs[i]) + 1
            m = re.match(r"^(.*)_n(\d+)$", row["SampleName"])
            stem, n = (m.group(1), int(m.group(2))) if m else (row["SampleName"], None)
            orf = stem
            for fb in fbs:
                if stem.startswith(fb + "_"):
                    orf = stem[len(fb) + 1:]
                    break
            orfs.append((tbase, orf, (tbase, a), n))

print("== {}  ({} paper lists, {} without a cluster report)".format(args.clusters, n_lists, n_missing))
print("== Clusters: {} representatives".format(len(clusters)))
for t in THRESHOLDS:
    print("  threshold {:>5}: {} of {} clusters pass".format(t, sum(v > t for v in clusters.values()), len(clusters)))


def auth(o, t):
    v = clusters.get(o[2])
    return v is not None and v > t


# self-check against the paper's flags (meaningful for the paper clustering only)
ok = bad = nf = 0
for o in orfs:
    t = table.get((o[0], o[1]))
    if t is None or t[2] is None:
        nf += 1
    elif t[2] == auth(o, 0.05):
        ok += 1
    else:
        bad += 1
print("\n== ORFs: {:,} clustered (paper: 993,281)".format(len(orfs)))
print("Agreement with the paper's authentication at 0.05: {:,} agree, {:,} differ, {:,} not in the paper's "
      "clustering ({})".format(ok, bad, nf, "paper clustering: must be 0 differ" if args.suffix == "_clustersMin100"
                               else "rerun: differences are expected"))


def own(o):
    return table.get((o[0], o[1]), (None, None, None))


print("\n{:>9} {:>10} {:>30} {:>17} {:>34}".format(
    "threshold", "auth ORFs", "own CT5_1 <= 0.05 (paper 8.4%)", "median own CT5_1",
    "per-ORF rule at same t: -rem / +add"))
for t in THRESHOLDS:
    a = [o for o in orfs if auth(o, t)]
    c1 = [own(o)[0] for o in a]
    und = sum(1 for v in c1 if v is not None and v <= 0.05)
    vals = [v for v in c1 if v is not None]
    med = statistics.median(vals) if vals else float("nan")
    if has_max15:
        rem = sum(1 for o in a if own(o)[1] is not None and own(o)[1] <= t)
        add = sum(1 for o in orfs if not auth(o, t) and own(o)[1] is not None and own(o)[1] > t)
        ra = "{:>16,} / {:,}".format(rem, add)
    else:
        ra = "n/a (no CT5_1to5_max)"
    print("{:>9} {:>10,} {:>21,} ({:>6}) {:>17.3f} {:>34}".format(t, len(a), und, pct(und, len(a)), med, ra))

print("\n== Passing clusters with max C->T (pos 1-5) <= 0.15 (drop at 0.10 if <= 0.10)")
members = defaultdict(list)
for o in orfs:
    members[o[2]].append(o)
print("{:<75} {:>3} {:>6} {:>8} {:>22}".format("bam_base", "cl", "max", "members", "own CT5_1<=0.05"))
for k in sorted((k for k, v in clusters.items() if 0.05 < v <= 0.15), key=lambda k: clusters[k]):
    m = members.get(k, [])
    und = sum(1 for o in m if own(o)[0] is not None and own(o)[0] <= 0.05)
    print("{:<75} {:>3} {:>6.3f} {:>8,} {:>12,} ({})".format(k[0], k[1], clusters[k], len(m), und, pct(und, len(m))))

# ---------------------------------------------------------------- the 661
ASM = {"safe": "carpedeam.configSafe", "unsafe": "carpedeam.configUnsafe", "megahit": "megahit.config0"}
if not os.path.isfile(args.set661):
    print("\n(no {}: the 661 are skipped)".format(args.set661))
    sys.exit(0)
by_key = {(o[0], o[1]): o for o in orfs}
out = []
with open(args.set661) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        asm = r["assembler"].strip().lower()
        asm = "unsafe" if "unsafe" in asm else "safe" if "safe" in asm else "megahit" if "mega" in asm else asm
        key = ("%s.raw-derep.mapping.%s" % (r["run"], ASM.get(asm, asm)), r["orf_id"])
        o = by_key.get(key)
        ownv = [fnum(r.get("CT5_%d" % i)) for i in range(1, 6)]
        ownv = [v for v in ownv if v is not None]
        out.append({"run": r["run"], "assembler": asm, "orf_id": r["orf_id"], "n_reads": r.get("n_reads", ""),
                    "clustered": o is not None,
                    "cluster_max15": clusters.get(o[2]) if o else None,
                    "own_max15": max(ownv) if ownv else (own(o)[1] if o else None)})
print("\n== The 661: {} clustered here, {} not".format(sum(r["clustered"] for r in out),
                                                     sum(not r["clustered"] for r in out)))
print("{:>9} {:>22} {:>22} {:>22}".format("threshold", "kept: cluster rule", "kept: own damage", "kept: both"))
for t in THRESHOLDS:
    kc = sum(1 for r in out if r["cluster_max15"] is not None and r["cluster_max15"] > t)
    ko = sum(1 for r in out if r["own_max15"] is not None and r["own_max15"] > t)
    kb = sum(1 for r in out if r["cluster_max15"] is not None and r["cluster_max15"] > t
             and r["own_max15"] is not None and r["own_max15"] > t)
    print("{:>9} {:>14} of {:<5} {:>14} of {:<5} {:>14} of {:<5}".format(t, kc, len(out), ko, len(out), kb, len(out)))
lost = Counter((r["run"], r["assembler"], "%.3f" % r["cluster_max15"]) for r in out
               if r["cluster_max15"] is not None and r["cluster_max15"] <= 0.10)
print("\nLost at a 0.10 cluster threshold, by run, assembler and cluster representative:")
for (run, asm, v), n in sorted(lost.items(), key=lambda x: -x[1]):
    print("  {:<40} {:<8} {}  {}".format(run, asm, v, n))
if not lost:
    print("  none")

fn = args.out or "threshold_check_661_%s.tsv" % os.path.basename(os.path.normpath(args.clusters))
with open(fn, "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(out[0].keys()))
    w.writeheader()
    w.writerows(out)
print("\nWrote {} ({} rows)".format(fn, len(out)))
