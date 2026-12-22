#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""
A4 step 6b (NEW code, GBE revision, Dec 2026). Called by 06_list_evidence.sh.
Input : GREP_OUT = output of  LC_ALL=C grep -a -i -e ethanogen -e methan $ANCPROT_NR_DB/nr_h
Output: OUTDIR/list_pattern_evidence.tsv  (section, list, item, n)
Tests:
  T1  the lines of GREP_OUT that contain 'ethanogen' (case-sensitive), concatenated, == methanogen_ids_nr.csv (bytes)
  T2  the lines that contain 'methanotroph' (case-sensitive), concatenated, == methanotroph_ids_nr.csv (bytes)
  i.e. the lists are exactly the output of `grep -a ethanogen nr_h` and `grep -a methanotroph nr_h`.
Also counts, over all nr_h records, what other patterns would have selected ('methan', 'methane', case variants).
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import re, sys, collections

grep_out, O = sys.argv[1], sys.argv[2]
P3 = paths.RESULTS
LISTS = {"methanogen": f"{P3}/pathwayIDs/methanogen_ids_nr.csv",
         "methanotroph": f"{P3}/pathwayIDs/methanotroph_ids_nr.csv"}
rows = []


def add(section, lst, item, n):
    rows.append((section, lst, item, n))
    print(f"{section}\t{lst}\t{item}\t{n}")


sel = {"methanogen": [], "methanotroph": []}
cnt = collections.Counter()
with open(grep_out, "rb") as fh:
    for line in fh:
        cnt["records containing 'ethanogen' or 'methan' (any case)"] += 1
        low = line.lower()
        if b"ethanogen" in line:
            sel["methanogen"].append(line)
        if b"methanotroph" in line:
            sel["methanotroph"].append(line)
        if b"methan" in low:
            cnt["records containing 'methan' (case-insensitive)"] += 1
        if b"methane" in low:
            cnt["records containing 'methane' (case-insensitive)"] += 1
        if b"methan" in line:
            cnt["records containing 'methan' (case-sensitive)"] += 1
        if b"ethanogen" in low and b"ethanogen" not in line:
            cnt["records containing 'ethanogen' only in another case (e.g. ETHANOGEN)"] += 1
        if b"methanotroph" in low and b"methanotroph" not in line:
            cnt["records containing 'methanotroph' only in another case (e.g. Methanotroph)"] += 1
        if b"ethanogen" in line and b"methanotroph" in line:
            cnt["records containing both 'ethanogen' and 'methanotroph'"] += 1
for k, v in cnt.items():
    add("nr_h_feb2025_scan", "all", k, v)

lines = {}
for lst, fn in LISTS.items():
    data = open(fn, "rb").read()
    mine = b"".join(sel[lst])
    add("reproduction", lst, f"grep -a {'ethanogen' if lst == 'methanogen' else 'methanotroph'} nr_h: records", len(sel[lst]))
    add("reproduction", lst, "list file records", data.count(b"\n"))
    add("reproduction", lst, "byte-identical to list file (1 = yes)", int(mine == data))
    lines[lst] = [l.replace(b"\x00", b"").rstrip(b"\n").decode("utf-8", "replace").lstrip() for l in data.split(b"\n") if l.strip(b"\x00")]

# content evidence on the lists themselves
METH = re.compile("methan", re.I)
for lst, L in lines.items():
    pat = "ethanogen" if lst == "methanogen" else "methanotroph"
    add("content", lst, "records", len(L))
    add("content", lst, f"records lacking '{pat}' (case-sensitive)", sum(1 for t in L if pat not in t))
    add("content", lst, "records lacking 'methanogen' (case-insensitive)", sum(1 for t in L if "methanogen" not in t.lower()))
    add("content", lst, "records lacking 'methan' (case-insensitive)", sum(1 for t in L if not METH.search(t)))
    add("content", lst, "records lacking 'methane' (case-insensitive)", sum(1 for t in L if "methane" not in t.lower()))
    add("content", lst, "records containing 'Clostridium'", sum(1 for t in L if "Clostridium" in t))
    words = collections.Counter()
    for t in L:
        for w in re.findall(r"[A-Za-z]*" + pat + r"[A-Za-z]*", t):
            words[w] += 1
    for w, n in words.most_common():
        add("words_containing_pattern(occurrences)", lst, w, n)
    # where the pattern sits (whole list; raw occurrences of the pattern, first defline split at the final [...])
    loc = collections.Counter()
    nonmeth_orgs = collections.Counter()
    for t in L:
        defl = t.split("\x01")
        first = defl[0]
        m = re.search(r"\[([^\]]*)\]\s*$", first)
        org = m.group(1) if m else ""
        prot = first[: m.start()] if m else first
        pin, oin = pat in prot, pat in org
        sec = any(pat in d for d in defl[1:])
        if pin and oin:
            loc["both protein and organism (first defline)"] += 1
        elif pin:
            loc["protein name only (first defline)"] += 1
        elif oin:
            loc["organism only (first defline)"] += 1
        elif sec:
            loc["only in a secondary merged defline"] += 1
        else:
            loc["not found (error)"] += 1
        if lst == "methanogen":
            mw = any(i > 0 and d[i - 1] in "mM" for d in defl for i in [mm.start() for mm in re.finditer(pat, d)])
            if not mw:
                loc["no methan-word occurrence (e.g. autoethanogenum only)"] += 1
                nonmeth_orgs[org.split(" ")[0] + " " + (org.split(" ")[1] if " " in org else "")] += 1
    for k, v in loc.items():
        add("pattern_location", lst, k, v)
    for k, v in nonmeth_orgs.most_common(15):
        add("nonmethan_records_first_defline_organism(top15)", lst, k, v)

with open(f"{O}/list_pattern_evidence.tsv", "w") as fo:
    fo.write("section\tlist\titem\tn\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")
