#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# A4b: unchanged copy of A4 scripts/03c_taxonomy_fallback.py, run on SCRATCHDIR/nr_feb2025_records.tsv (missing accessions only).
"""
A4 step 3c (NEW code, GBE revision, Dec 2026). Adds a taxonomy fallback to OUTDIR/nr_feb2025_records.tsv.
600 of the 7,180 accessions have no entry in the Feb-2025 nr_mapping (mostly MAG proteins titled
'[Euryarchaeota archaeon]', '[Methanophagales archaeon]', ...). For these, the organism name of the first defline
(text in the final [...]) is looked up in names.dmp of the same taxonomy dump (any name class); if all taxids with
that name share the rank value, the lineage is taken from nodes.dmp ('title_organism_names.dmp').
If the name is not found, a keyword rule is applied and marked INFERRED: organism contains 'archaeon'/'archaea' ->
Archaea; 'bacterium' -> Bacteria ('title_keyword_INFERRED'). Otherwise NA.
Rows that have a taxid keep it ('nr_mapping'). The file is rewritten with one extra column 'taxonomy_source'.
Run once, directly after 03b (the script refuses to run on a file that already has 'taxonomy_source').
Usage: python3 -I 03c_taxonomy_fallback.py OUTDIR
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import csv, re, sys, collections

O = sys.argv[1]
TAX = paths.NR_TAXDUMP
RANKS = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]
fn = f"{O}/nr_feb2025_records.tsv"
rows = list(csv.DictReader(open(fn), delimiter="\t", quoting=csv.QUOTE_NONE))
if "taxonomy_source" in rows[0]:
    sys.exit("taxonomy fallback already applied; re-run 03_nr_lookup.sh first")
cols = list(rows[0].keys())


def organism(title):
    first = title.split(" ||| ")[0]
    m = re.search(r"\[([^\]]*)\]\s*$", first)
    return m.group(1).strip() if m else ""


need = {organism(r["nr_h_title"]) for r in rows if r["taxid"] == "NA"}
need.discard("")
name2tax = collections.defaultdict(set)
with open(f"{TAX}/names.dmp") as fh:
    for l in fh:
        p = l.split("\t|\t")
        if p[1] in need:
            name2tax[p[1]].add(int(p[0]))
merged = {}
for l in open(f"{TAX}/merged.dmp"):
    p = l.split("\t|\t")
    merged[int(p[0])] = int(p[1].split("\t")[0])
parent, rank = {}, {}
names_needed = set()
for l in open(f"{TAX}/nodes.dmp"):
    p = l.split("\t|\t", 3)
    t = int(p[0]); parent[t] = int(p[1]); rank[t] = p[2]


def lineage(t):
    t = merged.get(t, t)
    out = []
    seen = set()
    while t in parent and t not in seen:
        seen.add(t); out.append(t)
        if t == 1:
            break
        t = parent[t]
    return out


lin_cache = {}
for org, ts in name2tax.items():
    for t in ts:
        lin_cache[t] = lineage(t)
        names_needed.update(lin_cache[t])
sci = {}
with open(f"{TAX}/names.dmp") as fh:
    for l in fh:
        p = l.split("\t|\t")
        t = int(p[0])
        if t in names_needed and p[3].startswith("scientific name"):
            sci[t] = p[1]
src = collections.Counter()
for r in rows:
    if r["taxid"] != "NA":
        r["taxonomy_source"] = "nr_mapping"
        src["nr_mapping"] += 1
        continue
    org = organism(r["nr_h_title"])
    ts = name2tax.get(org, set())
    resolved = None
    if ts:
        cand = []
        for t in ts:
            by = {}
            for x in lin_cache[t]:
                if rank.get(x) in RANKS and rank[x] not in by:
                    by[rank[x]] = sci.get(x, str(x))
            cand.append((t, by))
        sks = {c[1].get("superkingdom", "NA") for c in cand}
        if len(sks) == 1 and "NA" not in sks:
            t, by = sorted(cand)[0] if len(cand) == 1 else (",".join(str(c[0]) for c in sorted(cand)), {"superkingdom": sks.pop()})
            resolved = (str(t), by, "title_organism_names.dmp")
    if resolved is None:
        low = org.lower()
        if "archaeon" in low or "archaea" in low:
            resolved = ("NA", {"superkingdom": "Archaea"}, "title_keyword_INFERRED")
        elif "bacterium" in low:
            resolved = ("NA", {"superkingdom": "Bacteria"}, "title_keyword_INFERRED")
    if resolved is None:
        r["taxonomy_source"] = "NA"
        src["NA"] += 1
        continue
    t, by, s = resolved
    r["taxid"] = t
    for k in RANKS:
        r[k] = by.get(k, "NA")
    r["taxonomy_source"] = s
    src[s] += 1
with open(fn, "w") as fo:
    w = cols[:3] + RANKS + ["taxonomy_source"] + [c for c in cols if c not in cols[:3] + RANKS]
    fo.write("\t".join(w) + "\n")
    for r in rows:
        fo.write("\t".join(r[c] for c in w) + "\n")
print("taxonomy_source counts:", dict(src))
