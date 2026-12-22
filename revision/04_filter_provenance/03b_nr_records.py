#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# A4b: unchanged copy of A4 scripts/03b_nr_records.py, run with OUTDIR = SCRATCHDIR on the accessions missing from A4.
"""
A4 step 3b (NEW code, GBE revision, Dec 2026). Called by 03_nr_lookup.sh.
For every accession in SCRATCHDIR/accessions_for_nr.txt: MMseqs2 id, verbatim nr_h header record of the
Feb-2025 nr snapshot ($ANCPROT_NR_DB/nr_h, seek by nr_h.index offset), NCBI taxid (nr_mapping) and
lineage from the taxonomy dump downloaded with the same DB (tmp/18120486438565023585/taxonomy/*.dmp, 2025-02-18).

Output: OUTDIR/nr_feb2025_records.tsv
  accession, mmseqs_id, taxid, superkingdom, phylum, class, order, family, genus, species, n_deflines,
  nr_h_title (header record; merged-defline separator \\x01 written as ' ||| '; nothing else changed)
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import sys, collections

S, O = sys.argv[1], sys.argv[2]
DB = paths.NR_DB
TAX = paths.NR_TAXDUMP
RANKS = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]

accs = [l.strip() for l in open(f"{S}/accessions_for_nr.txt") if l.strip()]
acc2id = collections.defaultdict(set)
for l in open(f"{S}/nr_acc2id.tsv"):
    i, a = l.rstrip("\n").split("\t")
    acc2id[a].add(int(i))
missing = [a for a in accs if a not in acc2id]
multi = [a for a in accs if len(acc2id.get(a, ())) > 1]
print(f"accessions requested {len(accs)}; found in nr.lookup {len(accs) - len(missing)}; missing {len(missing)}; "
      f"with >1 id {len(multi)}")
idx = {}
for l in open(f"{S}/nr_h_index_hits.tsv"):
    i, off, ln = l.rstrip("\n").split("\t")
    idx[int(i)] = (int(off), int(ln))
tax = {}
for l in open(f"{S}/nr_mapping_hits.tsv"):
    i, t = l.rstrip("\n").split("\t")
    tax[int(i)] = int(t)

# taxonomy
merged = {}
for l in open(f"{TAX}/merged.dmp"):
    p = l.split("\t|\t")
    merged[int(p[0])] = int(p[1].split("\t")[0])
parent, rank = {}, {}
for l in open(f"{TAX}/nodes.dmp"):
    p = l.split("\t|\t", 3)
    t = int(p[0]); parent[t] = int(p[1]); rank[t] = p[2]
need = set()
lineage = {}
for i, t in tax.items():
    t = merged.get(t, t)
    lin = []
    seen = set()
    while t in parent and t not in seen:
        seen.add(t)
        lin.append(t)
        if t == 1:
            break
        t = parent[t]
    lineage[i] = lin
    need.update(lin)
names = {}
for l in open(f"{TAX}/names.dmp"):
    p = l.split("\t|\t")
    t = int(p[0])
    if t in need and p[3].startswith("scientific name"):
        names[t] = p[1]

n_ok = n_bad = n_tab = 0
with open(f"{DB}/nr_h", "rb") as h, open(f"{O}/nr_feb2025_records.tsv", "w") as fo:
    fo.write("accession\tmmseqs_id\ttaxid\t" + "\t".join(RANKS) + "\tn_deflines\tnr_h_title\n")
    for a in sorted(accs, key=lambda x: min(acc2id.get(x, {10**12}))):
        if a not in acc2id:
            fo.write(f"{a}\tNA\tNA\t" + "\t".join(["NA"] * len(RANKS)) + "\tNA\tNA\n")
            continue
        i = min(acc2id[a])
        off, ln = idx[i]
        h.seek(off)
        rec = h.read(ln).rstrip(b"\x00").rstrip(b"\n").decode("utf-8", "replace")
        if rec.split(" ", 1)[0] == a:
            n_ok += 1
        else:
            n_bad += 1
        if "\t" in rec:
            n_tab += 1
            rec = rec.replace("\t", " ")
        t = tax.get(i)
        byrank = {}
        for x in lineage.get(i, []):
            if rank.get(x) in RANKS and rank[x] not in byrank:
                byrank[rank[x]] = names.get(x, str(x))
        fo.write(f"{a}\t{i}\t{t if t is not None else 'NA'}\t" + "\t".join(byrank.get(r, "NA") for r in RANKS) +
                 f"\t{rec.count(chr(1)) + 1}\t{rec.replace(chr(1), ' ||| ')}\n")
print(f"nr_h header first token == accession: {n_ok}; mismatches: {n_bad}; headers with TAB replaced: {n_tab}")
print(f"ids with taxid: {len(tax)} / {len(idx)}; taxids not in nodes.dmp after merged.dmp: "
      f"{sum(1 for i in tax if not lineage.get(i))}")
