#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""
A1b step 3: annotate the accessions of the three ORF groups and write the summary tables.
Lookup method as in A4_filter_export (03b_nr_records.py / 03c_taxonomy_fallback.py):
  accession -> MMseqs2 id (SCRATCH/nr_acc2id.tsv from 02_nr_lookup.sh, grep -F -w -f over nr.lookup)
  id -> header record: binary search in nr_h.index (id, offset, length) and seek into nr_h
  id -> taxid: binary search in nr_mapping (id, taxid); missing taxid -> organism-name fallback (03c logic)
  taxid -> lineage: nodes.dmp / names.dmp / merged.dmp of the Feb-2025 taxonomy dump of the same nr download.
Outputs (OUT): accession_annotation.tsv, group_by_domain.tsv, group_by_kingdom.tsv, group_by_phylum_class.tsv,
  top_genera.tsv, top_targets.tsv, organelle_fraction.tsv, group_qcov_len.tsv
Usage: python3 -I 03_annotate_summarize.py OUT SCRATCH
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import collections, csv, gzip, os, re, statistics, sys

OUT, S = sys.argv[1], sys.argv[2]
DB = paths.NR_DB
TAX = paths.NR_TAXDUMP
RANKS = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus"]
GROUPS = ["P100", "F100", "Pbase"]
ORGANELLE_KW = ("chloroplast", "plastid", "mitochondri")


def bsearch(fn, key):
    """Binary search a file sorted by its first integer column; returns the parts of the matching line."""
    with open(fn, "rb") as f:
        lo, hi = 0, os.path.getsize(fn)
        while lo < hi:
            mid = (lo + hi) // 2
            f.seek(mid)
            if mid:
                f.readline()
            line = f.readline()
            if not line or int(line.split(b"\t", 1)[0]) >= key:
                hi = mid
            else:
                lo = mid + 1
        f.seek(lo)
        if lo:
            f.readline()
        for _ in range(3):
            parts = f.readline().rstrip(b"\n").split(b"\t")
            if parts and parts[0] and int(parts[0]) == key:
                return [p.decode() for p in parts]
    return None


# ---- taxonomy (loaded once, single process)
merged = {}
for l in open(f"{TAX}/merged.dmp"):
    p = l.split("\t|\t")
    merged[int(p[0])] = int(p[1].split("\t")[0])
parent, rank = {}, {}
for l in open(f"{TAX}/nodes.dmp"):
    p = l.split("\t|\t", 3)
    t = int(p[0])
    parent[t] = int(p[1])
    rank[t] = p[2]


def lineage(t):
    t = merged.get(t, t)
    out, seen = [], set()
    while t in parent and t not in seen:
        seen.add(t)
        out.append(t)
        if t == 1:
            break
        t = parent[t]
    return out


def ranks_of(t):
    by = {}
    for x in lineage(t):
        if rank.get(x) in RANKS and rank[x] not in by:
            by[rank[x]] = x
    return by


# ---- groups
groups = []
with gzip.open(f"{OUT}/orf_groups.tsv.gz", "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
        groups.append(r)
print("ORFs per group:", dict(collections.Counter(r["group"] for r in groups)))

# ---- accession -> id
acc2id = collections.defaultdict(set)
for l in open(f"{S}/nr_acc2id.tsv"):
    i, a = l.rstrip("\n").split("\t")
    acc2id[a].add(int(i))
accs = sorted({r["top_target"] for r in groups})
missing = [a for a in accs if a not in acc2id]
print(f"accessions {len(accs)}; found in nr.lookup {len(accs) - len(missing)}; missing {len(missing)}")

# ---- records (defline, taxid) per accession
taxid_of, title_of, src_of = {}, {}, {}
# id -> (offset, length) and id -> taxid: from the sequential filter passes in 02_nr_lookup.sh
idx, tax_hits = {}, {}
for l in open(f"{S}/nr_h_index_hits.tsv"):
    i, off, ln = l.rstrip("\n").split("\t")
    idx[int(i)] = (int(off), int(ln))
for l in open(f"{S}/nr_mapping_hits.tsv"):
    i, t = l.rstrip("\n").split("\t")
    tax_hits[int(i)] = int(t)
with open(f"{DB}/nr_h", "rb") as h:
    for a in accs:
        if a not in acc2id:
            continue
        i = min(acc2id[a])
        off, ln = idx[i]
        h.seek(off)
        rec = h.read(ln).rstrip(b"\x00").rstrip(b"\n").decode("utf-8", "replace")
        assert rec.split(" ", 1)[0] == a, (a, rec[:80])
        title_of[a] = rec.replace("\x01", " ||| ")
        taxid_of[a] = tax_hits.get(i)


def organism(title):
    first = title.split(" ||| ")[0]
    m = re.search(r"\[([^\]]*)\]\s*$", first)
    return m.group(1).strip() if m else ""


def protein_name(title):
    first = title.split(" ||| ")[0]
    first = re.sub(r"^\S+\s*", "", first, count=1)          # drop accession
    first = re.sub(r"\s*\[[^\]]*\]\s*$", "", first)        # drop organism
    return first.strip()


# taxid fallback by organism name (A4 03c logic): unique superkingdom among all taxids with that name
need = {organism(title_of[a]) for a in accs if a in title_of and taxid_of.get(a) is None}
need.discard("")
name2tax = collections.defaultdict(set)
for l in open(f"{TAX}/names.dmp"):
    p = l.split("\t|\t")
    if p[1] in need:
        name2tax[p[1]].add(int(p[0]))
fallback = {}
for org, ts in name2tax.items():
    sks = set()
    for t in ts:
        sks.add(ranks_of(t).get("superkingdom"))
    if len(sks) == 1 and None not in sks:
        fallback[org] = min(ts)

sci = {}
need_nodes = set()
for t in set(taxid_of.values()) | set(fallback.values()):
    if t is not None:
        need_nodes.update(lineage(t))
for l in open(f"{TAX}/names.dmp"):
    p = l.split("\t|\t")
    t = int(p[0])
    if t in need_nodes and p[3].startswith("scientific name"):
        sci[t] = p[1]


def annot(a):
    title = title_of.get(a)
    if title is None:
        return dict(accession=a, mmseqs_id="NA", taxid="NA", taxonomy_source="not_found", organism="NA",
                    protein_name="NA", defline="NA", organelle_kw=0, ranks={})
    org = organism(title)
    t = taxid_of.get(a)
    source = "nr_mapping"
    if t is None:
        if org in fallback:
            t, source = fallback[org], "name_fallback_names.dmp"
        elif "archaeon" in org.lower() or "archaea" in org.lower():
            t, source = None, "keyword_INFERRED_Archaea"
        elif "bacterium" in org.lower():
            t, source = None, "keyword_INFERRED_Bacteria"
        else:
            t, source = None, "NA"
    ranks = {}
    if t is not None:
        ranks = {k: sci.get(v, str(v)) for k, v in ranks_of(t).items()}
    elif source.startswith("keyword_INFERRED"):
        ranks = {"superkingdom": source.split("_")[-1].replace("INFERRED", "").strip("_")}
    low = title.lower()
    return dict(accession=a, mmseqs_id=min(acc2id[a]) if a in acc2id else "NA",
                taxid=t if t is not None else "NA", taxonomy_source=source, organism=org or "NA",
                protein_name=protein_name(title), defline=title,
                organelle_kw=int(any(k in low for k in ORGANELLE_KW)), ranks=ranks)


ann = {a: annot(a) for a in accs}


def rk(a, r):
    return ann[a]["ranks"].get(r, "NA") if a in ann else "NA"


def domain_of(a):
    if a not in ann or ann[a]["taxid"] == "NA" and ann[a]["taxonomy_source"] == "NA":
        return "unknown"
    s = rk(a, "superkingdom")
    if s in ("Bacteria", "Archaea", "Eukaryota", "Viruses"):
        return s
    return "unknown"


def euk_kingdom(a):
    if domain_of(a) != "Eukaryota":
        return None
    k = rk(a, "kingdom")
    return k if k in ("Viridiplantae", "Metazoa", "Fungi") else "other_Eukaryota"


def organelle(a):
    yp = a.startswith("YP_") and ann[a]["taxid"] != "NA" and euk_kingdom(a) in ("Viridiplantae", "Metazoa")
    kw = ann[a]["organelle_kw"] == 1
    return kw, yp, kw or yp


# ---- accession annotation table
with open(f"{OUT}/accession_annotation.tsv", "w") as fo:
    cols = ["accession", "mmseqs_id", "taxid", "taxonomy_source", "organism", "protein_name", "domain",
            "kingdom_euk", "phylum", "class", "order", "family", "genus", "organelle_kw", "defline"]
    fo.write("\t".join(cols) + "\n")
    for a in accs:
        d = ann[a]
        fo.write("\t".join(str(x) for x in [
            a, d["mmseqs_id"], d["taxid"], d["taxonomy_source"], d["organism"], d["protein_name"], domain_of(a),
            euk_kingdom(a) or "NA", rk(a, "phylum"), rk(a, "class"), rk(a, "order"), rk(a, "family"),
            rk(a, "genus"), d["organelle_kw"], d["defline"].replace("\t", " ")]) + "\n")

# ---- per-ORF rows
per = collections.defaultdict(list)
for r in groups:
    per[r["group"]].append(r)


def pct(n, d):
    return f"{100.0 * n / d:.2f}" if d else "NA"


DOMAINS = ["Bacteria", "Archaea", "Eukaryota", "Viruses", "unknown"]
KINGDOMS = ["Viridiplantae", "Metazoa", "Fungi", "other_Eukaryota"]
with open(f"{OUT}/group_by_domain.tsv", "w") as fo, open(f"{OUT}/group_by_kingdom.tsv", "w") as fk, \
        open(f"{OUT}/group_by_phylum_class.tsv", "w") as fp, open(f"{OUT}/top_genera.tsv", "w") as fg, \
        open(f"{OUT}/organelle_fraction.tsv", "w") as fz, open(f"{OUT}/group_qcov_len.tsv", "w") as fq:
    fo.write("group\tdomain\tn_orfs\tfrac_of_group_pct\n")
    fk.write("group\tcategory\tn_orfs\tfrac_of_group_pct\tfrac_of_eukaryota_pct\n")
    fp.write("group\trank_type\trank\tname\tn_orfs\tfrac_of_group_pct\n")
    fg.write("group\trank\tgenus\tn_orfs\tfrac_of_group_pct\n")
    fz.write("group\tn_orfs\tn_organelle_keyword\tfrac_keyword_pct\tn_YP_plant_or_animal\tfrac_YP_pct\t"
             "n_any_organelle\tfrac_any_pct\n")
    fq.write("group\tn_orfs\tmedian_top_qcov\tq1_top_qcov\tq3_top_qcov\tmedian_orf_len_nt\tq1_orf_len\tq3_orf_len\n")
    for g in GROUPS:
        rows = per[g]
        n = len(rows)
        dom = collections.Counter(domain_of(r["top_target"]) for r in rows)
        for d in DOMAINS:
            fo.write(f"{g}\t{d}\t{dom[d]}\t{pct(dom[d], n)}\n")
        ek = collections.Counter(euk_kingdom(r["top_target"]) for r in rows if domain_of(r["top_target"]) == "Eukaryota")
        n_euk = sum(ek.values())
        for k in KINGDOMS:
            fk.write(f"{g}\t{k}\t{ek[k]}\t{pct(ek[k], n)}\t{pct(ek[k], n_euk)}\n")
        for rt in ("phylum", "class"):
            c = collections.Counter(rk(r["top_target"], rt) for r in rows)
            c.pop("NA", None)
            for name, v in c.most_common(15):
                fp.write(f"{g}\t{rt}\t{rt}\t{name}\t{v}\t{pct(v, n)}\n")
        gc = collections.Counter(rk(r["top_target"], "genus") for r in rows)
        n_gen_na = gc.pop("NA", 0)
        for name, v in gc.most_common(20):
            fg.write(f"{g}\tgenus\t{name}\t{v}\t{pct(v, n)}\n")
        kw = yp = anyo = 0
        for r in rows:
            k1, y1, a1 = organelle(r["top_target"])
            kw += k1
            yp += y1
            anyo += a1
        fz.write(f"{g}\t{n}\t{kw}\t{pct(kw, n)}\t{yp}\t{pct(yp, n)}\t{anyo}\t{pct(anyo, n)}\n")
        qc = [float(r["top_qcov"]) for r in rows if r["top_qcov"] not in ("", "NA")]
        ln = [float(r["orf_len"]) for r in rows if r["orf_len"] not in ("", "NA")]
        qq = statistics.quantiles(qc, n=4)
        lq = statistics.quantiles(ln, n=4)
        fq.write(f"{g}\t{n}\t{statistics.median(qc):.4f}\t{qq[0]:.4f}\t{qq[2]:.4f}\t"
                 f"{statistics.median(ln):.1f}\t{lq[0]:.1f}\t{lq[2]:.1f}\n")

# ---- top targets (P100, F100, and Pbase for reference)
with open(f"{OUT}/top_targets.tsv", "w") as ft:
    ft.write("group\trank\taccession\tn_orfs\tprotein_name\torganism\ttaxid\tdomain\n")
    for g in GROUPS:
        c = collections.Counter(r["top_target"] for r in per[g])
        lim = 30 if g != "Pbase" else 30
        for i, (a, v) in enumerate(c.most_common(lim), 1):
            d = ann[a]
            ft.write(f"{g}\t{i}\t{a}\t{v}\t{d['protein_name']}\t{d['organism']}\t{d['taxid']}\t{domain_of(a)}\n")

# ---- console summary of key numbers
print("unresolved taxid (taxonomy_source NA):", sum(1 for a in accs if ann[a]["taxonomy_source"] == "NA"))
print("taxonomy_source counts:", dict(collections.Counter(ann[a]["taxonomy_source"] for a in accs)))
print("accessions not found in nr.lookup:", missing[:20], "..." if len(missing) > 20 else "")
print("done")
