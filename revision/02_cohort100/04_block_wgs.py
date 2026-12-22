#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Map the MCJ763xxxx-MCJ764xxxx nr targets (Polar Fox Lagoon submission, PRJNA821074) to their WGS project
(DBSOURCE of the GenPept record) via NCBI E-utilities efetch, to see how many hits fall on the PFL68 MAG (JALHVE).
Usage: 04_block_wgs.py <A1b dir> <scratch dir>"""
import sys, re, time, urllib.request, urllib.parse
import pandas as pd
D, S = sys.argv[1], sys.argv[2]
g = pd.read_csv(D + "/orf_groups.tsv.gz", sep="\t")
acc = sorted(set(g.top_target[g.top_target.str.match(r"MCJ76[34]\d{4}\.\d")]))
print("accessions", len(acc), flush=True)
rows = []
for i in range(0, len(acc), 150):
    ids = ",".join(acc[i:i + 150])
    q = urllib.parse.urlencode({"db": "protein", "id": ids, "rettype": "gp", "retmode": "text", "tool": "seqlookup"})
    for attempt in range(4):
        try:
            txt = urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi", q.encode(), timeout=120).read().decode()
            break
        except Exception as e:
            print("retry", i, e, flush=True); time.sleep(5)
    open(S + "/gp_%04d.txt" % i, "w").write(txt)
    for rec in txt.split("\n//"):
        m1 = re.search(r"^VERSION\s+(\S+)", rec, re.M); m2 = re.search(r"^DBSOURCE\s+accession (\S+)", rec, re.M)
        m3 = re.search(r'/isolate="([^"]+)"', rec)
        if m1:
            rows.append({"accession": m1.group(1), "wgs_contig": m2.group(1) if m2 else "",
                         "wgs_project": m2.group(1)[:6] if m2 else "", "isolate": m3.group(1) if m3 else ""})
    time.sleep(1.0)
t = pd.DataFrame(rows); t.to_csv(D + "/block_accession_wgs.tsv", sep="\t", index=False)
print("records", len(t), "missing", len(set(acc) - set(t.accession)))
print(t.groupby(["wgs_project", "isolate"]).size().sort_values(ascending=False).head(15).to_string())
