#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""s19a: reference pLDDT of the best AFDB hits of the 17 newly folded sequences.

Notebook 08 took the all-atom mean B-factor of AF-<acc>-F1-model_v4.pdb downloaded to
P3/data/results/foldseek/pdbout/. The 17 new queries have 13 distinct first-row targets; 3 are already
there (used as is, all-atom mean). The other 10 are not, and on 2026-12-12 alphafold.ebi.ac.uk/files/ answered
HTTP 403 for every file (also for files that are in pdbout), and the v4 Google bucket also gave 403.
The AFDB API (alphafold.ebi.ac.uk/api/prediction/<acc>) still answers; it gives globalMetricValue,
the per-residue (CA) mean pLDDT of the current model (version 6, modelCreatedDate 2022-06-01, the same
prediction as v4). On two pdbout files it equals the CA mean (91.00 vs 91.00; 78.88 vs 78.85) and is
0.2-0.3 below the all-atom mean (91.27, 79.07). 7 of the 10 are in the API; 3 accessions (4 queries, 2 of them the methanotroph pair) are no longer
in AFDB (API 404) and get no reference pLDDT.
Output: afdb_pdbout_17/tplddt_17.tsv (one row per first-row target of the 17 queries).
Run: nice -n 19 python3 s19a_afdb_tplddt_17.py
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import json, os, time, urllib.request, urllib.error
import pandas as pd

B = paths.WORK + '/03_selection/'
PDBOUT = paths.RESULTS + '/foldseek/pdbout/'


def mean_bfactor(path, ca_only=False):
    s = 0.0; n = 0
    for l in open(path):
        if l.startswith('ATOM') and (not ca_only or l[12:16] == ' CA '):
            s += float(l[60:66]); n += 1
    return s / n


h = pd.read_csv(B + 'foldseek_663/search/new17_afdb.tsv', sep='\t', header=None)
first = h.groupby(0, sort=False).head(1)
rows = []
for t in sorted(set(first[1])):
    acc = t.split('-')[1]
    d = dict(target=t, accession=acc, n_queries=int((first[1] == t).sum()))
    fn = PDBOUT + t + '.pdb'
    if os.path.exists(fn):
        d.update(source='P3 pdbout (all-atom mean, as notebook 08)', tplddt=round(mean_bfactor(fn), 2),
                 tplddt_ca=round(mean_bfactor(fn, True), 2))
    else:
        try:
            with urllib.request.urlopen('https://alphafold.ebi.ac.uk/api/prediction/' + acc, timeout=60) as r:
                js = json.load(r)
        except urllib.error.HTTPError as e:
            js = None; d['api_http'] = e.code
        if js:
            e = js[0]
            d.update(source='AFDB API globalMetricValue (per-residue mean)', tplddt=e['globalMetricValue'],
                     tplddt_ca=e['globalMetricValue'], api_latestVersion=e.get('latestVersion'),
                     api_modelCreatedDate=e.get('modelCreatedDate'))
        else:
            d.update(source='not available (accession no longer in AFDB)', tplddt=None, tplddt_ca=None)
        time.sleep(0.5)
    rows.append(d)
T = pd.DataFrame(rows)
T.to_csv(B + 'afdb_pdbout_17/tplddt_17.tsv', sep='\t', index=False)
print(T.to_string())
