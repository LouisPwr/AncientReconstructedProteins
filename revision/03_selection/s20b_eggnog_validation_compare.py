#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""s20b: compare the re-annotation of the 646 already-annotated sequences (new installation: eggNOG-mapper 2.1.12
from pip, bundled DIAMOND 2.0.11, original eggNOG 5.0.2 database and options) with the ORIGINAL eggNOG output
($ANCPROT_RESULTS/eggnog/results/eggnog_output.emapper.annotations).
Output: eggnog_17/validation_646/compare_646.tsv (one row per query) and a summary on stdout.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import pandas as pd
B = paths.WORK + '/03_selection/'
ORIG = paths.RESULTS + '/eggnog/results/eggnog_output.emapper.annotations'
NEW = B + 'eggnog_17/validation_646/eggnog_646.emapper.annotations'


def rd(p):
    d = pd.read_csv(p, sep='\t', comment=None, skiprows=4, dtype=str)
    d = d[~d['#query'].astype(str).str.startswith('##')]
    return d.set_index('#query')


o = rd(ORIG); n = rd(NEW)
q = [l[1:].strip() for l in open(B + 'eggnog_17/validation_646/input_646.fasta') if l.startswith('>')]
o = o[o.index.isin(q)]
print('queries', len(q), '| annotated: original', len(o), 'new', len(n))
cols = [c for c in o.columns if c in n.columns]
rows = []
for x in q:
    r = dict(query=x, in_original=x in o.index, in_new=x in n.index)
    if r['in_original'] and r['in_new']:
        for c in cols:
            a, b = o.at[x, c], n.at[x, c]
            if c in ('evalue', 'score'):
                same = abs(float(a) - float(b)) <= 1e-6 * max(abs(float(a)), abs(float(b)))   # relative tolerance (fixed 2026-12-12; the absolute one treated all tiny E-values as equal)
            else:
                same = (a == b) or (pd.isna(a) and pd.isna(b))
            r['same_' + c] = same
    rows.append(r)
C = pd.DataFrame(rows)
C.to_csv(B + 'eggnog_17/validation_646/compare_646.tsv', sep='\t', index=False)
both = C[C.in_original & C.in_new]
print('only in original:', C[C.in_original & ~C.in_new]['query'].tolist())
print('only in new:', C[~C.in_original & C.in_new]['query'].tolist())
print('annotated in both:', len(both))
for c in cols:
    k = 'same_' + c
    print(f'  {c:16s} identical in {int(both[k].sum())} of {len(both)}')
allsame = both[[c for c in both.columns if c.startswith('same_')]].all(axis=1)
print('rows identical in every column:', int(allsame.sum()), 'of', len(both))
