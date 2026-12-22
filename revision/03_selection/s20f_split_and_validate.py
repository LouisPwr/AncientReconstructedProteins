#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""s20f: after s20e (one eggNOG-mapper 2.1.12 run with DIAMOND 2.1.11 on all 663 selected sequences):
 1. write the rows of the 17 newly folded sequences to eggnog_17/out/eggnog_17.emapper.{annotations,seed_orthologs,hits}
    (header and footer lines kept, a '## s20f:' line appended at the end), the file that f3_663 uses as the annotation of the 17;
    on a rerun the existing files are not overwritten but checked to be identical;
 2. compare the 646 already-annotated sequences with the ORIGINAL eggNOG output (as s20b, same tolerance) ->
    eggnog_17/run663_diamond2.1.11/compare_646_d2111.tsv and a summary on stdout; the original rows are kept for the
    646 in all analyses, so this is a validation only.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os
import pandas as pd

B = paths.WORK + '/03_selection/'
RUN = B + 'eggnog_17/run663_diamond2.1.11/'
OUT = B + 'eggnog_17/out/'
ORIG = paths.RESULTS + '/eggnog/results/eggnog_output.emapper.annotations'
q17 = [l[1:].strip() for l in open(B + 'eggnog_17/input_17.fasta') if l.startswith('>')]
q646 = [l[1:].strip() for l in open(B + 'eggnog_17/validation_646/input_646.fasta') if l.startswith('>')]
assert len(q17) == 17 and len(q646) == 646 and not set(q17) & set(q646)

# 1. split the 17
os.makedirs(OUT, exist_ok=True)
already = os.path.exists(OUT + 'eggnog_17.emapper.annotations')   # rerun: do not overwrite, check content instead
s17 = set(q17)
for ext in ('annotations', 'seed_orthologs', 'hits'):
    src = RUN + 'eggnog_663.emapper.' + ext
    lines = open(src).read().splitlines(keepends=True)
    head, body, foot = [], [], []
    for l in lines:
        if l.startswith('#'):
            (foot if body else head).append(l)
        else:
            body.append(l)
    keep = [l for l in body if l.split('\t', 1)[0] in s17]
    text = ''.join(head + keep + foot) + '## s20f: rows of the 17 newly folded sequences taken from %s\n' % src   # footer only: parsers skip 4 header lines
    if already:
        assert open(OUT + 'eggnog_17.emapper.' + ext).read() == text, 'existing eggnog_17/out/%s differs; not overwriting' % ext
    else:
        with open(OUT + 'eggnog_17.emapper.' + ext, 'w') as f:
            f.write(text)
    print(ext, 'rows in run:', len(body), '-> rows for the 17:', len(keep), '(queries:', len({l.split("\t", 1)[0] for l in keep}), ')')


# 2. validate the 646
def rd(p):
    d = pd.read_csv(p, sep='\t', comment=None, skiprows=4, dtype=str)
    d = d[~d['#query'].astype(str).str.startswith('##')]
    return d.set_index('#query')


o = rd(ORIG); n = rd(RUN + 'eggnog_663.emapper.annotations')
o = o[o.index.isin(q646)]; n646 = n[n.index.isin(q646)]
print('646 queries | annotated: original', len(o), 'new', len(n646), '| 17 annotated in run:', int(n.index.isin(q17).sum()))
cols = [c for c in o.columns if c in n646.columns]
rows = []
for x in q646:
    r = dict(query=x, in_original=x in o.index, in_new=x in n646.index)
    if r['in_original'] and r['in_new']:
        for c in cols:
            a, b = o.at[x, c], n646.at[x, c]
            if c in ('evalue', 'score'):   # relative tolerance (an absolute one treats all tiny E-values as equal; fixed 2026-12-12)
                same = abs(float(a) - float(b)) <= 1e-6 * max(abs(float(a)), abs(float(b)))
            else:
                same = (a == b) or (pd.isna(a) and pd.isna(b))
            r['same_' + c] = same
    rows.append(r)
C = pd.DataFrame(rows)
C.to_csv(RUN + 'compare_646_d2111.tsv', sep='\t', index=False)
both = C[C.in_original & C.in_new]
print('only in original:', C[C.in_original & ~C.in_new]['query'].tolist())
print('only in new:', C[~C.in_original & C.in_new]['query'].tolist())
print('annotated in both:', len(both))
for c in cols:
    print(f'  {c:16s} identical in {int(both["same_" + c].sum())} of {len(both)}')
allsame = both[[c for c in both.columns if c.startswith('same_')]].all(axis=1)
print('rows identical in every column:', int(allsame.sum()), 'of', len(both))
func = [c for c in cols if c not in ('seed_ortholog', 'evalue', 'score')]
fsame = both[['same_' + c for c in func]].all(axis=1)
print('rows identical in every functional column (all but seed_ortholog/evalue/score):', int(fsame.sum()), 'of', len(both))
print('rows with a different seed ortholog:', both.loc[both.same_seed_ortholog.astype(bool) == False, 'query'].tolist())
ko_o = {k for v in o.KEGG_ko.dropna() for k in v.split(',') if k != '-'}
ko_n = {k for v in n646.KEGG_ko.dropna() for k in v.split(',') if k != '-'}
print('pooled KOs of the 646: original', len(ko_o), 'new', len(ko_n), '| only original', sorted(ko_o - ko_n),
      '| only new', sorted(ko_n - ko_o))
