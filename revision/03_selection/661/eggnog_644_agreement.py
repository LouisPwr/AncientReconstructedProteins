#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""eggNOG re-annotation agreement for the 644 first-batch sequences of the 661 (Methods, annotation).

Adapted from part 2 of S2_selection_rerun/scripts/s20f_split_and_validate.py (session 2) on 2026-12-20.
s20f compared, query by query, the original eggNOG-mapper output with the re-annotation of the same sequences by
eggNOG-mapper 2.1.12 + DIAMOND 2.1.11 (one run on all 663; S2 eggnog_17/run663_diamond2.1.11/) and wrote
compare_646_d2111.tsv (one row per query of the 646, one same_<column> flag per column, relative tolerance for
evalue/score). Each row depends only on its own query, so the agreement for the 644 is the same table restricted to
the 644 queries of the 661; this script does that, and recomputes the pooled-KO comparison of s20f for the 644 from
the two annotation files. Note: the re-annotation was not rerun on the 644 alone; it is the 663 run.
Inputs : S2 eggnog_17/run663_diamond2.1.11/compare_646_d2111.tsv and eggnog_663.emapper.annotations,
         the original eggnog_output.emapper.annotations, S3 core/f3_661/models_661_full.tsv (query names)
Output : S3 core/selection/eggnog_644_agreement.tsv (the compare rows of the 644); summary on stdout
Run: nice -n 19 ionice -c 3 python3 -I eggnog_644_agreement.py
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import pandas as pd

RUN = paths.WORK + '/03_selection/eggnog_17/run663_diamond2.1.11/'
ORIG = paths.RESULTS + '/eggnog/results/eggnog_output.emapper.annotations'
S3 = paths.WORK + '/03_selection/661/'
M = pd.read_csv(paths.WORK + '/05_structure_function/f3_661/models_661_full.tsv', sep='\t')
q644 = set((M.asm_short + '_' + M.model)[~M.new17])
assert len(q644) == 644
C = pd.read_csv(RUN + 'compare_646_d2111.tsv', sep='\t')
assert len(C) == 646 and q644 <= set(C['query'])
C = C[C['query'].isin(q644)].copy()
C.to_csv(S3 + 'selection/eggnog_644_agreement.tsv', sep='\t', index=False)
both = C[C.in_original & C.in_new]
print('644 queries | annotated: original', int(C.in_original.sum()), 'new', int(C.in_new.sum()))
print('only in original:', C[C.in_original & ~C.in_new]['query'].tolist())
print('only in new:', C[~C.in_original & C.in_new]['query'].tolist())
print('annotated in both:', len(both), '| in neither:', int((~C.in_original & ~C.in_new).sum()))
scols = [c for c in C.columns if c.startswith('same_')]
for c in scols:
    print(f'  {c[5:]:16s} identical in {int(both[c].astype(bool).sum())} of {len(both)}')
func = [c for c in scols if c not in ('same_seed_ortholog', 'same_evalue', 'same_score')]
print('rows identical in every column:', int(both[scols].astype(bool).all(axis=1).sum()), 'of', len(both))
print('rows identical in every functional column (all but seed_ortholog/evalue/score):',
      int(both[func].astype(bool).all(axis=1).sum()), 'of', len(both))
print('rows with a different seed ortholog:', both.loc[~both.same_seed_ortholog.astype(bool), 'query'].tolist())


def rd(p):
    d = pd.read_csv(p, sep='\t', skiprows=4, dtype=str)
    d = d[~d['#query'].astype(str).str.startswith('##')]
    return d.set_index('#query')


o = rd(ORIG); n = rd(RUN + 'eggnog_663.emapper.annotations')
o = o[o.index.isin(q644)]; n = n[n.index.isin(q644)]
ko_o = {k for v in o.KEGG_ko.dropna() for k in v.split(',') if k != '-'}
ko_n = {k for v in n.KEGG_ko.dropna() for k in v.split(',') if k != '-'}
print('pooled KOs of the 644: original', len(ko_o), 'new', len(ko_n), '| only original', sorted(ko_o - ko_n),
      '| only new', sorted(ko_n - ko_o))
