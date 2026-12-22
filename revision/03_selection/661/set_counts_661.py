#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Set-level counts of the 661 selected sequences, next to the 663 (count chain, lists, assemblers, runs, batch).

Adapted from S2_selection_rerun/scripts/s06_newset_report.py (the by-run x assembler table and the summary counts);
what changed: it reads the 661 set (set_661.tsv) and the 663 set (new_set.tsv) and writes both side by side; the
ORF-sequence md5 comparison of s06 is not repeated (it is per sequence and already in new_set.tsv:
same_sequence_as_modelled). The count chain of steps 1-3 is read from S2 out/task2_counts.tsv.
Inputs : S3 core/set_661.tsv, S2 out/new_set.tsv, S2 out/modelled_2004.tsv, S2 out/task2_counts.tsv
Outputs: S3 core/selection/set_counts_661.tsv (metric, n_663, n_661, change),
         S3 core/selection/set_661_by_run_assembler.tsv
Run: nice -n 19 ionice -c 3 python3 -I set_counts_661.py
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import pandas as pd

S2 = paths.WORK + '/03_selection/'
S3 = paths.WORK + '/03_selection/661/'
ASM = ['megahit', 'configSafe', 'configUnsafe']
RUN27, RUN36 = '119_B3_116_L0_KapK-12-1-27_0', '69_B2_100_L0_KapK-12-1-36_0'

N663 = pd.read_csv(S2 + 'out/new_set.tsv', sep='\t')
N661 = pd.read_csv(S3 + 'set_661.tsv', sep='\t')
REM = pd.read_csv(S3 + 'removed_2.tsv', sep='\t')
M2004 = pd.read_csv(S2 + 'out/modelled_2004.tsv', sep='\t')
TC = pd.read_csv(S2 + 'out/task2_counts.tsv', sep='\t')
k = lambda d: set(zip(d.run, d.assembler, d.orf_id))
assert k(N661) | k(REM) == k(N663) and not (k(N661) & k(REM)), '661 + removed != 663'
assert list(N661.columns[:len(N663.columns)]) == list(N663.columns), 'set_661 does not start with the new_set columns'

rows = []


def add(metric, f):
    a, b = f(N663), f(N661)
    rows.append(dict(metric=metric, n_663=a, n_661=b, change=b - a))


step = dict(zip(TC.step.str.strip(), TC.n))
for lab, s in (('step 1: one ORF per target per run and assembler', 'step 1: one ORF per target per run and assembler'),
               ('step 2: one ORF per assembler and target over all runs', 'step 2: one ORF per assembler and target over all runs'),
               ('step 3: target on a list', 'step 3: target on a list')):
    rows.append(dict(metric=lab + ' (S2 out/task2_counts.tsv)', n_663=step[s], n_661=step[s], change=0))
rows.append(dict(metric='step 4: authenticated in own assembly (cluster criterion)', n_663=len(N663), n_661=len(N663),
                 change=0))
rows.append(dict(metric='step 5: C->T > 0.05 at a 5\' position 1-5 on own reads (selected set)', n_663=None,
                 n_661=len(N661), change=None))
add('selected sequences', len)
add('distinct ORF identifiers', lambda d: d.orf_id.nunique())
for l in ('methanogen', 'methanotroph'):
    add(f'list {l}', lambda d, l=l: int((d.list == l).sum()))
for a in ASM:
    add(f'assembler {a}', lambda d, a=a: int((d.assembler == a).sum()))
for l in ('methanogen', 'methanotroph'):
    for a in ASM:
        add(f'list {l} x {a}', lambda d, l=l, a=a: int(((d.list == l) & (d.assembler == a)).sum()))
add('first batch (among the 2,004 modeled before; in_modelled_2004)', lambda d: int(d.in_modelled_2004.sum()))
add('folded separately (17; not among the 2,004)', lambda d: int((~d.in_modelled_2004).sum()))
add('runs contributing', lambda d: d.run.nunique())
add(f'run {RUN27}', lambda d: int((d.run == RUN27).sum()))
add(f'run {RUN36}', lambda d: int((d.run == RUN36).sum()))
add('distinct nr targets', lambda d: d.target.nunique())
T = pd.DataFrame(rows).astype({'n_663': 'Int64', 'n_661': 'Int64', 'change': 'Int64'})
T.to_csv(S3 + 'selection/set_counts_661.tsv', sep='\t', index=False)
with pd.option_context('display.width', 200, 'display.max_colwidth', 90):
    print(T.to_string(index=False))
print('removed sequences, first batch (in_modelled_2004):', REM.in_modelled_2004.tolist(),
      '| runs:', REM.run.tolist(), '| assemblers:', REM.assembler.tolist())

# by run x assembler (layout of S2 out/new_set_by_run_assembler.tsv), with the 663 and 2,004 totals
by = N661.groupby(['run', 'assembler']).size()
t663 = N663.run.value_counts()
t2004 = M2004.run.value_counts()
runs = sorted(N661.run.unique(), key=lambda r: (-int(by[r].sum()), r))
out = []
for r in runs:
    v = [int(by.get((r, a), 0)) for a in ASM]
    out.append([r] + v + [sum(v), int(t663.get(r, 0)), int(t2004.get(r, 0))])
v = [int((N661.assembler == a).sum()) for a in ASM]
out.append(['TOTAL'] + v + [sum(v), len(N663), len(M2004)])
B = pd.DataFrame(out, columns=['run'] + ASM + ['total_661', 'total_663', 'orig_2004_total'])
B.to_csv(S3 + 'selection/set_661_by_run_assembler.tsv', sep='\t', index=False)
print(B.to_string(index=False))
# the same table as S2 for the 663 (check that the 663 columns reproduce new_set_by_run_assembler.tsv)
O = pd.read_csv(S2 + 'out/new_set_by_run_assembler.tsv', sep='\t').set_index('run')
ok = all(O.loc[r, 'total'] == t663.get(r, 0) for r in O.index if r != 'TOTAL') and set(O.index) - {'TOTAL'} >= set(runs)
print('CHECK 663 totals per run equal S2 out/new_set_by_run_assembler.tsv:', 'PASS' if ok else 'FAIL')
