#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Task 2: counts after each step of the selection and the two consequences of its design.

Inputs : out/step1_candidates.tsv.gz (s03: every KapK ORF with an alnlen>=100 hit, its first such hit, whether it is
         authenticated in its own assembly, whether step 1 kept it and which ORF kept its target),
         out/step2/KapK_merged.tsv (s02), out/step4_exact/*.tsv (s05), the two ID lists.
Outputs: out/task2_counts.tsv, out/task2_lost_authenticated.tsv.gz (authenticated ORFs lost in step 1 or 2),
         out/task2_target_multiplicity.tsv, printed summary.
'Authenticated' = in a passing k=3 cluster of its own assembly (run + assembler configuration), as in step 4 (fixed).
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import csv, re
import pandas as pd
from collections import Counter
IDS = paths.RESULTS + '/pathwayIDs'
def load_list(f):
    s = set()
    with open(f, 'rb') as fh:
        for line in fh:
            line = line.replace(b'\x00', b'').decode('utf-8', 'replace')
            t = line.split(' ')[0].strip()
            if t: s.add(t)
    return s
gen = load_list(f'{IDS}/methanogen_ids_nr.csv'); trof = load_list(f'{IDS}/methanotroph_ids_nr.csv')
print('list accessions: methanogen', len(gen), 'methanotroph', len(trof), 'shared', len(gen & trof))
c = pd.read_csv('out/step1_candidates.tsv.gz', sep='\t', dtype={'auth': bool, 'step1_kept': bool, 'winner_auth': bool})
c['on_list'] = c['top100_target'].isin(gen | trof)
s2 = pd.read_csv('out/step2/KapK_merged.tsv', sep='\t', usecols=['query', 'target', 'evalue', 'assembler'])
s2['run'] = s2['query'].str.replace(r'_(?:mh|carpe)_\d+_\d+$', '', regex=True)
auth_key = set(zip(c.loc[c.auth, 'run'], c.loc[c.auth, 'assembler'], c.loc[c.auth, 'orf_id']))
s2['auth'] = [(r, a, q) in auth_key for r, a, q in zip(s2['run'], s2['assembler'], s2['query'])]
s2key = set(zip(s2['run'], s2['assembler'], s2['query']))
c['step2_kept'] = [k in s2key for k in zip(c['run'], c['assembler'], c['orf_id'])] & c['step1_kept']
w2 = s2.rename(columns={'query': 'step2_winner', 'run': 'step2_winner_run', 'auth': 'step2_winner_auth', 'evalue': 'step2_winner_evalue'})
c = c.merge(w2[['assembler', 'target', 'step2_winner', 'step2_winner_run', 'step2_winner_auth', 'step2_winner_evalue']],
            left_on=['assembler', 'top100_target'], right_on=['assembler', 'target'], how='left').drop(columns=['target'])
assert c.loc[c.step1_kept, 'step2_winner'].notna().all()

rows = []
def add(step, n, src, note=''):
    rows.append(dict(step=step, n=n, source=src, note=note)); print(f'{step:75s} {n:>9,} {note}')
add('ORFs with a hit of >=100 aligned residues (40 runs, 115 assemblies)', len(c), 'A1 nr_tophits (raw MMseqs2 TSVs)')
add('  of which authenticated in their own assembly', int(c.auth.sum()), 'A1 orf_table_kapk.tsv.gz')
add('step 1: one ORF per target per run and assembler', int(c.step1_kept.sum()), 'merged/<run>_merged.tsv (39) + rerun of 36_0')
add('  of which authenticated', int((c.step1_kept & c.auth).sum()), '')
add('step 2: one ORF per assembler and target over all runs', len(s2), 'out/step2/KapK_merged.tsv')
add('  of which authenticated', int(s2.auth.sum()), '')
on2 = s2['target'].isin(gen | trof)
add('step 3: target on a list', int(on2.sum()), 'out/step2/pathways/', f"methanogen {int(s2['target'].isin(gen).sum())}, methanotroph {int(s2['target'].isin(trof).sum())}")
add('step 4: authenticated in own assembly (new set)', int((on2 & s2.auth).sum()), 'out/step4_exact/')

# consequence 1: authenticated ORFs that lose their target to a non-authenticated ORF
l1 = c[c.auth & ~c.step1_kept]
l2 = c[c.auth & c.step1_kept & ~c.step2_kept]
print()
for name, d, wa in (('step 1', l1, 'winner_auth'), ('step 2', l2, 'step2_winner_auth')):
    to_non = d[~d[wa].astype(bool)]; to_auth = d[d[wa].astype(bool)]
    add(f'authenticated ORFs lost in {name}', len(d), '')
    add(f'  to a non-authenticated ORF', len(to_non), '', f"target on a list: {int(to_non.on_list.sum())}")
    add(f'  to another authenticated ORF', len(to_auth), '', f"target on a list: {int(to_auth.on_list.sum())}")
lost = pd.concat([l1.assign(lost_in='step1', lost_to=l1['step1_winner'], lost_to_auth=l1['winner_auth']),
                  l2.assign(lost_in='step2', lost_to=l2['step2_winner'], lost_to_auth=l2['step2_winner_auth'])])
lost[['lost_in', 'run', 'assembler', 'orf_id', 'top100_target', 'top100_evalue', 'on_list', 'lost_to', 'step2_winner_run', 'lost_to_auth']] \
    .to_csv('out/task2_lost_authenticated.tsv.gz', sep='\t', index=False, compression='gzip')
# authenticated ORFs whose best hit is on a list and that the selection misses because a non-authenticated ORF took the target
miss = lost[lost.on_list & ~lost.lost_to_auth.astype(bool)]
miss_targets = miss.drop_duplicates(['assembler', 'top100_target'])
add('list targets (per assembler) lost to a non-authenticated ORF while an authenticated ORF had it as best hit',
    len(miss_targets), '', f"methanogen {int(miss_targets.top100_target.isin(gen).sum())}, methanotroph {int(miss_targets.top100_target.isin(trof).sum())}")

# consequence 2: the same target represented by up to three ORFs (one per assembler) in the new set
ns = pd.read_csv('out/new_set.tsv', sep='\t')
g = ns.groupby('target').agg(n=('orf_id', 'size'), n_runs=('run', 'nunique'), asms=('assembler', lambda x: ','.join(sorted(x))))
mult = Counter(g['n'])
print()
add('new set: distinct targets', len(g), 'out/new_set.tsv')
for k in sorted(mult):
    sub = g[g.n == k]
    add(f'  targets represented by {k} ORF(s)', int(mult[k]), '', f"same run: {int((sub.n_runs == 1).sum())}, different runs: {int((sub.n_runs > 1).sum())}" if k > 1 else '')
add('  ORFs in the new set that share their target with another selected ORF', int(g.loc[g.n > 1, 'n'].sum()), '')
g.reset_index().to_csv('out/task2_target_multiplicity.tsv', sep='\t', index=False)
# ties in step 2 (lowest E-value shared by several ORFs of the same assembler; the first file in listing order wins)
s1 = c[c.step1_kept]
mn = s1.groupby(['assembler', 'top100_target'])['top100_evalue'].transform('min')
nmin = (s1.top100_evalue == mn).groupby([s1.assembler, s1.top100_target]).transform('sum')
s1 = s1.assign(n_at_min=nmin)
ties = s1[s1.step2_kept & (s1.n_at_min > 1)]
add('step 2 targets whose lowest E-value is shared by >1 ORF (tie broken by file order)', len(ties), '',
    f"in the new set: {int(ties.set_index(['assembler','orf_id']).index.isin(list(zip(ns.assembler, ns.orf_id))).sum())}")
pd.DataFrame(rows).to_csv('out/task2_counts.tsv', sep='\t', index=False)

# list targets that an authenticated ORF had as its best hit but that are absent from the new set for that assembler,
# because the ORF that finally holds the target (after steps 1 and 2) is not authenticated
print()
cand_auth_list = c[c.auth & c.on_list]
held = s2.set_index(['assembler', 'target'])['auth']
k = list(zip(cand_auth_list.assembler, cand_auth_list.top100_target))
cand_auth_list = cand_auth_list.assign(final_holder_auth=[bool(held.get(x, False)) for x in k])
missed = cand_auth_list[~cand_auth_list.final_holder_auth]
mt = missed.drop_duplicates(['assembler', 'top100_target'])
add('list targets (per assembler) that an authenticated ORF had as best hit, held after step 2 by a non-authenticated ORF',
    len(mt), '', f"authenticated ORFs concerned: {len(missed)}; methanogen targets {int(mt.top100_target.isin(gen).sum())}, methanotroph {int(mt.top100_target.isin(trof).sum())}")
add('authenticated ORFs with a list target as best hit (>=100 residues)', len(cand_auth_list), '',
    f"distinct (assembler, target): {cand_auth_list.drop_duplicates(['assembler','top100_target']).shape[0]}")
pd.DataFrame(rows).to_csv('out/task2_counts.tsv', sep='\t', index=False)
missed[['run', 'assembler', 'orf_id', 'top100_target', 'top100_evalue', 'step1_kept', 'step1_winner', 'step2_winner', 'step2_winner_run']] \
    .to_csv('out/task2_missed_list_targets.tsv', sep='\t', index=False)
