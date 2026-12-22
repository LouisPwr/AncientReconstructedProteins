#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Task 2 counts and consequences of the selection design, recomputed for the 661-sequence set.

Copied from S2_selection_rerun/scripts/s07_task2_consequences.py (GBE revision session 2) on 2026-12-20.
What changed:
  - inputs are read from S2_selection_rerun/out/ by absolute path (unchanged files); the selected set is
    S3 core/set_661.tsv instead of S2 out/new_set.tsv; outputs go to S3 core/selection/ with suffix _661;
  - out/task2_lost_authenticated.tsv.gz is not rewritten (it does not depend on the selected set); the lost table is
    kept in memory only;
  - added at the end (marked 'NEW'): step 5 counts; list targets held after step 2 by an authenticated ORF that fails
    the per-ORF step; authenticated ORFs that lost their target (step 1 or 2) to one of the removed sequences;
    the tie-dependent sequences listed one by one, with a check that the 663 count (21) is reproduced.
Everything else (logic, definitions, order of output rows) is s07's.
'Authenticated' = in a passing k=3 cluster of its own assembly (run + assembler configuration), as in step 4.
Inputs : S2 out/step1_candidates.tsv.gz, out/step2/KapK_merged.tsv, out/new_set.tsv; S3 core/set_661.tsv,
         core/removed_2.tsv; the two ID lists (P3 pathwayIDs, read only).
Outputs: S3 core/selection/task2_counts_661.tsv, task2_target_multiplicity_661.tsv, task2_missed_list_targets_661.tsv,
         task2_ties_661.tsv
Run: nice -n 19 ionice -c 3 python3 -I s07_task2_consequences_661.py
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import csv, re
import pandas as pd
from collections import Counter
IDS = paths.RESULTS + '/pathwayIDs'
S2 = paths.WORK + '/03_selection/'
S3 = paths.WORK + '/03_selection/661/'
OUTD = S3 + 'selection/'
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
c = pd.read_csv(S2 + 'out/step1_candidates.tsv.gz', sep='\t', dtype={'auth': bool, 'step1_kept': bool, 'winner_auth': bool})
c['on_list'] = c['top100_target'].isin(gen | trof)
s2 = pd.read_csv(S2 + 'out/step2/KapK_merged.tsv', sep='\t', usecols=['query', 'target', 'evalue', 'assembler'])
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
add('step 2: one ORF per assembler and target over all runs', len(s2), 'S2 out/step2/KapK_merged.tsv')
add('  of which authenticated', int(s2.auth.sum()), '')
on2 = s2['target'].isin(gen | trof)
add('step 3: target on a list', int(on2.sum()), 'S2 out/step2/pathways/', f"methanogen {int(s2['target'].isin(gen).sum())}, methanotroph {int(s2['target'].isin(trof).sum())}")
add('step 4: authenticated in own assembly', int((on2 & s2.auth).sum()), 'S2 out/step4_exact/')
ns = pd.read_csv(S3 + 'set_661.tsv', sep='\t')
rem = pd.read_csv(S3 + 'removed_2.tsv', sep='\t')
add('step 5 (NEW): C->T > 0.05 at a 5\' position 1-5 on own reads (selected set)', len(ns), 'S3 core/set_661.tsv',
    f'removed: {len(rem)} (S3 core/removed_2.tsv)')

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
# (s07 wrote `lost` to out/task2_lost_authenticated.tsv.gz; it does not depend on the selected set: not rewritten)
# authenticated ORFs whose best hit is on a list and that the selection misses because a non-authenticated ORF took the target
miss = lost[lost.on_list & ~lost.lost_to_auth.astype(bool)]
miss_targets = miss.drop_duplicates(['assembler', 'top100_target'])
add('list targets (per assembler) lost to a non-authenticated ORF while an authenticated ORF had it as best hit',
    len(miss_targets), '', f"methanogen {int(miss_targets.top100_target.isin(gen).sum())}, methanotroph {int(miss_targets.top100_target.isin(trof).sum())}")

# consequence 2: the same target represented by up to three ORFs (one per assembler) in the selected set
g = ns.groupby('target').agg(n=('orf_id', 'size'), n_runs=('run', 'nunique'), asms=('assembler', lambda x: ','.join(sorted(x))))
mult = Counter(g['n'])
print()
add('selected set (661): distinct targets', len(g), 'S3 core/set_661.tsv')
for k in sorted(mult):
    sub = g[g.n == k]
    add(f'  targets represented by {k} ORF(s)', int(mult[k]), '', f"same run: {int((sub.n_runs == 1).sum())}, different runs: {int((sub.n_runs > 1).sum())}" if k > 1 else '')
add('  ORFs in the selected set that share their target with another selected ORF', int(g.loc[g.n > 1, 'n'].sum()), '')
g.reset_index().to_csv(OUTD + 'task2_target_multiplicity_661.tsv', sep='\t', index=False)
# ties in step 2 (lowest E-value shared by several ORFs of the same assembler; the first file in listing order wins)
s1 = c[c.step1_kept]
mn = s1.groupby(['assembler', 'top100_target'])['top100_evalue'].transform('min')
nmin = (s1.top100_evalue == mn).groupby([s1.assembler, s1.top100_target]).transform('sum')
s1 = s1.assign(n_at_min=nmin)
ties = s1[s1.step2_kept & (s1.n_at_min > 1)]
add('step 2 targets whose lowest E-value is shared by >1 ORF (tie broken by file order)', len(ties), '',
    f"in the selected set: {int(ties.set_index(['assembler','orf_id']).index.isin(list(zip(ns.assembler, ns.orf_id))).sum())}")
pd.DataFrame(rows).to_csv(OUTD + 'task2_counts_661.tsv', sep='\t', index=False)

# list targets that an authenticated ORF had as its best hit but that are absent from the set for that assembler,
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
missed[['run', 'assembler', 'orf_id', 'top100_target', 'top100_evalue', 'step1_kept', 'step1_winner', 'step2_winner', 'step2_winner_run']] \
    .to_csv(OUTD + 'task2_missed_list_targets_661.tsv', sep='\t', index=False)

# ---------------------------------------------------------------- NEW (session 3): consequences of step 5
print()
remk = set(zip(rem.assembler, rem.orf_id))
held_by_removed = s2[[(a, q) in remk for a, q in zip(s2.assembler, s2['query'])]]
assert len(held_by_removed) == len(rem) and held_by_removed.auth.all()
add('NEW list targets (per assembler) held after step 2 by an authenticated ORF that fails step 5', len(held_by_removed), '',
    'targets: ' + ', '.join(f'{a}:{t}' for a, t in zip(held_by_removed.assembler, held_by_removed.target)))
pairs_auth = cand_auth_list.drop_duplicates(['assembler', 'top100_target']).shape[0]
add('NEW (assembler, list target) pairs of authenticated ORFs = selected + held by a removed ORF + held by a non-authenticated ORF',
    pairs_auth, '', f'{len(ns)} + {len(held_by_removed)} + {len(mt)} = {len(ns) + len(held_by_removed) + len(mt)}')
lr = lost[[(a, w) in remk for a, w in zip(lost.assembler, lost.lost_to)]]
add('NEW authenticated ORFs that lost their target (step 1 or 2) to one of the removed ORFs', len(lr), '',
    f"step 1: {int((lr.lost_in == 'step1').sum())}, step 2: {int((lr.lost_in == 'step2').sum())}; "
    f"their targets: {', '.join(sorted(set(lr.top100_target)))}")
# the tie-dependent sequences, one by one (same definition as the count above)
t = ties[['run', 'assembler', 'orf_id', 'top100_target', 'top100_evalue', 'n_at_min']].copy()
ns663 = pd.read_csv(S2 + 'out/new_set.tsv', sep='\t')
t['in_663'] = t.set_index(['assembler', 'orf_id']).index.isin(list(zip(ns663.assembler, ns663.orf_id)))
t['in_661'] = t.set_index(['assembler', 'orf_id']).index.isin(list(zip(ns.assembler, ns.orf_id)))
t['removed_in_step5'] = t.set_index(['assembler', 'orf_id']).index.isin(list(remk))
T = t[t.in_663].sort_values(['run', 'assembler', 'orf_id'])
T.to_csv(OUTD + 'task2_ties_661.tsv', sep='\t', index=False)
print(f'tie-dependent sequences: 663 set {int(t.in_663.sum())}, 661 set {int(t.in_661.sum())}, '
      f'removed in step 5 among them {int((t.in_663 & t.removed_in_step5).sum())}')
print('CHECK tie-dependent sequences in the 663 set = 21 (S2 out/task2_counts.tsv):', 'PASS' if int(t.in_663.sum()) == 21 else 'FAIL')
pd.DataFrame(rows).to_csv(OUTD + 'task2_counts_661.tsv', sep='\t', index=False)

# compare the selection-independent counts with S2 out/task2_counts.tsv (same step labels except the renamed ones)
old = pd.read_csv(S2 + 'out/task2_counts.tsv', sep='\t').drop_duplicates('step')
new = pd.DataFrame(rows).drop_duplicates('step')
mm = old.merge(new, on='step', how='inner', suffixes=('_663', '_661'))
mm['same'] = (mm.n_663 == mm.n_661) & (mm.note_663.fillna('') == mm.note_661.fillna(''))
print()
with pd.option_context('display.width', 250, 'display.max_colwidth', 110):
    print(mm[['step', 'n_663', 'n_661', 'same']].to_string(index=False))
old_m = pd.read_csv(S2 + 'out/task2_missed_list_targets.tsv', sep='\t')
new_m = pd.read_csv(OUTD + 'task2_missed_list_targets_661.tsv', sep='\t')
print('CHECK task2_missed_list_targets identical to S2 (selection-independent):',
      'PASS' if old_m.equals(new_m) else 'FAIL')
