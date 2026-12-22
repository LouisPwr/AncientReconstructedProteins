#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Selection step 5: per-ORF damage criterion (663 -> 661 sequences).

The damage criterion of the workflow is applied to AdDeam clusters (step 4: the ORF is in a passing cluster of its
own assembly). This step also requires each selected sequence to pass the same criterion on its OWN reads:
C->T substitution frequency above 0.05 at any of the first five positions from the 5' end.

New script, GBE revision session 3 (2026-12-20). The criterion and the per-ORF values are those of
S2_selection_rerun/scripts/s08_task3_perorf_damage.py (which only reported them).

Inputs
  --new-set    sequences after step 4 (one row per sequence; columns list, run, assembler, orf_id, ...),
               e.g. S2_selection_rerun/out/new_set.tsv (663 rows)
  --orf-table  per-ORF damage table, e.g. A1_damage_identity/orf_table_kapk.tsv.gz (one row per ORF and BAM file;
               CT5_1..CT5_5 = C->T at 5' positions 1-5 from the ORF's own reads, n_idx = mapped reads)
  --check      optional: an earlier per-ORF table (task3_perorf_damage.tsv) to compare with
Outputs
  --out        sequences that pass (columns of --new-set, then the per-ORF damage columns)
  --removed    sequences that fail (same columns)

Run (one thread is enough):
  python3 -I select_661_perorf.py --new-set new_set.tsv --orf-table orf_table_kapk.tsv.gz \
      --out set_661.tsv --removed removed_2.tsv [--check task3_perorf_damage.tsv]
"""
import argparse
import sys

import pandas as pd

THRESHOLD = 0.05                     # C->T frequency; a sequence passes if any of positions 1-5 is ABOVE it
POSITIONS = ['CT5_1', 'CT5_2', 'CT5_3', 'CT5_4', 'CT5_5']
# BAM file name stem per assembler configuration (<run>.raw-derep.mapping.<cfg>)
BAM_CFG = {'megahit': 'megahit.config0', 'configSafe': 'carpedeam.configSafe',
           'configUnsafe': 'carpedeam.configUnsafe'}
DAMAGE_COLS = ['n_reads'] + POSITIONS + ['ct_max_1to5', 'GA3_1', 'k3_best', 'k3_best_post', 'profile_source',
                                         'perorf_pass']

ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
ap.add_argument('--new-set', required=True)
ap.add_argument('--orf-table', required=True)
ap.add_argument('--out', required=True)
ap.add_argument('--removed', required=True)
ap.add_argument('--check', default=None)
a = ap.parse_args()

S = pd.read_csv(a.new_set, sep='\t')
print(f'input sequences: {len(S)}')
key = ['bam_base', 'orf_id']
if S[['run', 'assembler', 'orf_id']].duplicated().any():
    sys.exit('duplicate (run, assembler, orf_id) in --new-set')
if not S.assembler.isin(BAM_CFG).all():
    sys.exit('unknown assembler in --new-set: %s' % sorted(set(S.assembler) - set(BAM_CFG)))
S['bam_base'] = S.run + '.raw-derep.mapping.' + S.assembler.map(BAM_CFG)

# read only the rows of the selected ORFs from the (large) per-ORF table
need = set(S.orf_id)
usecols = key + ['n_idx', 'ancient_own_config', 'GA3_1', 'k3_best', 'k3_best_post', 'profile_source',
                 'has_pos1to5'] + POSITIONS
parts = []
for ch in pd.read_csv(a.orf_table, sep='\t', usecols=usecols, chunksize=500_000):
    parts.append(ch[ch.orf_id.isin(need)])
T = pd.concat(parts, ignore_index=True)
D = S.merge(T, on=key, how='left', validate='1:1', indicator=True)
if (D._merge != 'both').any():
    sys.exit('%d sequences not found in --orf-table' % int((D._merge != 'both').sum()))
D = D.drop(columns='_merge')
if not D.ancient_own_config.astype(str).eq('True').all():
    sys.exit('not every sequence is authenticated in its own assembly (step 4)')
if not D.has_pos1to5.astype(str).eq('True').all() or D[POSITIONS].isna().any().any():
    sys.exit('some sequences have no own-read profile at positions 1-5')

D['ct_max_1to5'] = D[POSITIONS].max(axis=1)
D['perorf_pass'] = D.ct_max_1to5 > THRESHOLD
D = D.rename(columns={'n_idx': 'n_reads'})
cols = [c for c in S.columns if c != 'bam_base'] + DAMAGE_COLS
P, F = D[D.perorf_pass][cols], D[~D.perorf_pass][cols]
P.to_csv(a.out, sep='\t', index=False)
F.to_csv(a.removed, sep='\t', index=False)

print(f'pass (C->T > {THRESHOLD} at any of 5\' positions 1-5 on own reads): {len(P)} -> {a.out}')
print(f'fail: {len(F)} -> {a.removed}')
with pd.option_context('display.width', 250, 'display.max_columns', 20):
    print(F[['list', 'run', 'assembler', 'orf_id', 'n_reads', 'CT5_1', 'ct_max_1to5']].to_string(index=False))
print('pass, by list:', P.list.value_counts().to_dict())
print('pass: median C->T at position 1 %.3f (IQR %.3f-%.3f), min of max(1-5) %.4f' % (
    P.CT5_1.median(), P.CT5_1.quantile(.25), P.CT5_1.quantile(.75), P.ct_max_1to5.min()))

if a.check:
    C = pd.read_csv(a.check, sep='\t')
    m = D.merge(C, on=['run', 'assembler', 'orf_id'], how='outer', suffixes=('', '_chk'), indicator=True)
    ok_keys = (m._merge == 'both').all()
    ok_pass = (m.perorf_pass == m.perorf_pass_chk.astype(bool)).all()
    ok_vals = all(((m[c] - m[c + '_chk']).abs() < 1e-12).all() for c in POSITIONS + ['ct_max_1to5', 'GA3_1'])
    ok_reads = (m.n_reads == m.n_reads_chk).all()
    for name, ok in (('same sequences', ok_keys), ('same pass/fail', ok_pass),
                     ('same C->T 1-5, max and G->A 1', ok_vals), ('same read counts', ok_reads)):
        print('CHECK %s vs %s: %s' % (name, a.check, 'PASS' if ok else 'FAIL'))
    if not (ok_keys and ok_pass and ok_vals and ok_reads):
        sys.exit(1)
