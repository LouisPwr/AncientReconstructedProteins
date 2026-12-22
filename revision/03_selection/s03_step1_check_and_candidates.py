#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Check step 1 (notebook 02) and build the candidate table used for the Task 2 counts.

Inputs
  A1 nr_tophits/<bam_base>.nrtop.tsv.gz: one line per query, in the order of the raw MMseqs2 TSV; top100_* = first
      row with alnlen >= 100 (= the row notebook 02 keeps per query before its per-target de-duplication).
  A1 orf_table_kapk.tsv.gz: per (bam_base, orf_id) authentication in the ORF's own assembly (ancient_own_config).
  Step-1 tables: original merged/<run>_merged.tsv for the 39 runs + the rerun of 69_B2_100_L0_KapK-12-1-36_0.
Checks
  (a) every step-1 row is the ORF's own top100 hit; (b) model "keep the first ORF per target in file order"
  reproduces every step-1 table exactly; (c) how often that first ORF is not the lowest-E-value ORF for the target
  (the instruction sheet describes step 1 as 'lowest E-value').
Output
  out/step1_candidates.tsv.gz: one row per KapK ORF with an alnlen>=100 hit:
  bam_base run assembler orf_id file_order top100_target top100_evalue top100_bits auth step1_kept
  step1_winner (orf_id that kept the target in the same run+assembler) winner_auth min_evalue_for_target
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os, sys, gzip, glob
import pandas as pd
A1 = paths.WORK + '/01_perorf_damage'
MERGED = paths.RESULTS + '/assembly-prokka-mmseqs-nr/merged'
RUN36 = '69_B2_100_L0_KapK-12-1-36_0'
NEW36 = 'out/step1/' + RUN36 + '_merged.tsv'
CFG2ASM = {'megahit.config0': 'megahit', 'carpedeam.configSafe': 'configSafe', 'carpedeam.configUnsafe': 'configUnsafe'}

auth = pd.read_csv(f'{A1}/orf_table_kapk.tsv.gz', sep='\t', usecols=['bam_base', 'orf_id', 'ancient_own_config'])
auth['ancient_own_config'] = auth['ancient_own_config'].astype(str) == 'True'
auth = auth.set_index(['bam_base', 'orf_id'])['ancient_own_config']

cands = []
for f in sorted(glob.glob(f'{A1}/nr_tophits/*.nrtop.tsv.gz')):
    bb = os.path.basename(f).replace('.nrtop.tsv.gz', '')
    run, cfg = bb.split('.raw-derep.mapping.')
    d = pd.read_csv(f, sep='\t', header=None, usecols=[0, 18, 21, 22, 25], names=None, dtype=str, keep_default_na=False)
    d.columns = ['orf_id', 'top100_target', 'top100_evalue', 'top100_bits', 'top100_rank']
    d['file_order'] = range(len(d))
    d = d[d['top100_target'] != 'NA'].copy()
    d['bam_base'] = bb; d['run'] = run; d['assembler'] = CFG2ASM[cfg]
    cands.append(d)
c = pd.concat(cands, ignore_index=True)
c['top100_evalue'] = c['top100_evalue'].astype(float)
c['auth'] = [auth.get((b, o), False) for b, o in zip(c['bam_base'], c['orf_id'])]
print('candidate ORFs with an alnlen>=100 hit:', len(c), 'in', c['bam_base'].nunique(), 'assemblies of', c['run'].nunique(), 'runs')

# model: first ORF per (bam_base, target) in file order
c = c.sort_values(['bam_base', 'file_order'])
first = c.drop_duplicates(['bam_base', 'top100_target'], keep='first')
c['model_kept'] = c.index.isin(first.index)

# actual step-1 tables
runs = sorted(c['run'].unique())
step1 = []
for run in runs:
    p = NEW36 if run == RUN36 else f'{MERGED}/{run}_merged.tsv'
    if not os.path.exists(p):
        print('no merged file for', run); continue
    m = pd.read_csv(p, sep='\t', usecols=['query', 'target', 'evalue', 'assembler'], dtype=str)
    m['run'] = run; m['src'] = p
    step1.append(m)
s1 = pd.concat(step1, ignore_index=True)
print('step-1 rows (40 runs):', len(s1), '| from rerun of', RUN36, ':', (s1['run'] == RUN36).sum())
key_s1 = set(zip(s1['run'], s1['assembler'], s1['query'], s1['target']))
assert len(key_s1) == len(s1), 'duplicate rows in step-1 tables'
c['step1_kept'] = [(r, a, o, t) in key_s1 for r, a, o, t in zip(c['run'], c['assembler'], c['orf_id'], c['top100_target'])]
# (a) every step-1 row is the own top100 hit of its ORF
n_match = c['step1_kept'].sum()
print('(a) step-1 rows that are the ORF\'s own first alnlen>=100 hit:', n_match, 'of', len(s1))
# (b) model reproduces?
mism = c[c['step1_kept'] != c['model_kept']]
print('(b) ORFs where keep-first-in-file-order disagrees with the step-1 table:', len(mism))
if len(mism):
    print(mism.groupby('run').size())
# winners per (bam_base, target)
w = c[c['step1_kept']][['bam_base', 'top100_target', 'orf_id', 'auth', 'top100_evalue']].rename(
    columns={'orf_id': 'step1_winner', 'auth': 'winner_auth', 'top100_evalue': 'winner_evalue'})
c = c.merge(w, on=['bam_base', 'top100_target'], how='left')
c['min_evalue_for_target'] = c.groupby(['bam_base', 'top100_target'])['top100_evalue'].transform('min')
c['n_orfs_for_target'] = c.groupby(['bam_base', 'top100_target'])['orf_id'].transform('size')
contested = c.drop_duplicates(['bam_base', 'top100_target'])
contested = contested[contested['n_orfs_for_target'] > 1]
worse = contested[contested['winner_evalue'] > contested['min_evalue_for_target']]
print('(c) (assembly, target) pairs hit by >1 ORF:', len(contested),
      '| kept ORF has a higher E-value than another ORF for the same target:', len(worse),
      f'({len(worse)/max(1,len(contested)):.1%})')
for run in [RUN36]:
    x = contested[contested['run'] == run]; y = worse[worse['run'] == run]
    print('   in', run, ':', len(x), 'contested,', len(y), 'not lowest E-value')
c.drop(columns=['model_kept']).to_csv('out/step1_candidates.tsv.gz', sep='\t', index=False, compression='gzip')
print('written out/step1_candidates.tsv.gz', len(c))
