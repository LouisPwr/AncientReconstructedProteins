#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Task 3: per-ORF damage of the new set.

Criterion (report only, not applied): C->T above 0.05 at any of the first five positions from the 5' end, computed on
the ORF's own reads (A1 orf_table_kapk.tsv.gz: CT5_1..CT5_5 from the paper's bam2prof re-run with -length 25 on the
ORF-mapping BAM; for the few ORFs without a 25-position file, positions 1-5 come from the March 2025 per-ORF profile).
This is the same rule as for the clusters (any value > 0.05 in the stored 5' weighted profile), applied to one ORF.
Output: out/task3_perorf_damage.tsv (all 663), out/task3_fail.tsv (the ORFs that fail), printed summary.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import pandas as pd
A1 = paths.WORK + '/01_perorf_damage/orf_table_kapk.tsv.gz'
CFG = {'megahit': 'megahit.config0', 'configSafe': 'carpedeam.configSafe', 'configUnsafe': 'carpedeam.configUnsafe'}
cols = ['bam_base', 'orf_id', 'n_idx', 'k3_best', 'k3_best_post', 'ancient_own_config', 'CT5_1', 'CT5_2', 'CT5_3', 'CT5_4', 'CT5_5',
        'GA3_1', 'CT5_1to5_max', 'profile_source', 'has_pos1to5']
t = pd.read_csv(A1, sep='\t', usecols=cols)
ns = pd.read_csv('out/new_set.tsv', sep='\t')
ns['bam_base'] = ns['run'] + '.raw-derep.mapping.' + ns['assembler'].map(CFG)
d = ns.merge(t, on=['bam_base', 'orf_id'], how='left', validate='1:1')
assert d['ancient_own_config'].astype(str).eq('True').all()
d['has_pos1to5'] = d['has_pos1to5'].astype(str) == 'True'
print('new set', len(d), '| with positions 1-5 on own reads:', int(d.has_pos1to5.sum()), '| profile source:', d.profile_source.value_counts().to_dict())
d['ct_max_1to5'] = d[['CT5_1', 'CT5_2', 'CT5_3', 'CT5_4', 'CT5_5']].max(axis=1)
assert (abs(d['ct_max_1to5'] - d['CT5_1to5_max']) < 1e-12).all()
d['perorf_pass'] = d['ct_max_1to5'] > 0.05
f = d[d.has_pos1to5 & ~d.perorf_pass]
print('fail the per-ORF criterion:', len(f), f'({len(f)/len(d):.1%})', '| pass:', int(d.perorf_pass.sum()))
print('  by assembler:', f.assembler.value_counts().to_dict(), '| by run:', f.run.value_counts().to_dict())
print('  of the failing, not modelled:', int((~f.in_modelled_2004).sum()))
print('median CT5_1 (all 663):', round(d.CT5_1.median(), 3), '| IQR', round(d.CT5_1.quantile(.25), 3), '-', round(d.CT5_1.quantile(.75), 3))
print('read count of failing ORFs: min', f.n_idx.min(), 'median', f.n_idx.median(), 'max', f.n_idx.max())
keep = ['list', 'run', 'assembler', 'orf_id', 'n_idx', 'CT5_1', 'CT5_2', 'CT5_3', 'CT5_4', 'CT5_5', 'ct_max_1to5', 'GA3_1',
        'k3_best', 'k3_best_post', 'perorf_pass', 'profile_source', 'in_modelled_2004', 'target', 'fident']
d[keep].rename(columns={'n_idx': 'n_reads'}).to_csv('out/task3_perorf_damage.tsv', sep='\t', index=False)
f[keep].rename(columns={'n_idx': 'n_reads'}).sort_values(['run', 'assembler', 'orf_id']).to_csv('out/task3_fail.tsv', sep='\t', index=False)
print(f[['run', 'assembler', 'orf_id', 'n_idx', 'ct_max_1to5', 'CT5_1']].sort_values(['run', 'assembler']).to_string(index=False))
