#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Session 2b: stage the selected model (highest pTM of 10, rule of notebook 07) of each of the 663 sequences of the
new set for Foldseek: 646 from the original run (F3_recompute/models_2004.tsv -> P3 colabfold/nr/MODEL_OUT, read only)
and 17 from colabfold_17 (s17). Writes symlinks foldseek_663/pdbs_663/<model>.pdb and foldseek_663/pdbs_17/<model>.pdb,
and foldseek_663/models_663.tsv (group, list, assembler, orf_id, model, qptm, qplddt, new17, pdb)."""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os, json, pandas as pd
P3MO = paths.RESULTS + '/colabfold/nr/MODEL_OUT'
F3 = paths.FIRST_VERSION + '/F3_recompute/'
A = {'configSafe': 'safe', 'configUnsafe': 'unsafe', 'megahit': 'mega'}
N = pd.read_csv('out/new_set.tsv', sep='\t')
N['group'] = N.list + '_' + N.assembler.map(A)
M = pd.read_csv(F3 + 'models_2004.tsv', sep='\t')[['group', 'orf_id', 'model', 'qptm', 'qplddt']]
X = N[['group', 'list', 'assembler', 'orf_id']].merge(M, on=['group', 'orf_id'], how='left', validate='1:1')
X['new17'] = X.model.isna()
S = pd.read_csv('out/s17_colabfold_17_summary.tsv', sep='\t').set_index(['group', 'orf_id'])
for i in X.index[X.new17]:
    k = (X.at[i, 'group'], X.at[i, 'orf_id'])
    X.loc[i, ['model', 'qptm', 'qplddt']] = [S.at[k, 'model'], S.at[k, 'qptm'], S.at[k, 'qplddt']]
X['pdb'] = [os.path.abspath(f'colabfold_17/MODEL_OUT/{g}/{o}/{m}.pdb') if n else f'{P3MO}/{g}/{o}/{m}.pdb'
            for g, o, m, n in zip(X.group, X.orf_id, X.model, X.new17)]
assert X.new17.sum() == 17 and len(X) == 663 and X.model.is_unique and all(os.path.isfile(p) for p in X.pdb)
for d, sub in [('foldseek_663/pdbs_663', X), ('foldseek_663/pdbs_17', X[X.new17])]:
    os.makedirs(d, exist_ok=True)
    for m, p in zip(sub.model, sub.pdb):
        l = f'{d}/{m}.pdb'
        if not os.path.islink(l): os.symlink(p, l)
X.to_csv('foldseek_663/models_663.tsv', sep='\t', index=False)
print('staged', len(X), 'models;', X.new17.sum(), 'new;', X.groupby('group').size().to_dict())
