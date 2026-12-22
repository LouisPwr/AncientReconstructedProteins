#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Stage the selected model of each of the 661 sequences for Foldseek.

Adapted from S2_selection_rerun/scripts/s18a_stage_663_models.py (GBE revision session 2) on 2026-12-20.
What changed: the models are not chosen again; the rows of the 661 (key assembler, orf_id of S3 core/set_661.tsv) are
taken from S2 foldseek_663/models_663.tsv (the model with the highest pTM of 10, chosen in session 2 by the rule of
notebook 07), and symlinks to the same PDB files are written to S3 core/foldseek_661/pdbs_661/<model>.pdb.
No pdbs_17 folder (the AFDB search of the 17 is not repeated; their hits are unchanged).
Outputs: S3 core/foldseek_661/models_661.tsv (columns of models_663.tsv), foldseek_661/pdbs_661/ (661 symlinks)
Run: nice -n 19 ionice -c 3 python3 -I stage_661_models.py
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os
import pandas as pd

S2 = paths.WORK + '/03_selection/'
S3 = paths.WORK + '/03_selection/661/'
D = S3 + 'foldseek_661/'
M = pd.read_csv(S2 + 'foldseek_663/models_663.tsv', sep='\t')
N = pd.read_csv(S3 + 'set_661.tsv', sep='\t')
keep = set(zip(N.assembler, N.orf_id))
X = M[[k in keep for k in zip(M.assembler, M.orf_id)]].copy()
assert len(M) == 663 and len(X) == 661 and X.model.is_unique
assert all(os.path.isfile(p) for p in X.pdb)
# the 663 symlinks and the 661 symlinks must point to the same files
for m, p in zip(X.model, X.pdb):
    assert os.path.realpath(S2 + f'foldseek_663/pdbs_663/{m}.pdb') == os.path.realpath(p)
os.makedirs(D + 'pdbs_661', exist_ok=True)
for m, p in zip(X.model, X.pdb):
    l = D + f'pdbs_661/{m}.pdb'
    if not os.path.islink(l):
        os.symlink(p, l)
    assert os.path.realpath(l) == os.path.realpath(p)
assert len(os.listdir(D + 'pdbs_661')) == 661
X.to_csv(D + 'models_661.tsv', sep='\t', index=False)
print('staged', len(X), 'models;', int(X.new17.sum()), 'folded separately;', X.groupby('group').size().to_dict())
print('removed from the 663:', M.loc[[k not in keep for k in zip(M.assembler, M.orf_id)], 'model'].tolist())
