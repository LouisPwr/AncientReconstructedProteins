#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Logic unchanged.
"""Session 2b: choose the model of each of the 17 newly folded sequences with the rule of the original run
(notebook 07_colab_fold.ipynb: the model with the highest pTM among the 10 score files, strict '>' in directory order)
and summarize them like the 2,004 (F3_recompute/scripts/01_build_tables.py: mean pLDDT = all-atom mean of the
B-factor column, notebook 08 extract_avg_plddt).
Outputs: colabfold_17/colabfold_results_17.json (same layout as the original colabfold_results json:
{group: {orf_id: [best_file, pdb_path, best_ptm]}}), out/s17_colabfold_17_summary.tsv; prints a comparison with the 646
already-modeled sequences of the new set (F3_recompute/models_2004.tsv)."""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os, json
import numpy as np, pandas as pd
B = 'colabfold_17/MODEL_OUT'
F3 = paths.FIRST_VERSION + '/F3_recompute/'
def mean_bfactor(path):
    s = 0.0; n = 0
    with open(path) as f:
        for l in f:
            if l.startswith('ATOM'):
                try: s += float(l[60:66].strip()); n += 1
                except ValueError: pass
    return s / n if n else np.nan
res, rows = {}, []
for g in sorted(os.listdir(B)):
    res[g] = {}
    with os.scandir(f'{B}/{g}') as es:
        for e in es:
            if not e.is_dir(): continue
            best, bf = -float('inf'), None
            with os.scandir(e.path) as fs:
                for f in fs:
                    if f.is_file() and f.name.endswith('.json') and 'seed' in f.name:
                        p = json.load(open(f.path)).get('ptm')
                        if p is not None and p > best: best, bf = p, f.name[:-5]
            pdb = os.path.join(e.path, bf.replace('scores', 'unrelaxed') + '.pdb')
            res[g][e.name] = [bf, os.path.abspath(pdb), best]
            r1 = [x for x in os.listdir(e.path) if 'scores_rank_001' in x][0]
            rows.append(dict(group=g, orf_id=e.name, model=os.path.basename(pdb)[:-4], qptm=best,
                             qplddt=round(mean_bfactor(pdb), 2), length=None,
                             rank001_plddt=round(float(np.mean(json.load(open(f'{e.path}/{r1}'))['plddt'])), 2)))
json.dump(res, open('colabfold_17/colabfold_results_17.json', 'w'), indent=1)
S = pd.DataFrame(rows).sort_values(['group', 'orf_id'])
seq = {}
for l in open('colabfold_17/inputSeqs/unmodelled_17.faa'):
    if l.startswith('>'): k = l[1:].strip(); seq[k] = ''
    else: seq[k] += l.strip()
S['length'] = S.orf_id.map(lambda o: len(seq[o].rstrip('*')))
S.to_csv('out/s17_colabfold_17_summary.tsv', sep='\t', index=False)
pd.set_option('display.width', 220)
print(S.assign(orf=S.orf_id.str.replace(r'^.*KapK-12-1-', '', regex=True)).drop(columns=['orf_id', 'model']).to_string(index=False))
M = pd.read_csv(F3 + 'models_2004.tsv', sep='\t')
N = pd.read_csv('out/new_set.tsv', sep='\t')
grp = N.list + '_' + N.assembler.map({'configSafe': 'safe', 'configUnsafe': 'unsafe', 'megahit': 'mega'})
key = set(zip(grp, N.orf_id))
M646 = M[[k in key for k in zip(M.group, M.orf_id)]]
print('\nalready modelled sequences of the new set found in models_2004.tsv:', len(M646))
def stats(q, p):
    return f'n={len(q)}  median pTM {np.median(p):.2f}  pTM>=0.8 {np.mean(np.array(p) >= 0.8)*100:.0f}%  pTM>=0.5 {np.mean(np.array(p) >= 0.5)*100:.0f}%  median pLDDT {np.median(q):.1f}  pLDDT>=90 {np.mean(np.array(q) >= 90)*100:.0f}%'
print('646 :', stats(M646.qplddt.values, M646.qptm.values))
print('17  :', stats(S.qplddt.values, S.qptm.values))
