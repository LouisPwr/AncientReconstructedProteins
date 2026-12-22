#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Logic unchanged.
"""The 2,004 modeled sequences = the ColabFold inputs colabfold/nr/inputSeqs/methan*_{mega,safe,unsafe}.faa.
For each: key (list, assembler, orf_id), sequence md5, number of PDB models in MODEL_OUT/<group>/<orf_id>/,
and the Foldseek status recorded last session (F3_recompute/models_2004.tsv: model used, clustered or not).
Output: out/modelled_2004.tsv
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os, glob, hashlib, csv
C = paths.RESULTS + '/colabfold/nr'
F3 = paths.FIRST_VERSION + '/F3_recompute/models_2004.tsv'
ASM = {'mega': 'megahit', 'safe': 'configSafe', 'unsafe': 'configUnsafe'}
f3 = {}
for r in csv.DictReader(open(F3), delimiter='\t'):
    f3[(r['group'], r['orf_id'])] = r
rows = []
for lst in ('methanogen', 'methanotroph'):
    for a in ('mega', 'safe', 'unsafe'):
        grp = f'{lst}_{a}'
        name, seq = None, []
        recs = []
        for line in open(f'{C}/inputSeqs/{grp}.faa'):
            line = line.rstrip('\n')
            if line.startswith('>'):
                if name: recs.append((name, ''.join(seq)))
                name, seq = line[1:].split()[0], []
            else: seq.append(line.strip())
        if name: recs.append((name, ''.join(seq)))
        for orf, s in recs:
            d = f'{C}/MODEL_OUT/{grp}/{orf}'
            pdbs = sorted(glob.glob(f'{d}/{orf}_unrelaxed*.pdb')) if os.path.isdir(d) else []
            r3 = f3.get((grp, orf), {})
            rows.append(dict(group=grp, list=lst, asm_short=a, assembler=ASM[a], orf_id=orf,
                             run=orf.split('_mh_')[0].split('_carpe_')[0], aa_len=len(s.rstrip('*')),
                             seq_md5=hashlib.md5(s.encode()).hexdigest(), n_pdb=len(pdbs),
                             f3_model=r3.get('model', ''), f3_clustered=r3.get('clustered', ''),
                             f3_excluded_185=r3.get('excluded_185', '')))
os.makedirs('out', exist_ok=True)
with open('out/modelled_2004.tsv', 'w') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
from collections import Counter
print('sequences', len(rows), Counter(r['group'] for r in rows))
print('unique (assembler, orf_id)', len({(r['assembler'], r['orf_id']) for r in rows}))
print('n_pdb distribution', Counter(r['n_pdb'] for r in rows))
print('not clustered in Foldseek', [(r['group'], r['orf_id']) for r in rows if r['f3_clustered'] != 'True'])
print('runs', len({r['run'] for r in rows}), Counter(r['run'] for r in rows).most_common(3))
