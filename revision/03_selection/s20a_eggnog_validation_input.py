#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Logic unchanged.
"""s20a: validation input for the new eggNOG-mapper installation: the 646 already-modeled sequences of the 663,
copied verbatim (header and sequence) from the original eggNOG input P3/.../pool_id/foldseek_fasta/all.fasta.
Output: eggnog_17/validation_646/input_646.fasta
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import pandas as pd
B = paths.WORK + '/03_selection/'
ALL = paths.RESULTS + '/foldseek/mergedpdbs/pool_id/foldseek_fasta/all.fasta'
ref = {}; h = None
for l in open(ALL):
    l = l.rstrip('\n')
    if l.startswith('>'):
        h = l[1:]; ref[h] = []
    else:
        ref[h].append(l)
M = pd.read_csv(B + 'foldseek_663/models_663.tsv', sep='\t')
short = {'megahit': 'mega', 'configSafe': 'safe', 'configUnsafe': 'unsafe'}
hs = [short[a] + '_' + m for a, m, n in zip(M.assembler, M.model, M.new17) if not n]
assert len(hs) == 646 and all(x in ref for x in hs)
with open(B + 'eggnog_17/validation_646/input_646.fasta', 'w') as f:
    for x in hs:
        f.write('>%s\n%s\n' % (x, ''.join(ref[x])))
print('wrote', len(hs))
