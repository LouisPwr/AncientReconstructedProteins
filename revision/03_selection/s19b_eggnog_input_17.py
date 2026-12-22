#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Logic unchanged.
"""s19b: eggNOG-mapper input for the 17 newly folded sequences, built as the original input was.

The original eggNOG input (P3/.../mergedpdbs/pool_id/foldseek_fasta/all.fasta, 2,004 records) holds the
sequences of the selected models, with header '<mega|safe|unsafe>_<model name>'. Here the sequence is read
from the ATOM records of the selected model (residue order, three-letter -> one-letter). The conversion is
checked on all 646 already-modeled sequences of the 663: header and sequence must equal the all.fasta record.
Output: eggnog_17/input_17.fasta
Run: nice -n 19 python3 s19b_eggnog_input_17.py
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import pandas as pd

B = paths.WORK + '/03_selection/'
ALL = paths.RESULTS + '/foldseek/mergedpdbs/pool_id/foldseek_fasta/all.fasta'
AA = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', ILE='I', LEU='L',
          LYS='K', MET='M', PHE='F', PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V')


def pdb_seq(path):
    seq = []; last = None
    for l in open(path):
        if l.startswith('ATOM'):
            key = (l[21], l[22:27])
            if key != last:
                seq.append(AA.get(l[17:20], 'X')); last = key
    return ''.join(seq)


ref = {}; h = None
for l in open(ALL):
    l = l.rstrip('\n')
    if l.startswith('>'):
        h = l[1:]; ref[h] = []
    else:
        ref[h].append(l)
ref = {k: ''.join(v) for k, v in ref.items()}
M = pd.read_csv(B + 'foldseek_663/models_663.tsv', sep='\t')
short = {'megahit': 'mega', 'configSafe': 'safe', 'configUnsafe': 'unsafe'}
M['header'] = [short[a] + '_' + m for a, m in zip(M.assembler, M.model)]
old = M[~M.new17]
ok = sum(ref.get(h) == pdb_seq(p) for h, p in zip(old.header, old.pdb))
print('check on the 646 already-modelled: header found and sequence identical for', ok, 'of', len(old))
assert ok == len(old)
new = M[M.new17]
assert len(new) == 17 and not any(h in ref for h in new.header)
with open(B + 'eggnog_17/input_17.fasta', 'w') as f:
    for h, p in zip(new.header, new.pdb):
        f.write('>%s\n%s\n' % (h, pdb_seq(p)))
print('wrote', len(new), 'records; lengths', sorted(len(pdb_seq(p)) for p in new.pdb))
