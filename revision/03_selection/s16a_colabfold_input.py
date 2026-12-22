#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Logic unchanged.
"""Session 2b: ColabFold input for the 17 unmodeled sequences of the new set, in the same format as the original
ColabFold inputs (data/results/colabfold/nr/inputSeqs/*.faa): records copied verbatim from the ORF files that were
searched (assembly-prokka-mmseqs-nr/<run>.raw-derep.prokka.<asm>.ancient.orf.faa), i.e. with the trailing '*' and the
original line wrapping, header reduced to the ORF identifier.
Outputs: colabfold_17/inputSeqs/unmodelled_17.faa and colabfold_17/inputSeqs/groups.tsv (orf_id -> group as in the
original MODEL_OUT layout: methanogen_safe, methanogen_unsafe, methanogen_mega, methanotroph_safe, ...)."""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import pandas as pd
P = paths.RESULTS
ASM = {'configSafe': 'carpedeam.configSafe', 'configUnsafe': 'carpedeam.configUnsafe', 'megahit': 'megahit.config0'}
GRP = {'configSafe': 'safe', 'configUnsafe': 'unsafe', 'megahit': 'mega'}
nm = pd.read_csv('out/new_set_not_modelled.tsv', sep='\t')
assert len(nm) == 17 and nm.orf_id.is_unique
recs, groups = [], []
for _, r in nm.iterrows():
    f = f'{P}/assembly-prokka-mmseqs-nr/{r.run}.raw-derep.prokka.{ASM[r.assembler]}.ancient.orf.faa'
    lines, take = [], False
    with open(f) as fh:
        for line in fh:
            if line.startswith('>'):
                if take: break
                take = line[1:].split()[0] == r.orf_id
            elif take: lines.append(line)
    assert lines and lines[-1].rstrip().endswith('*'), r.orf_id
    recs.append(f'>{r.orf_id}\n' + ''.join(lines))
    groups.append((r.orf_id, f'{r.list}_{GRP[r.assembler]}'))
open('colabfold_17/inputSeqs/unmodelled_17.faa', 'w').write(''.join(recs))
pd.DataFrame(groups, columns=['orf_id', 'group']).to_csv('colabfold_17/inputSeqs/groups.tsv', sep='\t', index=False)
print(pd.DataFrame(groups, columns=['orf_id', 'group']).group.value_counts().to_string())
