#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Logic unchanged.
"""Session 2: extract the protein sequences of the 17 unmodeled sequences of the new set (out/new_set_not_modelled.tsv)
from the ORF protein files that were searched against nr (data/results/assembly-prokka-mmseqs-nr/<run>.raw-derep.prokka.<asm>.ancient.orf.faa, read only).
Outputs: out/s15_unmodelled_17.faa (header = run|assembler|orf_id|list|target), out/s15_unmodelled_17.tsv (length,
identical copies among the 17, nr description of the matched target). Nothing is folded."""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import pandas as pd, hashlib
P = paths.RESULTS
ASM = {'configSafe': 'carpedeam.configSafe', 'configUnsafe': 'carpedeam.configUnsafe', 'megahit': 'megahit.config0'}
nm = pd.read_csv('out/new_set_not_modelled.tsv', sep='\t')
# nr descriptions from the two lists
desc = {}
for lst in ['methanogen', 'methanotroph']:
    want = set(nm.loc[nm.list == lst, 'target'])
    with open(f'{P}/pathwayIDs/{lst}_ids_nr.csv', 'rb') as fh:
        for line in fh:
            for part in line.replace(b'\x00', b'').decode('utf-8', 'replace').split('\x01'):
                p = part.strip(); a = p.split(' ')[0]
                if a in want and a not in desc: desc[a] = p[len(a) + 1:]
seqs = []
for _, r in nm.iterrows():
    f = f'{P}/assembly-prokka-mmseqs-nr/{r.run}.raw-derep.prokka.{ASM[r.assembler]}.ancient.orf.faa'
    s, take = [], False
    with open(f) as fh:
        for line in fh:
            if line.startswith('>'):
                if take: break
                take = line[1:].split()[0] == r.orf_id
            elif take: s.append(line.strip())
    s = ''.join(s).rstrip('*')
    assert s, (r.orf_id, f)
    seqs.append(s)
nm['length_aa'] = [len(s) for s in seqs]
nm['md5'] = [hashlib.md5(s.encode()).hexdigest()[:10] for s in seqs]
nm['n_identical_in_17'] = nm.groupby('md5')['md5'].transform('size')
nm['target_description'] = nm.target.map(desc)
with open('out/s15_unmodelled_17.faa', 'w') as fo:
    for (_, r), s in zip(nm.iterrows(), seqs):
        fo.write(f'>{r.orf_id}|{r.assembler}|{r.list}|{r.target}\n{s}\n')
cols = ['list', 'run', 'assembler', 'orf_id', 'target', 'target_description', 'fident', 'alnlen', 'evalue', 'length_aa', 'md5', 'n_identical_in_17']
nm[cols].to_csv('out/s15_unmodelled_17.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
print(nm[['list', 'assembler', 'target', 'target_description', 'fident', 'length_aa', 'n_identical_in_17']].to_string())
print('total residues', sum(nm.length_aa), '| unique sequences', nm.md5.nunique(), '| length range', nm.length_aa.min(), '-', nm.length_aa.max())
# Consistency check of the source: the same extraction reproduces the ColabFold input of modeled sequences.
inp = {}
for g in ['methanogen_safe', 'methanogen_unsafe', 'methanogen_mega']:
    name = None
    for line in open(f'{P}/colabfold/nr/inputSeqs/{g}.faa'):
        if line.startswith('>'): name = (g, line[1:].split()[0]); inp[name] = ''
        else: inp[name] += line.strip()
gmap = {'methanogen_safe': 'configSafe', 'methanogen_unsafe': 'configUnsafe', 'methanogen_mega': 'megahit'}
import itertools
ok = n = 0
for (g, oid), s in itertools.islice(((k, v) for k, v in inp.items()), 0, None, 200):
    run = oid.rsplit('_carpe_', 1)[0] if '_carpe_' in oid else oid.rsplit('_mh_', 1)[0]
    f = f'{P}/assembly-prokka-mmseqs-nr/{run}.raw-derep.prokka.{ASM[gmap[g]]}.ancient.orf.faa'
    t, take = [], False
    with open(f) as fh:
        for line in fh:
            if line.startswith('>'):
                if take: break
                take = line[1:].split()[0] == oid
            elif take: t.append(line.strip())
    n += 1; ok += ''.join(t).rstrip('*') == s.rstrip('*')
print(f'source check: {ok} of {n} sampled ColabFold inputs reproduced exactly from ancient.orf.faa')
