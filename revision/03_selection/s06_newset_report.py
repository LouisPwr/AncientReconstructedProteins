#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Logic unchanged.
"""Task 1 report: the new set (step 4, exact key) by run and assembler, and its comparison with the 2,004 modeled.

Inputs : out/step4_exact/KapK_{methanogen,methanotroph}.tsv (s05 exact), out/modelled_2004.tsv (s00),
         the ORF protein sequences from assembly-prokka-mmseqs-nr/<run>.raw-derep.prokka.<cfg>.ancient.orf.faa
         (to confirm that a key in both sets is the same sequence that was modeled).
Outputs: out/new_set.tsv (one row per selected sequence), out/new_set_by_run_assembler.tsv,
         out/new_set_not_modelled.tsv, printed summary.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import csv, os, re, hashlib
from collections import Counter, defaultdict
R = paths.RESULTS + '/assembly-prokka-mmseqs-nr'
CFG = {'megahit': 'megahit.config0', 'configSafe': 'carpedeam.configSafe', 'configUnsafe': 'carpedeam.configUnsafe'}
SHORT = {'megahit': 'mega', 'configSafe': 'safe', 'configUnsafe': 'unsafe'}
RUN36 = '69_B2_100_L0_KapK-12-1-36_0'
new = []
for lst in ('methanogen', 'methanotroph'):
    with open(f'out/step4_exact/KapK_{lst}.tsv', newline='') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            r['list'] = lst; r['run'] = re.split(r'_(?:mh|carpe)_\d+_\d+$', r['query'])[0]
            new.append(r)
mod = {(r['assembler'], r['orf_id']): r for r in csv.DictReader(open('out/modelled_2004.tsv'), delimiter='\t')}
keys = [(r['assembler'], r['query']) for r in new]
assert len(set(keys)) == len(keys), 'an ORF occurs twice'
# sequences of the selected ORFs (only the needed faa files)
need = defaultdict(set)
for r in new: need[(r['run'], r['assembler'])].add(r['query'])
seqmd5 = {}
for (run, asm), ids in need.items():
    f = f'{R}/{run}.raw-derep.prokka.{CFG[asm]}.ancient.orf.faa'
    name, buf = None, []
    def flush():
        if name in ids: seqmd5[(asm, name)] = hashlib.md5(''.join(buf).encode()).hexdigest()
    for line in open(f):
        if line.startswith('>'):
            if name: flush()
            name, buf = line[1:].split()[0], []
        else: buf.append(line.strip())
    if name: flush()
out = []
for r in new:
    k = (r['assembler'], r['query']); m = mod.get(k)
    out.append(dict(list=r['list'], run=r['run'], assembler=r['assembler'], orf_id=r['query'], target=r['target'],
                    fident=r['fident'], alnlen=r['alnlen'], evalue=r['evalue'], bits=r['bits'], qcov=r['qcov'], tcov=r['tcov'],
                    in_modelled_2004=m is not None, modelled_group=m['group'] if m else '',
                    same_list_as_modelled=(m is not None and m['list'] == r['list']),
                    same_sequence_as_modelled=(m is not None and m['seq_md5'] == seqmd5.get(k)),
                    n_model_pdb=m['n_pdb'] if m else 0,
                    clustered_in_foldseek=m['f3_clustered'] if m else '',
                    was_in_old_185=m['f3_excluded_185'] if m else ''))
os.makedirs('out', exist_ok=True)
with open('out/new_set.tsv', 'w') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter='\t'); w.writeheader(); w.writerows(out)
print('new set:', len(out), Counter(r['list'] for r in out))
print('by list x assembler:', sorted(Counter((r['list'], SHORT[r['assembler']]) for r in out).items()))
by = Counter((r['run'], r['assembler']) for r in out)
runs = sorted({r['run'] for r in out}, key=lambda x: -sum(v for (a, b), v in by.items() if a == x))
with open('out/new_set_by_run_assembler.tsv', 'w') as fh:
    fh.write('run\tmegahit\tconfigSafe\tconfigUnsafe\ttotal\torig_2004_total\n')
    o2004 = Counter(r['run'] for r in mod.values())
    for run in runs:
        v = [by.get((run, a), 0) for a in ('megahit', 'configSafe', 'configUnsafe')]
        fh.write(f'{run}\t' + '\t'.join(map(str, v)) + f'\t{sum(v)}\t{o2004.get(run, 0)}\n')
    v = [sum(by[(x, a)] for x in runs) for a in ('megahit', 'configSafe', 'configUnsafe')]
    fh.write('TOTAL\t' + '\t'.join(map(str, v)) + f'\t{sum(v)}\t{len(mod)}\n')
print(open('out/new_set_by_run_assembler.tsv').read())
print('runs contributing:', len(runs), '| from', RUN36, ':', sum(1 for r in out if r['run'] == RUN36), '(originally', sum(1 for r in mod.values() if r['run'] == RUN36), ')')
notm = [r for r in out if not r['in_modelled_2004']]
print('in the 2,004 (same assembler + ORF id):', len(out) - len(notm), '| NOT modelled:', len(notm))
print('in 2,004 but under the other list:', sum(1 for r in out if r['in_modelled_2004'] and not r['same_list_as_modelled']))
print('in 2,004, same sequence md5 as the ColabFold input:', sum(1 for r in out if r['same_sequence_as_modelled']))
print('selected sequences without a clustered Foldseek model (overwritten file):',
      [(r['assembler'], r['orf_id']) for r in out if r['in_modelled_2004'] and r['clustered_in_foldseek'] != 'True'])
print('selected sequences that were among the old 185:', sum(1 for r in out if r['was_in_old_185'] == 'True'))
with open('out/new_set_not_modelled.tsv', 'w') as fh:
    if notm:
        w = csv.DictWriter(fh, fieldnames=list(notm[0]), delimiter='\t'); w.writeheader(); w.writerows(notm)
print('not modelled by run x assembler:', sorted(Counter((r['run'], r['assembler']) for r in notm).items()))
