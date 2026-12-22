#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Bug 2: classify the rows/ORFs that the original substring test (notebook 04: `query in SampleName` for any
SampleName of ancient_orfs_min100.tsv) lets through.
  own        : (run, assembler, ORF id) authenticated in its own assembly (correct)
  other_mode : not authenticated in its own assembly, but the identical ORF id is authenticated in the other
               CarpeDeam mode of the same run (identifier collision; 'the 185' in the published set)
  prefix     : neither; the query only occurs inside a longer authenticated identifier (e.g. ..._1 inside ..._12_n150)
Applied to (a) the published step-4 output grouped/pathways/ancientMin100/KapK_*.tsv (2,004 ORFs) and
(b) the substring variant on the rerun inputs (out/step4_substring/KapK_*.tsv).
Output: out/bug2_substring_classes.tsv (one row per ORF per set), printed summary.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import csv, re, bisect
from collections import Counter
ANC = paths.RESULTS + '/other-evals/ancientness/ancient_orfs_min100.tsv'
PUB = paths.RESULTS + '/assembly-prokka-mmseqs-nr/merged/grouped/pathways/ancientMin100'
CFG = {'megahit.config0': 'megahit', 'carpedeam.configSafe': 'configSafe', 'carpedeam.configUnsafe': 'configUnsafe'}
own, ids_any, names = set(), set(), []
with open(ANC, newline='') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        names.append(r['SampleName'])
        m = re.match(r'^(.+)\.raw-derep\.mapping\.(megahit\.config0|carpedeam\.configSafe|carpedeam\.configUnsafe)\.sorted_clustersMin100$', r['Subdir'])
        orf = re.sub(r'_n\d+$', '', r['SampleName'])
        ids_any.add(orf)
        if m and 'KapK' in m.group(1): own.add((m.group(1), CFG[m.group(2)], orf))
names.sort()
def substring_hit(q):           # exact emulation of any(q in s for s in names) for these IDs (all start with the run name)
    i = bisect.bisect_left(names, q)
    hit = i < len(names) and names[i].startswith(q)
    return hit
def classify(run, asm, q):
    if (run, asm, q) in own: return 'own'
    if q in ids_any: return 'other_mode'
    return 'prefix' if substring_hit(q) else 'NOT_PASSING'
out = []
for setname, d in (('published_2004', PUB), ('rerun_substring', 'out/step4_substring')):
    seen = {}
    for lst in ('methanogen', 'methanotroph'):
        with open(f'{d}/KapK_{lst}.tsv', newline='') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                q = r['query']; run = re.split(r'_(?:mh|carpe)_\d+_\d+$', q)[0]
                k = (lst, r['assembler'], q)
                if k not in seen:
                    cl = classify(run, r['assembler'], q)
                    # for 'prefix', record which longer identifiers contain it
                    longer = ''
                    if cl == 'prefix':
                        i = bisect.bisect_left(names, q); L = []
                        while i < len(names) and names[i].startswith(q): L.append(names[i]); i += 1
                        longer = ','.join(L)
                    seen[k] = dict(set=setname, list=lst, run=run, assembler=r['assembler'], orf_id=q, cls=cl, longer_ids=longer)
    out += list(seen.values())
    c = Counter(v['cls'] for v in seen.values())
    print(setname, 'ORFs:', len(seen), dict(c), '| other_mode by assembler:',
          dict(Counter(v['assembler'] for v in seen.values() if v['cls'] == 'other_mode')))
    pre = [v for v in seen.values() if v['cls'] == 'prefix']
    for v in pre: print('   prefix:', v['assembler'], v['orf_id'], '<-', v['longer_ids'])
# also: does any 'own' or 'other_mode' ORF additionally have a longer identifier that contains it?
both = 0
for v in out:
    if v['cls'] in ('own', 'other_mode'):
        i = bisect.bisect_left(names, v['orf_id'])
        while i < len(names) and names[i].startswith(v['orf_id']):
            if re.sub(r'_n\d+$', '', names[i]) != v['orf_id']: both += 1; break
            i += 1
print('ORFs (both sets) that pass exactly AND are also contained in a longer authenticated identifier:', both)
with open('out/bug2_substring_classes.tsv', 'w') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter='\t'); w.writeheader(); w.writerows(out)
