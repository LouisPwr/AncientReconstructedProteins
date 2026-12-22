#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# A second part, which compared the other 646 sequences with their original annotation, is left out.
"""s20f: after s20e (one eggNOG-mapper 2.1.12 run on all 663 selected sequences): write the rows of the 17 newly folded
sequences to eggnog_17/out/eggnog_17.emapper.{annotations,seed_orthologs,hits} (header and footer lines kept, a '## s20f:'
line appended at the end), the files that 05_structure_function uses as the annotation of the 17; on a rerun the existing
files are not overwritten but checked to be identical.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os

B = paths.WORK + '/03_selection/'
RUN = B + 'eggnog_17/run663_diamond2.1.11/'
OUT = B + 'eggnog_17/out/'
q17 = [l[1:].strip() for l in open(B + 'eggnog_17/input_17.fasta') if l.startswith('>')]
q646 = [l[1:].strip() for l in open(B + 'eggnog_17/validation_646/input_646.fasta') if l.startswith('>')]
assert len(q17) == 17 and len(q646) == 646 and not set(q17) & set(q646)

os.makedirs(OUT, exist_ok=True)
already = os.path.exists(OUT + 'eggnog_17.emapper.annotations')   # rerun: do not overwrite, check content instead
s17 = set(q17)
for ext in ('annotations', 'seed_orthologs', 'hits'):
    src = RUN + 'eggnog_663.emapper.' + ext
    lines = open(src).read().splitlines(keepends=True)
    head, body, foot = [], [], []
    for l in lines:
        if l.startswith('#'):
            (foot if body else head).append(l)
        else:
            body.append(l)
    keep = [l for l in body if l.split('\t', 1)[0] in s17]
    text = ''.join(head + keep + foot) + '## s20f: rows of the 17 newly folded sequences taken from %s\n' % src   # footer only: parsers skip 4 header lines
    if already:
        assert open(OUT + 'eggnog_17.emapper.' + ext).read() == text, 'existing eggnog_17/out/%s differs; not overwriting' % ext
    else:
        with open(OUT + 'eggnog_17.emapper.' + ext, 'w') as f:
            f.write(text)
    print(ext, 'rows in run:', len(body), '-> rows for the 17:', len(keep), '(queries:', len({l.split("\t", 1)[0] for l in keep}), ')')
