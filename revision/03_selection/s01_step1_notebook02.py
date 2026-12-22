#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# The notebook is read from its copy in this repository (the code cells that are executed are identical to the server notebook; the copy only adds comments).
# Logic unchanged.
"""Step 1 (notebook 02) rerun with the CURRENT notebook code, executed verbatim.

The function cells (imports + cell 1) are read from the server notebook
  $ANCPROT_PROJECT/scripts/02.AA_merge_uniqeTarget_per_assembler.ipynb
(identical in its function cells to the public repo's 02_merge_unique_target_per_assembler.ipynb;
only the dir_in/dir_out lines differ) and exec'd unchanged. Only the input/output folders are set here.

usage: s01_step1_notebook02.py OUTDIR RUN [RUN ...]
Writes OUTDIR/<RUN>_merged.tsv and OUTDIR/<RUN>_mapping.tsv.gz exactly as the notebook would.
Never writes into the server tree.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import json, os, sys, hashlib
NB = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'workflow', 'selection', 'notebooks', '02.AA_merge_uniqeTarget_per_assembler.ipynb')
R = paths.RESULTS + '/assembly-prokka-mmseqs-nr'
outdir = os.path.abspath(sys.argv[1]); runs = sys.argv[2:]
assert not outdir.startswith(_os.path.abspath(paths.PROJECT))   # never write into the project tree
nb = json.load(open(NB))
code = [''.join(c['source']) for c in nb['cells'] if c['cell_type'] == 'code']
print('notebook md5', hashlib.md5(open(NB, 'rb').read()).hexdigest(), flush=True)
g = {}
exec(code[0], g)   # imports
exec(code[1], g)   # process_tsv_file, group_files_by_sample, merge_grouped_results, process_tsv_directory
os.makedirs(outdir, exist_ok=True)
groups = g['group_files_by_sample'](R)
for run in runs:
    fg = groups[run]
    print(run, 'input files:', *[os.path.basename(f) for f in fg], sep='\n  ', flush=True)
    assert len(fg) <= 3
    g['merge_grouped_results'](fg, outdir)
