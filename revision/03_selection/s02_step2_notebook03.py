#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# The notebook is read from its copy in this repository; the functions called here are identical to those of the server notebook.
# Logic unchanged.
"""Step 2 (notebook 03 = server 02.AB_grouping_one_per_target.ipynb) WITHOUT the authentication filter.

grouped/KapK_merged.tsv (2025-03-03 21:25) was written by the version without the ancient filter, which is the version
in this repository (the last saved server notebook adds a filter line and writes groupedAncientOnly/ instead).
The function cell of the notebook is exec'd and only
  group_files -> merge_tsvs_for_group -> filter_lowest_evalue -> to_csv
are called (as for grouped/).

File order matters for E-value ties (idxmin keeps the first index): the KapK files are taken in os.listdir order of
the original merged/ folder (as group_files does), excluding all_KapK.tsv (written 2025-05-31, after grouped/), and
optionally with the merged file of one run replaced by a rerun file at the same position.

usage: s02_step2_notebook03.py OUT.tsv [RUN=REPLACEMENT_FILE]
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import json, os, sys, hashlib
NB = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'workflow', 'selection', 'notebooks', '02.AB_grouping_one_per_target.ipynb')
MERGED = paths.RESULTS + '/assembly-prokka-mmseqs-nr/merged'
out = os.path.abspath(sys.argv[1]); assert not out.startswith(_os.path.abspath(paths.PROJECT))   # never write into the project tree
repl = dict(a.split('=', 1) for a in sys.argv[2:])
nb = json.load(open(NB))
code = [''.join(c['source']) for c in nb['cells'] if c['cell_type'] == 'code']
print('notebook md5', hashlib.md5(open(NB, 'rb').read()).hexdigest(), flush=True)
g = {}
exec(code[0], g); exec(code[1], g)
groups = g['group_files'](MERGED)          # os.listdir order, as in the notebook
files = [f for f in groups['KapK'] if os.path.basename(f) != 'all_KapK.tsv']
assert len(files) == 40, len(files)
for run, newf in repl.items():
    i = files.index(os.path.join(MERGED, run + '_merged.tsv'))
    files[i] = os.path.abspath(newf)
for f in files: print('  ', f, flush=True)
merged_df = g['merge_tsvs_for_group'](files)
print('concatenated rows', len(merged_df), flush=True)
filtered_df = g['filter_lowest_evalue'](merged_df)
filtered_df.to_csv(out, sep="\t", index=False)
print('written', out, len(filtered_df), 'rows', flush=True)
