#!/usr/bin/env python3
# Deposit note: replaces 04_kegg_completeness_661.py, which used our re-implementation of the tool and is not deposited.
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# LOGIC CHANGE: step 4 is rewritten: completeness, matching and missing KOs come from kegg-pathways-completeness 1.3.0 (give_completeness) instead of the re-implementation; see the docstring for every difference.
"""f3_661, step 4: KEGG module completeness for the 661 pooled KO list, computed with kegg-pathways-completeness 1.3.0.

DEPOSIT VERSION (re-pointed to the tool). As run in the analysis, this step (04_kegg_completeness_661.py) computed the
values with our own re-implementation of the tool's algorithm, validated against the tool's output. The deposit does
not contain the re-implementation: this step calls the tool itself, with the call recorded when the tool was run on
the 661 (kegg-pathways-completeness 1.3.0, bundled module data, no -w/-p/-m; cwd = the folder of the list):
    give_completeness -l <KO list> -o <outdir> -r <prefix>
On the 661 list, tool and re-implementation give the same completeness and the same matching KOs for all 118 modules;
the missing KOs differ for M00176, M00849 and M00880 (equally scoring paths; the tool's are kept here, as in Table S3).
What changed against 04_kegg_completeness_661.py:
  - completeness, matching KOs and missing KOs of the pooled list (KO_list_661.csv) and of the cluster representatives
    (KO_list_reps_661.csv) come from two tool runs (outputs in OUT/kegg_tool/<run>/);
  - validation: the same call on the original pooled list (KO_list.csv of the first version) must reproduce the
    original tool output methane_pathways.tsv byte for byte (replaces the two re-implementation checks);
  - module definitions: from the tool's bundled all_pathways.txt (string-identical to the 118 definitions used before);
  - columns reimpl_original_all2004 and completeness_F3_corrected (re-implementation values) are no longer written;
  - the outside-118 check uses the tool output: every module the tool reports above 0 for the 661 must be among the
    118 (the tool evaluates all bundled modules); KOs_outside_118_definitions.tsv is no longer written.
Inputs : KO_list_661<SUF>.csv, KO_list_reps_661<SUF>.csv (step 3); methane_pathways.tsv and KO_list.csv of the
         first version (eggnog/results/ of the workflow results); the tool in $ANCPROT_KPC_ENV.
Outputs: kegg_completeness_661<SUF>.tsv (read by steps 5 and 6 and by build_table_s3_661.py), kegg_tool/<run>/ (raw tool
         output), logs/04_kegg_completeness_661.log, logs/04_tool_<run>.log.
Run: python3 -I 04_kegg_completeness_tool_661.py   (environment envs/anaconda_2025_12.yml; the tool runs in its own
     environment, envs/kpc_1.3.0.yml)
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import filecmp
import glob
import os
import shutil
import subprocess
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from f3common import *

say = Logger(f'04_kegg_completeness_{TAG}.log')
say(EGG_STATE)
GIVE = paths.KPC_ENV + '/bin/give_completeness'
DEFS = glob.glob(paths.KPC_ENV + '/lib/python3*/site-packages/kegg_pathways_completeness/pathways_data/all_pathways.txt')
if len(DEFS) != 1:
    sys.exit('STOP: the bundled all_pathways.txt of kegg-pathways-completeness was not found once in $ANCPROT_KPC_ENV')
TOOLD = OUT + 'kegg_tool/'
os.makedirs(TOOLD, exist_ok=True)
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')


def tool(name, ko_list, prefix):
    """One give_completeness run (cwd = folder of the list); returns the output table path."""
    outdir = TOOLD + name
    cmd = [GIVE, '-l', os.path.basename(ko_list), '-o', outdir, '-r', prefix]
    p = subprocess.run(cmd, cwd=os.path.dirname(os.path.abspath(ko_list)), env=ENV, capture_output=True, text=True)
    with open(LOGD + f'04_tool_{name}.log', 'w') as lg:
        lg.write(f'# cwd {os.path.dirname(os.path.abspath(ko_list))}\n' + ' '.join(cmd) + '\n' + p.stdout + p.stderr +
                 f'\nexit code {p.returncode}\n')
    if p.returncode != 0:
        say(f'STOP: tool run {name} failed (exit {p.returncode}); see logs/04_tool_{name}.log'); sys.exit(1)
    return f'{outdir}/{prefix}_pathways.tsv'


defs = {}
for line in open(DEFS[0]):
    if ':' in line:
        m, d = line.rstrip('\n').split(':', 1); defs[m] = d.strip()
say('module definitions (tool v1.3.0, bundled):', len(defs))
K = pd.read_csv(KEGG, sep='\t')
if not say.check('the 118 modules of methane_pathways.tsv all have a bundled definition',
                 len(K) == 118 and set(K.module_accession) <= set(defs), len(K)):
    sys.exit(1)

# validation: the same call on the original pooled list reproduces the original tool output byte for byte
# (run on a copy of KO_list.csv, so that nothing is written next to the workflow results)
os.makedirs(TOOLD + 'first_version_input', exist_ok=True)
shutil.copyfile(KOLIST_ORIG, TOOLD + 'first_version_input/KO_list.csv')
v1 = tool('first_version', TOOLD + 'first_version_input/KO_list.csv', 'methane')
if not say.check('tool on the original pooled list KO_list.csv reproduces methane_pathways.tsv byte for byte',
                 filecmp.cmp(v1, KEGG, shallow=False)):
    say('STOP: the tool does not reproduce the original output'); sys.exit(1)

# the selected set: pooled list and cluster representatives
L = {TAG: OUT + f'KO_list_{TAG}{SUF}.csv', f'reps_{TAG}': OUT + f'KO_list_reps_{TAG}{SUF}.csv'}
res = {}
for k, fn in L.items():
    out = tool(k, fn, f'kegg_{k}')
    res[k] = pd.read_csv(out, sep='\t', dtype=str, keep_default_na=False).set_index('module_accession')
    say(f'tool run {k}: {len(res[k])} modules > 0 -> {out}')


def val(k, m):
    t = res[k]
    if m in t.index:
        return round(float(t.loc[m, 'completeness']), 2), t.loc[m, 'matching_ko'], t.loc[m, 'missing_ko']
    return 0.0, '', ''      # the tool writes only modules with completeness > 0


rows = []
for r in K.itertuples():
    m = r.module_accession
    d = dict(module=m, pathway_name=r.pathway_name, pathway_class_full=r.pathway_class, definition=defs[m],
             completeness_original_tool=r.completeness, matching_ko_original_tool='' if pd.isna(r.matching_ko) else r.matching_ko)
    for k in L:
        c, mk, ms = val(k, m)
        d[f'completeness_{k}'] = c
        d[f'matching_ko_{k}'] = mk
        d[f'missing_ko_{k}'] = ms
    d[f'delta_{TAG}_vs_original'] = round(d[f'completeness_{TAG}'] - r.completeness, 2)
    rows.append(d)
T = pd.DataFrame(rows)
T.to_csv(OUT + f'kegg_completeness_{TAG}{SUF}.tsv', sep='\t', index=False)
cT, dT, cR = T[f'completeness_{TAG}'], T[f'delta_{TAG}_vs_original'], T[f'completeness_reps_{TAG}']
say('modules', len(T), f'| completeness_{TAG} > 0:', int((cT > 0).sum()),
    '| unchanged vs original:', int((dT == 0).sum()),
    '| lower:', int((dT < 0).sum()), '| higher:', int((dT > 0).sum()),
    '| fallen to 0:', int(((cT == 0) & (T.completeness_original_tool > 0)).sum()))
say(f'reps_{TAG} vs pooled {TAG}: modules with a different value:', int((cR != cT).sum()))

# outside-118 check on the tool output
outside = sorted(set(res[TAG].index) - set(K.module_accession))
say.check(f'every module the tool reports above 0 for the {TAG} is among the 118', not outside, ','.join(outside))
say('done')
