#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""s20d: compare probe runs (s20c) with the original eggNOG output: per version, number of probe queries with
identical seed_ortholog, score, evalue and KEGG_ko, and identical in every column."""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import sys, pandas as pd
B = paths.WORK + '/03_selection/'
ORIG = paths.RESULTS + '/eggnog/results/eggnog_output.emapper.annotations'
def rd(p):
    d = pd.read_csv(p, sep='\t', skiprows=4, dtype=str); d = d[~d['#query'].astype(str).str.startswith('##')]
    return d.set_index('#query')
o = rd(ORIG)
q = [l[1:].strip() for l in open(B + 'eggnog_17/diamond_probe/probe.fasta') if l.startswith('>')]
for v in sys.argv[1:]:
    n = rd(B + f'eggnog_17/diamond_probe/v{v}/probe.emapper.annotations')
    qq = [x for x in q if x in o.index and x in n.index]
    res = {c: sum(o.at[x, c] == n.at[x, c] or (pd.isna(o.at[x, c]) and pd.isna(n.at[x, c])) for x in qq) for c in o.columns}
    allc = sum(all(o.at[x, c] == n.at[x, c] or (pd.isna(o.at[x, c]) and pd.isna(n.at[x, c])) for c in o.columns) for x in qq)
    print(f'diamond {v}: annotated {len(n)} of {len(q)}; compared {len(qq)}; seed {res["seed_ortholog"]}, score {res["score"]}, '
          f'evalue {res["evalue"]}, KEGG_ko {res["KEGG_ko"]}, all columns {allc}')
