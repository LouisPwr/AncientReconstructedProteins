#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Fig. 2B input check: the revised Fig. 2B uses each authenticated ORF's own best hit = first row of the ORF's block in
the raw MMseqs2 TSV (A1 orf_table top_* columns, from the same awk pass over all 115 raw TSVs, run 36_0 included).
Counts how many of these best hits are shorter than 100 aligned residues (no such filter is applied in Fig. 2B),
overall and for run 69_B2_100_L0_KapK-12-1-36_0.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import pandas as pd
A1 = paths.WORK + '/01_perorf_damage/orf_table_kapk.tsv.gz'
t = pd.read_csv(A1, sep='\t', usecols=['run', 'assembler', 'ancient_own_config', 'nr_any_hit', 'top_alnlen', 'top_fident', 'top100_rank'])
p = t[t.ancient_own_config.astype(str).eq('True') & t.nr_any_hit.astype(str).eq('True')]
print('authenticated ORFs with a hit (Fig. 2B population):', len(p))
for name, d in (('all runs', p), ('run 36_0', p[p.run == '69_B2_100_L0_KapK-12-1-36_0'])):
    s = d.top_alnlen < 100
    print(f'{name}: n={len(d)}, best hit < 100 aligned residues: {int(s.sum())} ({s.mean():.1%}); '
          f'no hit >= 100 residues at all: {int(d.top100_rank.isna().sum())}; best hit is also the first >=100-residue hit: {int((d.top100_rank == 1).sum())}')
s = p.top_alnlen < 100
print('fident = 1.000 among best hits < 100 residues:', int((p[s].top_fident >= 0.9995).sum()), '| among >= 100:', int((p[~s].top_fident >= 0.9995).sum()))
