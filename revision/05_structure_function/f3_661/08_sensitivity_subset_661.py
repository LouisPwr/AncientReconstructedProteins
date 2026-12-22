#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""f3_661 step 8: sensitivity subset for the 661 set.

Copied from S2_selection_rerun/f3_663/scripts/08_sensitivity_652.py (session 2) on 2026-12-20. What changed:
  - the A4b table, the representatives file and the expected counts come from f3common (A4B, TAG, EXPECT); the check
    'Fig. 3 population = 440' now compares with n of fig3_summary_counts_<TAG>.tsv (step 2);
  - output names carry TAG: sensitivity_661_summary_counts.tsv (same rows as sensitivity_652_summary_counts.tsv);
  - sys.path is set as in the other scripts (the session-2 script relied on the working directory);
  - NEW: sensitivity_661_fractions.tsv: every fraction of the Fig. 3 statistics (the six percentages of step 2,
    identity < 0.4 and TM >= 0.8, and reference pLDDT >= 90 among those with a reference pLDDT) for the Fig. 3
    population and for the subset, with the difference in percentage points, unrounded and from the rounded
    percentages; the largest absolute difference is printed (for the Supplement sentence "changes no fraction by more
    than one percentage point").
Session-2 header: sensitivity subset for the 663 set, same definition as the Supplement table column
'best hit on list' of session 1 (F3_recompute/scripts/02b_sensitivity_tophit.py, version (i) 'subset', n = 400):
Fig. 3 representatives (methanogen list, AFDB hit; reps_663.tsv) whose ORF is in the A4b clean subset, i.e.
authenticated in its own assembly and with its top raw nr hit on one of the two lists (652 of the 663 sequences).
Reads reps_<TAG>.tsv and the A4b per-sequence table (keyed on assembler, orf_id). Not KO-dependent.
Run: nice -n 19 ionice -c 3 python3 -I 08_sensitivity_subset_661.py
"""
import sys, os, hashlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from f3common import OUT, TAG, EXPECT, A4B, Logger

say = Logger(f'08_sensitivity_subset_{TAG}.log')
say('A4b', A4B, 'md5', hashlib.md5(open(A4B, 'rb').read()).hexdigest())
F = pd.read_csv(A4B, sep='\t', usecols=['assembler', 'orf_id', 'top_hit_on_list', 'ancient_own_config', 'clean_subset'])
say.check(f'A4b has {EXPECT["n"]} rows, unique keys', len(F) == EXPECT['n'] and not F.duplicated(['assembler', 'orf_id']).any(), len(F))
say.check(f'clean subset = {EXPECT["clean_subset"]}', int(F.clean_subset.sum()) == EXPECT['clean_subset'], int(F.clean_subset.sum()))
R = pd.read_csv(OUT + f'reps_{TAG}.tsv', sep='\t')
R = R[R.is_rep.astype(str).eq('True')] if 'is_rep' in R.columns else R
R = R.merge(F, on=['assembler', 'orf_id'], how='left', validate='1:1')
say.check('every representative found in A4b', R.clean_subset.notna().all())
fig3 = R[R.has_afdb_hit.astype(str).eq('True') & R.list.eq('methanogen')]
n02 = int(pd.read_csv(OUT + f'fig3_summary_counts_{TAG}.tsv', sep='\t', index_col=0).loc['n', 'fig3_reps_methanogen_hit'])
say.check(f'Fig. 3 population = {n02} (fig3_summary_counts_{TAG}.tsv)', len(fig3) == n02, len(fig3))
sets = {f'fig3_{TAG}': fig3, 'sens_subset_tophit_on_list_methanogen': fig3[fig3.clean_subset == 1]}


def summ(df):
    n = len(df); tm = df.qtmscore >= 0.8; pl = df.qplddt >= 90; pt = df.qptm >= 0.8
    return dict(n=n, n_megahit=int((df.assembler == 'megahit').sum()),
                n_configSafe=int((df.assembler == 'configSafe').sum()),
                n_configUnsafe=int((df.assembler == 'configUnsafe').sum()),
                TM_ge_0p8=int(tm.sum()), pLDDT_ge_90=int(pl.sum()), pLDDT_ge_90_and_TM_ge_0p8=int((tm & pl).sum()),
                pTM_ge_0p8=int(pt.sum()),
                pct_TM_ge_0p8=round(100 * tm.mean(), 1), pct_pLDDT_ge_90=round(100 * pl.mean(), 1),
                pct_pLDDT_ge_90_and_TM_ge_0p8=round(100 * (tm & pl).mean(), 1), pct_pTM_ge_0p8=round(100 * pt.mean(), 1),
                median_fident=df.fident.median(), median_qplddt=df.qplddt.median(),
                n_tplddt=int(df.tplddt.notna().sum()), median_tplddt=df.tplddt.median(),
                median_qtmscore=df.qtmscore.median(), median_qptm=df.qptm.median())


T = pd.DataFrame({k: summ(v) for k, v in sets.items()})
T.index.name = 'metric'
T.to_csv(OUT + f'sensitivity_{TAG}_summary_counts.tsv', sep='\t')
say(T.to_string())
say('representatives outside the subset:', len(fig3) - len(sets['sens_subset_tophit_on_list_methanogen']))

# ---------------------------------------------------------------- NEW (session 3): every fraction, difference in pp
FR = {  # name: (numerator mask, denominator mask) as functions of the data frame
    'TM >= 0.8': (lambda d: d.qtmscore >= 0.8, None),
    'pLDDT >= 90': (lambda d: d.qplddt >= 90, None),
    'pLDDT >= 90 and TM >= 0.8': (lambda d: (d.qplddt >= 90) & (d.qtmscore >= 0.8), None),
    'pTM >= 0.8': (lambda d: d.qptm >= 0.8, None),
    'pTM >= 0.5': (lambda d: d.qptm >= 0.5, None),
    'pTM >= 0.8 and pLDDT >= 90': (lambda d: (d.qptm >= 0.8) & (d.qplddt >= 90), None),
    'identity < 0.4 and TM >= 0.8': (lambda d: (d.fident < 0.4) & (d.qtmscore >= 0.8), None),
    'reference pLDDT >= 90 (of those with a reference pLDDT)': (lambda d: d.tplddt >= 90, lambda d: d.tplddt.notna()),
}
full, sub = sets[f'fig3_{TAG}'], sets['sens_subset_tophit_on_list_methanogen']
rows = []
for name, (num, den) in FR.items():
    r = {'fraction': name}
    for lab, d in (('full', full), ('subset', sub)):
        dd = d[den(d)] if den else d
        k = int(num(dd).sum()); n = len(dd)
        r[f'n_{lab}'] = n; r[f'k_{lab}'] = k; r[f'pct_{lab}'] = 100 * k / n
        r[f'pct_{lab}_rounded'] = round(100 * k / n, 1)
    r['diff_pp'] = r['pct_subset'] - r['pct_full']
    r['diff_pp_from_rounded'] = round(r['pct_subset_rounded'] - r['pct_full_rounded'], 1)
    rows.append(r)
FT = pd.DataFrame(rows)
FT.to_csv(OUT + f'sensitivity_{TAG}_fractions.tsv', sep='\t', index=False)
with pd.option_context('display.width', 250, 'display.float_format', '{:.3f}'.format):
    say('\n' + FT.to_string(index=False))
i = FT.diff_pp.abs().idxmax()
say(f'sequences of the {TAG} in the subset (best hit on a list): {int(F.clean_subset.sum())}; Fig. 3 representatives in it: '
    f'{len(sub)} of {len(full)}')
say(f'largest absolute change of any fraction: {abs(FT.diff_pp[i]):.3f} percentage points ({FT.fraction[i]}); '
    f'from the rounded percentages: {FT.diff_pp_from_rounded.abs().max():.1f}')
say.check('no fraction changes by more than one percentage point', bool((FT.diff_pp.abs() <= 1).all()),
          f'max {FT.diff_pp.abs().max():.3f}')
say('done')
