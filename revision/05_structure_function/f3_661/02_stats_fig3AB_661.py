#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""f3_661, step 2: Fig. 3A/B numbers for the 661-sequence set (KO-independent).

Copied from S2_selection_rerun/f3_663/scripts/02_stats_fig3AB_663.py (session 2) on 2026-12-20; file, set and log names
carry TAG (= 661) instead of 663, the representatives check tests f3common.EXPECT; logic unchanged.
Session-2 header:

summ() is F3_recompute/scripts/02_stats_table3.py summ() with three additions because tplddt can be NaN here
(3 best-hit targets of the 17 new sequences are no longer in AFDB): n_with_tplddt, pct_ref_pLDDT_ge_90 over
n_with_tplddt, and the tplddt-source counts. Medians skip NaN (pandas default); Spearman uses pairwise-complete rows.
Sets: fig3_reps_methanogen_hit (= Fig. 3 population: methanogen-list representatives with an AFDB hit),
reps_alllists_hit, all661_hit; per-assembler breakdown; comparison with F3_recompute corrected_methanogen.
Outputs: fig3_summary_counts_661.tsv, fig3_counts_by_assembler_661.tsv, fig3AB_points_661.tsv,
fig3AB_points_661_alllists.tsv; log logs/02_stats_fig3AB_661.log.
Run: nice -n 19 ionice -c 3 python3 -I 02_stats_fig3AB_661.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from f3common import *

say = Logger(f'02_stats_fig3AB_{TAG}.log')
M = pd.read_csv(OUT + f'models_{TAG}_full.tsv', sep='\t')
R = pd.read_csv(OUT + f'reps_{TAG}.tsv', sep='\t')
say.check(f'reps_{TAG} = {EXPECT["n_clusters"]} rows', len(R) == EXPECT['n_clusters'], len(R))


def summ(df):
    n = len(df)
    tm = df.qtmscore >= 0.8
    pl = df.qplddt >= 90
    pt8 = df.qptm >= 0.8
    pt5 = df.qptm >= 0.5
    d = dict(n=n,
             n_megahit=int((df.assembler == 'megahit').sum()),
             n_configSafe=int((df.assembler == 'configSafe').sum()),
             n_configUnsafe=int((df.assembler == 'configUnsafe').sum()),
             n_methanogen_list=int((df.list == 'methanogen').sum()),
             n_methanotroph_list=int((df.list == 'methanotroph').sum()),
             n_new17=int(df.new17.sum()),
             TM_ge_0p8=int(tm.sum()),
             pLDDT_ge_90=int(pl.sum()),
             pLDDT_ge_90_and_TM_ge_0p8=int((tm & pl).sum()),
             pLDDT_ge_0p9_and_TM_ge_0p8_as_printed=int((tm & (df.qplddt >= 0.9)).sum()),
             pTM_ge_0p8=int(pt8.sum()),
             pTM_ge_0p5=int(pt5.sum()),
             pTM_ge_0p8_and_pLDDT_ge_90=int((pt8 & pl).sum()),
             pTM_ge_0p8_and_pLDDT_ge_90_and_TM_ge_0p8=int((pt8 & pl & tm).sum()),
             n_with_tplddt=int(df.tplddt.notna().sum()),
             n_tplddt_pdbout_allatom=int((df.tplddt_source == 'pdbout_allatom').sum()),
             n_tplddt_afdb_api_perresidue=int((df.tplddt_source == 'afdb_api_perresidue').sum()),
             n_tplddt_unavailable=int((df.tplddt_source == 'unavailable').sum()),
             ref_pLDDT_ge_90=int((df.tplddt >= 90).sum()),
             fident_lt_0p4_and_TM_ge_0p8=int(((df.fident < 0.4) & tm).sum()),
             median_fident=df.fident.median(),
             median_qplddt=df.qplddt.median(),
             median_tplddt=df.tplddt.median(),           # NaN skipped; n = n_with_tplddt
             median_qtmscore=df.qtmscore.median(),
             median_qptm=df.qptm.median(),
             spearman_qplddt_qptm=df[['qplddt', 'qptm']].corr(method='spearman').iloc[0, 1],
             spearman_qplddt_tplddt=df[['qplddt', 'tplddt']].corr(method='spearman').iloc[0, 1],
             spearman_fident_qtm=df[['fident', 'qtmscore']].corr(method='spearman').iloc[0, 1])
    for k in ['TM_ge_0p8', 'pLDDT_ge_90', 'pLDDT_ge_90_and_TM_ge_0p8', 'pTM_ge_0p8', 'pTM_ge_0p5',
              'pTM_ge_0p8_and_pLDDT_ge_90']:
        d['pct_' + k] = round(100 * d[k] / n, 1) if n else np.nan
    d['pct_ref_pLDDT_ge_90_of_n_with_tplddt'] = round(100 * d['ref_pLDDT_ge_90'] / d['n_with_tplddt'], 1) \
        if d['n_with_tplddt'] else np.nan
    return d


sets = {'fig3_reps_methanogen_hit': R[R.has_afdb_hit & R.list.eq('methanogen')],
        'reps_alllists_hit': R[R.has_afdb_hit],
        f'all{TAG}_hit': M[M.has_afdb_hit]}
for k, v in sets.items():
    say('set', k, 'n', len(v), v.groupby('assembler').size().to_dict(), '| new17 in set', int(v.new17.sum()),
        '| tplddt NaN', int(v.tplddt.isna().sum()))

cols = {k: summ(v) for k, v in sets.items()}
for a, sub in sets['fig3_reps_methanogen_hit'].groupby('assembler'):
    cols['fig3__' + a] = summ(sub)
S = pd.DataFrame(cols)
S = S[['fig3_reps_methanogen_hit', 'fig3__megahit', 'fig3__configSafe', 'fig3__configUnsafe',
       'reps_alllists_hit', f'all{TAG}_hit']]
F = pd.read_csv(F3 + 'fig3_summary_counts.tsv', sep='\t', index_col=0)
S['F3_corrected_methanogen_2004based'] = F['corrected_methanogen'].reindex(S.index)
S['F3_original_1299_reproduced'] = F['original_1299'].reindex(S.index)
S['delta_fig3_vs_F3_corrected'] = S.fig3_reps_methanogen_hit - S.F3_corrected_methanogen_2004based
S.index.name = 'metric'
S.to_csv(OUT + f'fig3_summary_counts_{TAG}.tsv', sep='\t')
with pd.option_context('display.width', 250, 'display.max_columns', 20, 'display.float_format', '{:.4g}'.format):
    say(S.to_string())

pa = []
for k in sets:
    for a, sub in sets[k].groupby('assembler'):
        d = summ(sub); d.update(set=k, assembler=a); pa.append(d)
PA = pd.DataFrame(pa)[['set', 'assembler', 'n', 'TM_ge_0p8', 'pLDDT_ge_90', 'pLDDT_ge_90_and_TM_ge_0p8',
                       'pTM_ge_0p8', 'n_with_tplddt', 'median_fident', 'median_qplddt', 'median_tplddt',
                       'median_qtmscore', 'median_qptm']]
PA.to_csv(OUT + f'fig3_counts_by_assembler_{TAG}.tsv', sep='\t', index=False)
with pd.option_context('display.width', 250):
    say(PA.to_string())

pc = ['group', 'list', 'assembler', 'orf_id', 'model', 'new17', 'qptm', 'qplddt', 'tplddt', 'tplddt_source', 'target',
      'fident', 'bits', 'evalue', 'qcov', 'tcov', 'qtmscore', 'alntmscore', 'ttmscore', 'cluster_size']
sets['fig3_reps_methanogen_hit'][pc].to_csv(OUT + f'fig3AB_points_{TAG}.tsv', sep='\t', index=False)
sets['reps_alllists_hit'][pc].to_csv(OUT + f'fig3AB_points_{TAG}_alllists.tsv', sep='\t', index=False)
say('done')
