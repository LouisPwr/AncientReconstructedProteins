#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# KEGG completeness values now come from the kegg-pathways-completeness tool (step 4, deposit version), not from the re-implementation.
# LOGIC CHANGE: re-pointed to the tool: the input kegg_completeness_661.tsv is written by the tool-based step 4; the columns completeness_F3_corrected and delta_661_vs_F3_corrected (re-implementation values) are removed from the module tables.
"""f3_661, step 5: supplementary KEGG module table (analogous to F3_recompute 03c supp_table_kegg_modules.tsv)
and Fig. 3C data for the 661-sequence set.

Copied from S2_selection_rerun/f3_663/scripts/05_supp_table_fig3C_663.py (session 2) on 2026-12-20; file, set, column,
version and log names carry TAG (= 661) instead of 663 (attribute access to these columns became bracket access);
logic unchanged.
Session-2 header:

Fig. 3C rule (F3 03c = notebook 09 cell 20): energy-metabolism modules with completeness > 0; within each class,
sorted by completeness (descending) and deduplicated by short name (pathway_name before the first ','), keeping
the most complete. Code kept as in 03c; ties at the top of a short-name group are reported in the log.
Outputs: supp_table_kegg_modules_661<SUF>.tsv, supp_table_kegg_module_KO_support_long_661<SUF>.tsv,
fig3C_data_661<SUF>.tsv (versions original / new661 / reps661), fig3C_compare_661<SUF>.tsv (per short name and per
module: original vs new); log logs/05_supp_table_fig3C_661.log.
Run: nice -n 19 ionice -c 3 python3 -I 05_supp_table_fig3C_661.py
"""
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from f3common import *

say = Logger(f'05_supp_table_fig3C_{TAG}.log')
say(EGG_STATE)
X = pd.read_csv(OUT + f'kegg_completeness_{TAG}{SUF}.tsv', sep='\t')
Fo = pd.read_csv(F3 + 'supp_table_kegg_modules.tsv', sep='\t').set_index('module')   # original + F3 corrected
A = pd.read_csv(OUT + f'eggnog_{TAG}{SUF}.tsv', sep='\t')
A['KOs'] = A.KO_list.fillna('').apply(lambda x: [k for k in x.split(',') if k])
say.check('supp table F3 and completeness table have the same 118 modules', set(X.module) == set(Fo.index), len(X))

RT = f'reps_{TAG}'
sup = {TAG: collections.defaultdict(list), RT: collections.defaultdict(list)}
for r in A.itertuples():
    for ko in set(r.KOs):
        sup[TAG][ko].append(f'{r.assembler}:{r.orf_id}')
        if r.is_rep:
            sup[RT][ko].append(f'{r.assembler}:{r.orf_id}')
cnt = collections.Counter(x for x in open(OUT + f'KO_list_{TAG}{SUF}.csv').read().strip().split(',') if x)
say.check('KO support counts == KO-list counts', all(cnt[k] == len(v) for k, v in sup[TAG].items()) and
          set(cnt) == set(sup[TAG]))


def ks(s):
    return [k for k in str(s).split(',') if k and k != 'nan']


def per_ko(kos, k):
    return ';'.join(f'{ko}:{len(sup[k].get(ko, []))}' for ko in ks(kos))


def nsup(kos, k):
    return len(set(s for ko in ks(kos) for s in sup[k].get(ko, [])))


X['pathway_class'] = X.pathway_class_full.str.split(';').str[-1].str.strip()
X['class_level2'] = X.pathway_class_full.str.split(';').str[1].str.strip()
X['energy_metabolism'] = X.pathway_class_full.str.contains('Energy metabolism', na=False)


def fig3c(df, col):
    """03c Fig. 3C rule, unchanged."""
    e = df[df.energy_metabolism].copy()
    e['value'] = e[col]
    e['pathwayShort'] = e.pathway_name.str.split(',', n=1).str[0]
    e = e[e.value > 0]
    rows = []
    for pw in e.pathway_class.unique():
        g = e[e.pathway_class == pw]
        for sn, gg in g.groupby('pathwayShort'):
            if (gg.value == gg.value.max()).sum() > 1:
                say('   TIE in short-name dedup (%s, %s, %s): %s' % (col, pw, sn, gg[gg.value == gg.value.max()].module.tolist()))
        sub = g.sort_values('value', ascending=False).drop_duplicates('pathwayShort')
        for r in sub.itertuples():
            rows.append(dict(pathway_class=pw, module=r.module, pathwayShort=r.pathwayShort,
                             pathway_name=r.pathway_name, completeness=r.value))
    return pd.DataFrame(rows)


C = {'original': fig3c(X, 'completeness_original_tool'), f'new{TAG}': fig3c(X, f'completeness_{TAG}'),
     f'reps{TAG}': fig3c(X, f'completeness_reps_{TAG}')}
F3C = pd.read_csv(F3 + 'fig3C_data.tsv', sep='\t')
fo = F3C[F3C.version == 'original']
say.check('original Fig. 3C reproduced from the tool values (17 modules, same values as F3 fig3C_data.tsv)',
          set(zip(fo.module, fo.completeness.round(2))) == set(zip(C['original'].module, C['original'].completeness.round(2))),
          len(C['original']))
D = pd.concat([v.assign(version=k) for k, v in C.items()], ignore_index=True)
D = D[['version', 'pathway_class', 'module', 'pathwayShort', 'pathway_name', 'completeness']]
D.to_csv(OUT + f'fig3C_data_{TAG}{SUF}.tsv', sep='\t', index=False)

X['shown_in_fig3C_original'] = X.module.isin(C['original'].module)
X[f'shown_in_fig3C_{TAG}'] = X.module.isin(C[f'new{TAG}'].module)
orig_pool = set(open(KOLIST_ORIG).read().strip().split(','))
S = pd.DataFrame({
    'module': X.module, 'pathway_name': X.pathway_name, 'class_level2': X.class_level2,
    'pathway_class': X.pathway_class, 'energy_metabolism': X.energy_metabolism,
    'shown_in_fig3C_original': X.shown_in_fig3C_original, f'shown_in_fig3C_{TAG}': X[f'shown_in_fig3C_{TAG}'],
    'kegg_definition_tool_v1.3.0': X.definition,
    # original pooled inventory (2,004 sequences, tool output; copied from F3 supp table)
    'completeness_original': X.completeness_original_tool,
    'n_matching_ko_original': X.module.map(Fo.n_matching_ko), 'matching_ko_original': X.module.map(Fo.matching_ko),
    'n_supporting_seqs_original': X.module.map(Fo.n_supporting_seqs),
    # new pooled inventory (selected sequences)
    f'completeness_{TAG}': X[f'completeness_{TAG}'],
    f'n_matching_ko_{TAG}': X[f'matching_ko_{TAG}'].apply(lambda s: len(ks(s))),
    f'matching_ko_{TAG}': X[f'matching_ko_{TAG}'].fillna(''),
    f'n_missing_ko_{TAG}': X[f'missing_ko_{TAG}'].apply(lambda s: len(ks(s))),
    f'missing_ko_{TAG}': X[f'missing_ko_{TAG}'].fillna(''),
    f'n_seq_per_matching_ko_{TAG}': [per_ko(k, TAG) for k in X[f'matching_ko_{TAG}']],
    f'n_supporting_seqs_{TAG}': [nsup(k, TAG) for k in X[f'matching_ko_{TAG}']],
    'kos_lost_vs_original': [','.join(k for k in ks(o) if k not in sup[TAG]) for o in X.module.map(Fo.matching_ko)],
    # representatives only (Foldseek cluster representatives)
    f'completeness_reps_{TAG}': X[f'completeness_reps_{TAG}'],
    f'matching_ko_reps_{TAG}': X[f'matching_ko_reps_{TAG}'].fillna(''),
    f'n_seq_per_matching_ko_reps_{TAG}': [per_ko(k, RT) for k in X[f'matching_ko_reps_{TAG}']],
})
S[f'delta_{TAG}_vs_original'] = (S[f'completeness_{TAG}'] - S.completeness_original).round(2)
S[f'delta_reps_{TAG}_vs_original'] = (S[f'completeness_reps_{TAG}'] - S.completeness_original).round(2)
say.check('completeness_original equals F3 supp-table completeness', np.allclose(S.completeness_original,
                                                                                 X.module.map(Fo.completeness)))
S.to_csv(OUT + f'supp_table_kegg_modules_{TAG}{SUF}.tsv', sep='\t', index=False)
cS = S[f'completeness_{TAG}']
say('modules', len(S), '| changed vs original:', int((S[f'delta_{TAG}_vs_original'] != 0).sum()),
    '| of which to 0:', int(((cS == 0) & (S.completeness_original > 0)).sum()),
    f'| > 0 in {TAG}:', int((cS > 0).sum()), f'| energy modules > 0 in {TAG}:',
    int(((cS > 0) & S.energy_metabolism).sum()))

long = []
for r in S.itertuples():
    for ko in ks(getattr(r, f'matching_ko_{TAG}')):
        long.append({'module': r.module, 'pathway_name': r.pathway_name, 'pathway_class': r.pathway_class, 'KO': ko,
                     f'n_seq_{TAG}': len(sup[TAG].get(ko, [])), f'n_seq_reps_{TAG}': len(sup[RT].get(ko, [])),
                     f'supporting_seqs_{TAG}': ','.join(sorted(sup[TAG].get(ko, [])))})
pd.DataFrame(long).to_csv(OUT + f'supp_table_kegg_module_KO_support_long_{TAG}{SUF}.tsv', sep='\t', index=False)

# energy-metabolism KO counts (text: "70 energy-metabolism KOs" originally)
for lab, col in [('original', 'matching_ko_original'), (TAG, f'matching_ko_{TAG}')]:
    ek = set(k for s in S[S.energy_metabolism][col] for k in ks(s))
    say(f'unique energy-metabolism KOs ({lab}): {len(ek)}')
say(f'unique KOs (pooled {TAG}):', len(cnt), '| original: 562')

# comparison per short name (Fig. 3C bars) and per module
o, n = C['original'].copy(), C[f'new{TAG}'].copy()
cmpS = o.merge(n, on=['pathway_class', 'pathwayShort'], how='outer', suffixes=('_original', f'_{TAG}'))
cmpS['change'] = (cmpS[f'completeness_{TAG}'].fillna(0) - cmpS.completeness_original.fillna(0)).round(2)
cmpS['status'] = np.where(cmpS.module_original.isna(), 'new bar',
                          np.where(cmpS[f'module_{TAG}'].isna(), 'bar dropped (completeness 0)',
                                   np.where(cmpS.module_original != cmpS[f'module_{TAG}'], 'different module kept by dedup',
                                            np.where(cmpS.change == 0, 'unchanged', 'changed'))))
cmpS.insert(0, 'level', 'fig3C_bar')
mods = sorted(set(o.module) | set(n.module))
cmpM = S[S.module.isin(mods)][['module', 'pathway_name', 'pathway_class', 'shown_in_fig3C_original', f'shown_in_fig3C_{TAG}',
                               'completeness_original', f'completeness_{TAG}',
                               f'delta_{TAG}_vs_original', 'kos_lost_vs_original']].copy()
cmpM.insert(0, 'level', 'module')
cmpS.to_csv(OUT + f'fig3C_compare_{TAG}{SUF}.tsv', sep='\t', index=False)
cmpM.to_csv(OUT + f'fig3C_compare_{TAG}_by_module{SUF}.tsv', sep='\t', index=False)
with pd.option_context('display.width', 250, 'display.max_colwidth', 60):
    say(f'\nFig. 3C bars, original vs {TAG}:\n' + cmpS.drop(columns=['level', 'pathway_name_original', f'pathway_name_{TAG}']).to_string())
    say(f'\nFig. 3C modules (union), original / {TAG}:\n' + cmpM.drop(columns=['level']).to_string())
say('done')
