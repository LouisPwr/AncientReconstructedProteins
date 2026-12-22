#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# KEGG completeness values now come from the kegg-pathways-completeness tool (step 4, deposit version), not from the re-implementation. The code of this step is unchanged; it reads matching_ko_661 from step 4.
# LOGIC CHANGE: re-pointed to the tool through its input kegg_completeness_661.tsv (step 4); matching KOs are identical for all 118 modules, so Table 3 is unchanged.
"""f3_661, step 6: Table 3 for the 661-sequence set.

Copied from S2_selection_rerun/f3_663/scripts/06_table3_663.py (session 2) on 2026-12-20; file, set, column, version
and log names carry TAG (= 661) instead of 663; logic unchanged.
Session-2 header:

Logic = table3_keyed of F3_recompute/scripts/02_stats_table3.py: eggNOG row matched on (asm_short, model), exact KO
membership; a protein counts in a class if its KEGG_ko holds >= 1 KO of the class KO set.
Class KO set = matching KOs (completeness_661 best path) of the NEW Fig. 3C modules of the class (same construction
as classKOs in 02, i.e. after the short-name dedup).
Population (main) = representatives of the methanogen list with an AFDB hit (Fig. 3 population).
Variants: all lists (reps with hit), and (sensitivity) the original class KO sets of F3 (from methane_pathways.tsv).
One change versus 02: median_pLDDT_database skips NaN (3 best-hit targets of the 17 new sequences are no longer in
AFDB) and n_with_tplddt is reported.
Outputs: table3_661<SUF>.tsv, table3_661_members<SUF>.tsv, table3_661_versions<SUF>.tsv, table3_class_KOs_661<SUF>.tsv;
log logs/06_table3_661.log.
Run: nice -n 19 ionice -c 3 python3 -I 06_table3_661.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from f3common import *

say = Logger(f'06_table3_{TAG}.log')
say(EGG_STATE)
R = pd.read_csv(OUT + f'reps_{TAG}.tsv', sep='\t')
A = pd.read_csv(OUT + f'eggnog_{TAG}{SUF}.tsv', sep='\t')
D = pd.read_csv(OUT + f'fig3C_data_{TAG}{SUF}.tsv', sep='\t')
X = pd.read_csv(OUT + f'kegg_completeness_{TAG}{SUF}.tsv', sep='\t').set_index('module')
e = A[['asm_short', 'model', 'KO_list', 'eggnog_status']].copy()
e['KOs'] = e.KO_list.fillna('').apply(lambda x: [k for k in x.split(',') if k])

# class KO sets from the NEW Fig. 3C modules
new = D[D.version == f'new{TAG}']
classes = list(new.pathway_class.unique())
classKOs = {}
for pw in classes:
    kos = []
    for m in new[new.pathway_class == pw].module:
        kos += [k for k in str(X.loc[m, f'matching_ko_{TAG}']).split(',') if k and k != 'nan']
    classKOs[pw] = sorted(set(kos))
# original class KO sets (02_stats_table3.py construction from methane_pathways.tsv), for the sensitivity variant
K = pd.read_csv(KEGG, sep='\t')
de = K[K.pathway_class.str.contains('Energy metabolism', na=False)].copy()
de['pathwayClean'] = de.pathway_class.str.split(';').str[-1].str.strip()
de['completeness'] = pd.to_numeric(de.completeness, errors='coerce')
de['pathwayShort'] = de.pathway_name.str.split(',', n=1).str[0]
fd = pd.DataFrame()
for pw in de.pathwayClean.unique():
    sub = de[de.pathwayClean == pw].sort_values(by='completeness', ascending=False).drop_duplicates(subset=['pathwayShort'])
    fd = pd.concat([fd, sub], ignore_index=True)
classKOs_orig = {}
for pw in fd.pathwayClean.unique():
    kos = []
    for x in fd[fd.pathwayClean == pw].matching_ko.dropna():
        kos += [k.strip() for k in x.split(',') if k.strip()]
    classKOs_orig[pw] = sorted(set(kos))
CK = pd.DataFrame([{'pathway_class': pw, f'n_KOs_{TAG}': len(classKOs.get(pw, [])), f'KOs_{TAG}': ','.join(classKOs.get(pw, [])),
                    'n_KOs_original': len(classKOs_orig.get(pw, [])), 'KOs_original': ','.join(classKOs_orig.get(pw, []))}
                   for pw in classKOs_orig])
CK.to_csv(OUT + f'table3_class_KOs_{TAG}{SUF}.tsv', sep='\t', index=False)
for r in CK.itertuples():
    say('class', r.pathway_class, '| KOs (new Fig. 3C modules):', getattr(r, f'n_KOs_{TAG}'), '| original:', r.n_KOs_original)


def table3_keyed(reps, kodef):
    r = reps.merge(e[['asm_short', 'model', 'KOs', 'eggnog_status']], on=['asm_short', 'model'], how='left',
                   validate='1:1')
    r['KOs'] = r.KOs.apply(lambda x: x if isinstance(x, list) else [])
    res = []
    for pw in kodef:
        ks = set(kodef[pw])
        m = r[r.KOs.apply(lambda x: bool(ks.intersection(x)))]
        res.append({'Pathway': pw, 'n_proteins': len(m),
                    'n_megahit': int((m.assembler == 'megahit').sum()),
                    'n_configSafe': int((m.assembler == 'configSafe').sum()),
                    'n_configUnsafe': int((m.assembler == 'configUnsafe').sum()),
                    'median_similarity': round(np.median(m.fident), 2) if len(m) else None,
                    'median_pLDDT_ancient': round(np.median(m.qplddt), 2) if len(m) else None,
                    'median_pLDDT_database': round(np.nanmedian(m.tplddt), 2) if m.tplddt.notna().any() else None,
                    'n_with_tplddt': int(m.tplddt.notna().sum()),
                    'median_TM': round(np.median(m.qtmscore), 2) if len(m) else None,
                    'n_TM_ge_0p8': int((m.qtmscore >= 0.8).sum()),
                    'n_pLDDT_ge_90': int((m.qplddt >= 90).sum())})
    return pd.DataFrame(res), r


pop = R[R.has_afdb_hit & R.list.eq('methanogen')]
popall = R[R.has_afdb_hit]
say('population: methanogen-list reps with AFDB hit', len(pop), '| all lists', len(popall))
st = pop.merge(e[['asm_short', 'model', 'eggnog_status']], on=['asm_short', 'model'], how='left')
say('eggNOG status in the Table 3 population:', st.eggnog_status.value_counts().to_dict())
T, rmatch = table3_keyed(pop, classKOs)
Ta, rall = table3_keyed(popall, classKOs)
To, _ = table3_keyed(pop, classKOs_orig)
with pd.option_context('display.width', 250):
    say(f'\nTable 3 ({TAG}, methanogen-list reps with AFDB hit, class KOs = new Fig. 3C modules):\n' + T.to_string())
    say('\nTable 3, all lists:\n' + Ta.to_string())
    say('\nTable 3, sensitivity: original class KO sets (F3 / notebook 09):\n' + To.to_string())
T.to_csv(OUT + f'table3_{TAG}{SUF}.tsv', sep='\t', index=False)
fr = []
for name, t in [(f'{TAG}_methanogen', T), (f'{TAG}_alllists', Ta), (f'{TAG}_methanogen_originalClassKOs', To)]:
    t = t.copy(); t.insert(0, 'table_version', name); fr.append(t)
Fc = pd.read_csv(F3 + 'table3_corrected.tsv', sep='\t'); Fc.insert(0, 'table_version', 'F3_corrected_2004based')
fr.append(Fc)
pd.concat(fr, ignore_index=True).to_csv(OUT + f'table3_{TAG}_versions{SUF}.tsv', sep='\t', index=False)

rows = []
for tag, rr in [('methanogen', rmatch), ('methanotroph', rall[rall.list.eq('methanotroph')])]:
    for pw in classes:
        ks = set(classKOs[pw])
        m = rr[rr.KOs.apply(lambda x: bool(ks.intersection(x)))]
        for r in m.itertuples():
            rows.append(dict(pathway_class=pw, list=r.list, in_main_table=tag == 'methanogen', assembler=r.assembler,
                             orf_id=r.orf_id, model=r.model, new17=r.new17,
                             class_KOs=','.join(sorted(ks.intersection(r.KOs))), fident=r.fident, qplddt=r.qplddt,
                             tplddt=r.tplddt, tplddt_source=r.tplddt_source, qtmscore=r.qtmscore, qptm=r.qptm))
MB = pd.DataFrame(rows)
MB.to_csv(OUT + f'table3_{TAG}_members{SUF}.tsv', sep='\t', index=False)
say('members rows', len(MB), '| proteins in >1 class (main table):',
    int(MB[MB.in_main_table].groupby('model').pathway_class.nunique().gt(1).sum()))
say('done')
