#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""f3_661, step 3: eggNOG annotations and pooled KO lists for the 661-sequence set.

Copied from S2_selection_rerun/f3_663/scripts/03_ko_lists_663.py (session 2) on 2026-12-20; file, set, column and log
names carry TAG (= 661) instead of 663; logic unchanged. New: also writes KO_list_661_pooled.txt (the unique KOs of the
pooled list, one per line, sorted; input for the kegg-pathways-completeness tool).
Session-2 header (646 = the first batch, now 644):

eggNOG rows are parsed as in F3_recompute 02/03 (query = <mega|safe|unsafe>_<model>; KEGG_ko split on ',',
'ko:' stripped, '-' = no KO) and matched on (asm_short, model). The 646 come from the original
eggnog_output.emapper.annotations; the 17 from S2/eggnog_17/out/eggnog_17.emapper.annotations IF it exists.
If it does not exist the 17 are marked eggnog_pending and all outputs carry the suffix _PROVISIONAL_646annot.
Pooled KO list = all KO mentions of all annotated sequences of the set, in file order (646 file first, then the
17 file), one comma-separated line, same format as eggnog/results/KO_list.csv.
Outputs: eggnog_661<SUF>.tsv (per sequence), KO_list_661<SUF>.csv, KO_list_reps_661<SUF>.csv,
KO_support_661<SUF>.tsv (KO -> supporting sequences), new_KOs_vs_original<SUF>.tsv; log logs/03_ko_lists_661.log.
Run: nice -n 19 ionice -c 3 python3 -I 03_ko_lists_661.py
"""
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from f3common import *

say = Logger(f'03_ko_lists_{TAG}.log')
say(EGG_STATE)
M = pd.read_csv(OUT + f'models_{TAG}_full.tsv', sep='\t')


def read_emapper(fn):
    em = pd.read_csv(fn, sep='\t', skiprows=4)
    em = em[~em['#query'].astype(str).str.startswith('##')].copy()
    em['asm_short'] = em['#query'].str.split('_', n=1).str[0]
    em['model'] = em['#query'].str.split('_', n=1).str[1]
    em['KOs'] = em.KEGG_ko.fillna('-').apply(
        lambda x: [] if x.strip() == '-' else [k.replace('ko:', '').strip() for k in x.split(',')])
    em['source_file'] = fn
    return em


e646 = read_emapper(EGG646)
# parse check: rebuilding the full original pooled list must give KO_list.csv exactly (as in F3 step 3)
kol = open(KOLIST_ORIG).read().strip().split(',')
mine = [k for ks in e646.KOs for k in ks]
say.check('parse: original eggNOG file rebuilt = KO_list.csv (%d mentions, %d unique)' % (len(kol), len(set(kol))),
          kol == mine)
say.check('(asm_short, model) unique in original eggNOG file', not e646[['asm_short', 'model']].duplicated().any())
keys646 = set(zip(M[~M.new17].asm_short, M[~M.new17].model))
keys17 = set(zip(M[M.new17].asm_short, M[M.new17].model))
e = e646[[k in keys646 for k in zip(e646.asm_short, e646.model)]]
say.check('no eggNOG row of the original file belongs to one of the 17 new sequences',
          not any(k in keys17 for k in zip(e646.asm_short, e646.model)))
if EGG17_PRESENT:
    e17 = read_emapper(EGG17)
    unk = [q for q, k in zip(e17['#query'], zip(e17.asm_short, e17.model)) if k not in keys17]
    if not say.check('every row of the 17-annotation file is one of the 17 new sequences', not unk, unk[:5]):
        say('STOP: unexpected queries in', EGG17); sys.exit(1)
    e = pd.concat([e, e17], ignore_index=True)
say.check('(asm_short, model) unique among the used eggNOG rows', not e[['asm_short', 'model']].duplicated().any())

A = M.merge(e[['asm_short', 'model', '#query', 'KEGG_ko', 'KEGG_Module', 'Preferred_name', 'Description', 'KOs',
               'source_file']], on=['asm_short', 'model'], how='left', validate='1:1')
A['KOs'] = A.KOs.apply(lambda x: x if isinstance(x, list) else [])
A['eggnog_status'] = 'no_eggnog_row'
A.loc[A['#query'].notna(), 'eggnog_status'] = 'eggnog_row'
if not EGG17_PRESENT:
    A.loc[A.new17, 'eggnog_status'] = 'eggnog_pending'
A['n_KO'] = A.KOs.str.len()
A['KO_list'] = A.KOs.apply(','.join)
say(f'eggNOG status (all {TAG}):', A.groupby(['new17', 'eggnog_status']).size().to_dict())
say('sequences with >= 1 KO:', int((A.n_KO > 0).sum()), '| reps with >= 1 KO:', int(((A.n_KO > 0) & A.is_rep).sum()))
A.drop(columns=['KOs']).to_csv(OUT + f'eggnog_{TAG}{SUF}.tsv', sep='\t', index=False)

# pooled lists, in eggNOG file order (646 file, then 17 file)
order = {q: i for i, q in enumerate(e['#query'])}
A['_ord'] = A['#query'].map(order)
Ao = A[A['#query'].notna()].sort_values('_ord')
SETS = {TAG: Ao, f'reps_{TAG}': Ao[Ao.is_rep], f'fig3_reps_{TAG}': Ao[Ao.is_rep & Ao.list.eq('methanogen') & Ao.has_afdb_hit]}
lists = {}
for k, sub in SETS.items():
    ks = [x for y in sub.KOs for x in y]
    lists[k] = ks
    say(f'set {k}: annotated sequences {len(sub)}, with >=1 KO {int((sub.n_KO > 0).sum())}, KO mentions {len(ks)}, '
        f'unique KOs {len(set(ks))}')
    if k != f'fig3_reps_{TAG}':
        with open(OUT + f'KO_list_{k}{SUF}.csv', 'w') as f:
            f.write(','.join(ks))

orig = set(kol)
new = sorted(set(lists[TAG]) - orig)
say.check(f'KOs of the {TAG} are a subset of the original 2,004 pooled list' +
          ('' if EGG17_PRESENT else ' (expected: the first batch is a subset of the 2,004)'), not new, new)
lost = sorted(orig - set(lists[TAG]))
say(f'original unique KOs not present in the {TAG} set:', len(lost))

# KO -> supporting sequences
sup = collections.defaultdict(list); sup_rep = collections.defaultdict(list)
for r in Ao.itertuples():
    for ko in set(r.KOs):
        sup[ko].append(f'{r.assembler}:{r.orf_id}')
        if r.is_rep:
            sup_rep[ko].append(f'{r.assembler}:{r.orf_id}')
KS = pd.DataFrame([{'KO': k, f'n_seq_{TAG}': len(v), f'n_seq_reps_{TAG}': len(sup_rep.get(k, [])), 'in_original_2004': k in orig,
                    f'supporting_seqs_{TAG}': ','.join(sorted(v))} for k, v in sorted(sup.items())])
KS.to_csv(OUT + f'KO_support_{TAG}{SUF}.tsv', sep='\t', index=False)
cnt = collections.Counter(lists[TAG])
say.check('KO mentions == sequences carrying the KO (each eggNOG row lists a KO once)',
          all(cnt[k] == len(v) for k, v in sup.items()))
# new KOs vs the original list, with eggNOG's own KEGG_Module field (for the outside-118 check in step 4)
rows = []
for ko in new:
    mods = set()
    for r in Ao[Ao.KOs.apply(lambda x: ko in x)].itertuples():
        if isinstance(r.KEGG_Module, str) and r.KEGG_Module.strip() != '-':
            mods |= set(r.KEGG_Module.split(','))
    rows.append(dict(KO=ko, n_seq=len(sup[ko]), seqs=','.join(sup[ko]), eggnog_KEGG_Module=','.join(sorted(mods))))
pd.DataFrame(rows, columns=['KO', 'n_seq', 'seqs', 'eggnog_KEGG_Module']).to_csv(
    OUT + f'new_KOs_vs_original{SUF}.tsv', sep='\t', index=False)
say('KOs not in the original 2,004 list:', len(new))
# NEW (session 3): unique pooled KOs, one per line, sorted (input for the kegg-pathways-completeness tool)
with open(OUT + f'KO_list_{TAG}_pooled{SUF}.txt', 'w') as f:
    f.write(''.join(k + '\n' for k in sorted(set(lists[TAG]))))
say(f'wrote KO_list_{TAG}_pooled{SUF}.txt: {len(set(lists[TAG]))} unique KOs, one per line')
say('done')
