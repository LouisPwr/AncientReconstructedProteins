#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""f3_661, step 1: per-sequence and per-representative tables for the 661-sequence set (Fig. 3 / Table 3).

Copied from S2_selection_rerun/f3_663/scripts/01_build_tables_663.py (session 2) on 2026-12-20 and re-pointed to the
661 (f3common.py: MODELS, PDBDIR, CLUST, EXPECT; file names carry TAG = 661). Logic unchanged; the checks that tested
literal counts (663 rows, 655/8, 646, 446 clusters) now test f3common.EXPECT.
(Session-2 header: adapted from F3_recompute/scripts/01_build_tables.py. No exclusion / promotion step: none of the
sequences is among the 185 of folded_2004_id_collision.tsv (checked here; the script stops otherwise).)
Inputs (read-only): S3 core/foldseek_661/models_661.tsv, colabfold_results_2.json (first batch, 644),
colabfold_results_17.json (17), P3 foldseek/foldsearch3/<group>.tsv (644), S2/foldseek_663/search/new17_afdb.tsv (17),
P3 foldseek/pdbout/ and S2/afdb_pdbout_17/tplddt_17.tsv (reference pLDDT), S3 core/foldseek_661/cluster/new661_cluster.tsv.
Outputs: models_661_full.tsv, reps_661.tsv; log logs/01_build_tables_661.log.
Run: nice -n 19 ionice -c 3 python3 -I 01_build_tables_661.py
"""
import sys, os, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from f3common import *

say = Logger(f'01_build_tables_{TAG}.log')
fatal = []
def need(name, ok, detail=''):
    if not say.check(name, ok, detail):
        fatal.append(name)

# ------------------------------------------------------------------ 1. the selected sequences
M = pd.read_csv(MODELS, sep='\t')
M['new17'] = M.new17.astype(str).map({'True': True, 'False': False})
say(f'models_{TAG}.tsv rows', len(M), '| columns', list(M.columns))
need(f'{EXPECT["n"]} rows', len(M) == EXPECT['n'], len(M))
need('model names unique', not M.model.duplicated().any())
need('(assembler, orf_id) unique', not M[['assembler', 'orf_id']].duplicated().any())
need('list counts %(methanogen)d methanogen / %(methanotroph)d methanotroph' % EXPECT['lists'],
     M.list.value_counts().to_dict() == EXPECT['lists'],
     M.list.value_counts().to_dict())
need(f'new17 = {EXPECT["new17"]}', int(M.new17.sum()) == EXPECT['new17'], int(M.new17.sum()))
M['asm_short'] = M.assembler.map(ASM_SHORT)
need('group == <list>_<asm_short>', (M.group == M.list + '_' + M.asm_short).all())
need('model name starts with orf_id', all(m.startswith(o + '_') for m, o in zip(M.model, M.orf_id)))
need('pdb basename == model.pdb', all(os.path.basename(p) == m + '.pdb' for p, m in zip(M.pdb, M.model)))
say('by group / new17:', M.groupby(['group', 'new17']).size().to_dict())

# exclusion list of F3_recompute (keys (assembler, orf_id)): none of the selected sequences may be in it
X = pd.read_csv(EXCL, sep='\t')
xkeys = set(zip(X.assembler, X.orf_id))
inx = [(a, o) in xkeys for a, o in zip(M.assembler, M.orf_id)]
need(f'none of the {TAG} in folded_2004_id_collision.tsv (%d keys)' % len(xkeys), sum(inx) == 0, '%d in it' % sum(inx))
# same keys, orf_id only (assembler-blind), for information
say(f'   (info) {TAG} orf_ids whose string occurs in the 185 list under any assembler:',
    int(M.orf_id.isin(set(X.orf_id)).sum()))
if fatal:
    say('STOP: basic checks failed:', fatal); sys.exit(1)

# ------------------------------------------------------------------ 2. qptm and model path vs ColabFold json
js = json.load(open(JSON646)); js17 = json.load(open(JSON17))
bad = []
for r in M.itertuples():
    src = js17 if r.new17 else js
    v = src.get(r.group, {}).get(r.orf_id)
    if v is None:
        bad.append((r.model, 'not in json')); continue
    if os.path.basename(v[1])[:-4] != r.model or v[1] != r.pdb:
        bad.append((r.model, 'model/path differs', v[1]))
    if float(v[2]) != float(r.qptm):
        bad.append((r.model, 'qptm', v[2], r.qptm))
need(f'qptm and model path equal to colabfold_results_2.json ({EXPECT["n_first"]}) / colabfold_results_17.json (17)', not bad,
     bad[:5])
n17json = sum(len(d) for d in js17.values())
need('colabfold_results_17.json has exactly the 17 new ORFs', n17json == 17 and
     set((g, o) for g, d in js17.items() for o in d) == set(zip(M[M.new17].group, M[M.new17].orf_id)), n17json)
in2004 = [o in js.get(g, {}) for g, o in zip(M.group, M.orf_id)]
need(f'the {EXPECT["n_first"]} are in colabfold_results_2.json and the 17 are not', sum(in2004) == EXPECT['n_first'] and
     not any(i for i, n in zip(in2004, M.new17) if n))

# staged PDBs used by the Foldseek clustering point to the same files
nlink = 0
for r in M.itertuples():
    lk = PDBDIR + '%s.pdb' % r.model
    if not (os.path.exists(lk) and os.path.realpath(lk) == os.path.realpath(r.pdb)):
        nlink += 1
need(f'pdbs_{TAG}/<model>.pdb resolves to models_{TAG} pdb for all {TAG}', nlink == 0, nlink)

# ------------------------------------------------------------------ 3. qplddt recomputed (all-atom mean, 2 decimals)
M['qplddt_raw'] = [mean_bfactor(p) for p in M.pdb]
rec = M.qplddt_raw.round(2)
d = (rec - M.qplddt).abs()
need(f'qplddt recomputed (all-atom mean B-factor, rounded 2) equals models_{TAG}.tsv', (d < 1e-9).all(),
     'max |diff| %.4f, n differing %d' % (d.max(), int((d >= 1e-9).sum())))
M['qplddt'] = rec

# against the original 2,004 table (F3_recompute, same model files for the first batch)
O = pd.read_csv(F3 + 'models_2004.tsv', sep='\t')
o = M[~M.new17].merge(O, on=['group', 'model'], how='left', suffixes=('', '_f3'), indicator=True)
need(f'{EXPECT["n_first"]} found in F3 models_2004.tsv on (group, model)', (o._merge == 'both').all(), int((o._merge != 'both').sum()))
need(f'{EXPECT["n_first"]}: orf_id, qptm, qplddt equal to F3 models_2004.tsv',
     (o.orf_id == o.orf_id_f3).all() and (o.qptm == o.qptm_f3).all() and (o.qplddt == o.qplddt_f3).all())

# ------------------------------------------------------------------ 4. Foldseek AFDB best hits
want = collections.defaultdict(set)
for g, m, n in zip(M.group, M.model, M.new17):
    want['new17' if n else g].add(m)

def read_hits(fn, queries, tag):
    first = {}; maxb = {}; nh = collections.Counter(); seen = set()
    with open(fn) as f:
        for l in f:
            q = l.split('\t', 1)[0]
            seen.add(q)
            if q not in queries:
                continue
            p = l.rstrip('\n').split('\t')
            assert len(p) == 18, (fn, len(p))
            nh[q] += 1
            if q not in first:
                first[q] = p
            if q not in maxb or float(p[11]) > float(maxb[q][11]):
                maxb[q] = p
    nfm = sum(1 for q in first if float(first[q][11]) < float(maxb[q][11]))
    say('%-22s queries wanted %4d | with hits %4d | rows kept %7d | hits/query min-median-max %s | '
        'first row != max-bits row: %d' % (tag, len(queries), len(first), sum(nh.values()),
        (min(nh.values()), int(np.median(list(nh.values()))), max(nh.values())) if nh else '-', nfm))
    return first, maxb, nh, seen, nfm

best = {}; nfm_tot = {}
for g in sorted(k for k in want if k != 'new17'):
    first, maxb, nh, seen, nfm = read_hits(FS + 'foldsearch3/%s.tsv' % g, want[g], 'foldsearch3/' + g)
    nfm_tot[g] = nfm
    for q, p in first.items():
        best[(g, q)] = (p, nh[q], float(maxb[q][11]), 'foldsearch3/%s.tsv' % g)
first, maxb, nh, seen17, nfm = read_hits(HITS17, want['new17'], 'new17_afdb.tsv')
nfm_tot['new17'] = nfm
need('new17_afdb.tsv contains only the 17 new queries', seen17 == want['new17'], len(seen17))
g17 = dict(zip(M.model, M.group))
for q, p in first.items():
    best[(g17[q], q)] = (p, nh[q], float(maxb[q][11]), 'new17_afdb.tsv')
say('first row != max-bits row, per file:', nfm_tot, '| total', sum(nfm_tot.values()))

M['has_afdb_hit'] = [(g, m) in best for g, m in zip(M.group, M.model)]
M['hit_source'] = [best[(g, m)][3] if (g, m) in best else '' for g, m in zip(M.group, M.model)]
for i, c in enumerate(FSCOLS):
    if c in ('query', 'mismatch', 'gapopen', 'qstart', 'qend', 'tstart', 'tend'):
        continue
    vals = [best[(g, m)][0][i] if (g, m) in best else np.nan for g, m in zip(M.group, M.model)]
    M[c] = vals if c == 'target' else pd.to_numeric(pd.Series(vals), errors='raise').values
M['max_bits'] = [best[(g, m)][2] if (g, m) in best else np.nan for g, m in zip(M.group, M.model)]
M['first_row_is_max_bits'] = np.where(M.has_afdb_hit, M.bits >= M.max_bits, np.nan)
M['n_afdb_hits_info'] = [best[(g, m)][1] if (g, m) in best else 0 for g, m in zip(M.group, M.model)]
say('with AFDB hit:', int(M.has_afdb_hit.sum()), f'of {TAG} | by new17:', M.groupby('new17').has_afdb_hit.sum().to_dict())
say('   NOTE n_afdb_hits_info is informational only (hit tables capped differently: P3 foldsearch3 vs new 17 search); '
    'not used in any statistic')

# against F3 (same Foldseek files and same first-row rule for the first batch)
o = M[~M.new17].merge(O[['group', 'model', 'has_afdb_hit', 'target', 'fident', 'qtmscore', 'bits', 'tplddt']],
                      on=['group', 'model'], suffixes=('', '_f3'))
eqhit = (o.has_afdb_hit == o.has_afdb_hit_f3).all() and \
    ((o.target == o.target_f3) | (o.target.isna() & o.target_f3.isna())).all() and \
    np.allclose(o.fident.fillna(-1), o.fident_f3.fillna(-1)) and \
    np.allclose(o.qtmscore.fillna(-1), o.qtmscore_f3.fillna(-1)) and np.allclose(o.bits.fillna(-1), o.bits_f3.fillna(-1))
need(f'{EXPECT["n_first"]}: has_hit, best-hit target, fident, qtmscore, bits equal to F3 models_2004.tsv', eqhit)

# ------------------------------------------------------------------ 5. reference pLDDT of the best-hit target
T17 = pd.read_csv(TPL17, sep='\t').set_index('target')
tp = {}; tsrc = {}
for t in sorted(set(M.target.dropna())):
    fn = FS + 'pdbout/%s.pdb' % t
    if os.path.exists(fn):
        tp[t] = round(mean_bfactor(fn), 2); tsrc[t] = 'pdbout_allatom'
    elif t in T17.index and pd.notna(T17.loc[t, 'tplddt']):
        tp[t] = float(T17.loc[t, 'tplddt']); tsrc[t] = 'afdb_api_perresidue'
    else:
        tp[t] = np.nan; tsrc[t] = 'unavailable'
M['tplddt'] = M.target.map(tp)
M['tplddt_source'] = M.target.map(tsrc).fillna('no_hit')
t646 = set(M[~M.new17].target.dropna())
need(f'every best-hit target of the {EXPECT["n_first"]} has a pdbout PDB', all(tsrc[t] == 'pdbout_allatom' for t in t646),
     [t for t in t646 if tsrc[t] != 'pdbout_allatom'])
need(f'{EXPECT["n_first"]}: tplddt equal to F3 models_2004.tsv', np.allclose(
    M[~M.new17].merge(O[['group', 'model', 'tplddt']], on=['group', 'model'], suffixes=('', '_f3')).pipe(
        lambda x: (x.tplddt.fillna(-1) - x.tplddt_f3.fillna(-1)).abs()), 0))
t17 = set(M[M.new17].target.dropna())
need('the 17 best-hit targets are exactly the targets of tplddt_17.tsv', t17 == set(T17.index), (len(t17), len(T17)))
for t in sorted(t17):
    s = T17.loc[t, 'source']
    if tsrc[t] == 'pdbout_allatom':
        ok = s.startswith('P3 pdbout') and abs(tp[t] - T17.loc[t, 'tplddt']) < 0.006
    elif tsrc[t] == 'afdb_api_perresidue':
        ok = s.startswith('AFDB API')
    else:
        ok = s.startswith('not available')
    need('tplddt source of %s consistent with tplddt_17.tsv (%s)' % (t, tsrc[t]), ok)
say('tplddt_source (sequences):', M.tplddt_source.value_counts().to_dict())
say('tplddt_source (17 new):', M[M.new17].tplddt_source.value_counts().to_dict())

# ------------------------------------------------------------------ 6. clusters
C = pd.read_csv(CLUST, sep='\t', header=None, names=['rep', 'member'])
mset = set(M.model)
need(f'cluster file: {EXPECT["n"]} rows, each member exactly once', len(C) == EXPECT['n'] and not C.member.duplicated().any(), len(C))
need(f'every cluster member is one of the {TAG} models (and all {TAG} are members)', set(C.member) == mset)
need('every rep is a member of its own cluster', all(((C.rep == r) & (C.member == r)).any() for r in C.rep.unique()))
need(f'{EXPECT["n_clusters"]} clusters', C.rep.nunique() == EXPECT['n_clusters'], C.rep.nunique())
if fatal:
    say('STOP: checks failed:', fatal); sys.exit(1)
rep_of = dict(zip(C.member, C.rep)); size = C.groupby('rep').size().to_dict()
M['cluster_rep'] = M.model.map(rep_of)
M['cluster_size'] = M.cluster_rep.map(size)
M['is_rep'] = M.model == M.cluster_rep
mix = C.assign(rl=C.rep.map(dict(zip(M.model, M.list))), ml=C.member.map(dict(zip(M.model, M.list))),
               ra=C.rep.map(dict(zip(M.model, M.assembler))), ma=C.member.map(dict(zip(M.model, M.assembler))))
say('clusters: sizes', pd.Series(size).value_counts().sort_index().to_dict())
say('cluster members whose list differs from their rep:', int((mix.rl != mix.ml).sum()),
    '| assembler differs from rep:', int((mix.ra != mix.ma).sum()))
say('17 new: reps', int(M[M.new17].is_rep.sum()), '| non-reps', int((~M[M.new17].is_rep).sum()))

# ------------------------------------------------------------------ outputs
cols = ['group', 'list', 'asm_short', 'assembler', 'orf_id', 'model', 'new17', 'qptm', 'qplddt_raw', 'qplddt',
        'has_afdb_hit', 'hit_source', 'target', 'fident', 'alnlen', 'evalue', 'bits', 'qcov', 'tcov', 'alntmscore',
        'qtmscore', 'ttmscore', 'prob', 'max_bits', 'first_row_is_max_bits', 'n_afdb_hits_info', 'tplddt',
        'tplddt_source', 'cluster_rep', 'cluster_size', 'is_rep', 'pdb']
M[cols].to_csv(OUT + f'models_{TAG}_full.tsv', sep='\t', index=False)
R = M[M.is_rep][cols]
R.to_csv(OUT + f'reps_{TAG}.tsv', sep='\t', index=False)
say('reps', len(R), '| by list x assembler (all):', R.groupby(['list', 'assembler']).size().to_dict())
say('reps with AFDB hit by list x assembler:', R[R.has_afdb_hit].groupby(['list', 'assembler']).size().to_dict())
say('reps without AFDB hit:', R.loc[~R.has_afdb_hit, ['group', 'model']].values.tolist())
say('Fig. 3 population (methanogen-list reps with AFDB hit):', int((R.has_afdb_hit & R.list.eq('methanogen')).sum()))
say('done; checks failed:', fatal if fatal else 'none')
