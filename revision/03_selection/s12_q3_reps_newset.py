#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Logic unchanged.
"""S2 selection rerun, Q3: Foldseek representatives / Fig.-3 statistics for the NEW selection (report only).

Reuses F3_recompute ($ANCPROT_FIRST_VERSION/F3_recompute) logic and inputs exactly:
  - per-model table F3_recompute/models_2004.tsv (best AFDB hit = first = max-bits Foldseek row, pLDDT, pTM, TM ...)
  - Foldseek cluster file P3 .../mergedpdbs/methano_merged_cluster/methano_cluster_cluster.tsv (re-read here; the one
    colliding model name is resolved by md5 of the methano_merged copy, as in F3 01_build_tables.py)
  - cluster handling = F3 01_build_tables.py section 6 (rep kept if it survives; else promote surviving member with the
    highest-bits AFDB best hit, ties -> qtmscore -> pTM -> model name; no-hit fallback by pTM; drop if no survivor);
    the unclustered unsafe namesake (29706_2) is an unclustered singleton, kept iff it survives
  - summary statistics = F3 02_stats_table3.py summ()
Step A reproduces F3's corrected set (surviving = 2,004 minus 185) and stops if it differs from reps_corrected.tsv /
cluster_handling.tsv / 1,150 (543/348/259). Step B: surviving = the 646 modeled sequences of out/new_set.tsv.
Step C: overlap of the new set with A4's clean_subset (683). Every join is on (assembler, orf_id).
Run: cd S2_selection_rerun; OMP_NUM_THREADS=1 nice -n 19 ionice -c 3 python3 scripts/s12_q3_reps_newset.py
Writes only out/q3/* and logs/s12_q3_reps_newset.log.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os, sys, hashlib, collections
import numpy as np
import pandas as pd

F3 = paths.FIRST_VERSION + '/F3_recompute/'
S2 = paths.WORK + '/03_selection/'
OUT = S2 + 'out/q3/'
FS = paths.RESULTS + '/foldseek/'
CLUST = FS + 'mergedpdbs/methano_merged_cluster/methano_cluster_cluster.tsv'
A4 = paths.WORK + '/04_filter_provenance/a4_2004/filter_per_orf.tsv'
NEW = S2 + 'out/new_set.tsv'
MOD = S2 + 'out/modelled_2004.tsv'
GROUPS = ['methanogen_mega', 'methanogen_safe', 'methanogen_unsafe',
          'methanotroph_mega', 'methanotroph_safe', 'methanotroph_unsafe']
os.makedirs(OUT, exist_ok=True)
for f in os.listdir(OUT):
    raise SystemExit('out/q3 is not empty; refusing to overwrite: ' + f)

log = open(S2 + 'logs/s12_q3_reps_newset.log', 'x')
def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); log.write(s + '\n'); log.flush()
def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()
def fail(msg):
    say('STOP:', msg); log.close(); sys.exit(1)

for p in [F3 + 'models_2004.tsv', F3 + 'reps_corrected.tsv', F3 + 'cluster_handling.tsv', CLUST, A4, NEW, MOD]:
    say('input', p, md5(p))

# ---------------------------------------------------------------- per-model table (F3 step 1 output)
M = pd.read_csv(F3 + 'models_2004.tsv', sep='\t')
assert len(M) == 2004 and M[['assembler', 'orf_id']].duplicated().sum() == 0
say('models_2004 rows', len(M), M.groupby('group').size().to_dict())

# spot-check the per-model AFDB best hits against the raw Foldseek TSVs (first row per query)
nchk = nbad = 0
for g in GROUPS:
    first = {}
    with open(FS + 'foldsearch3/%s.tsv' % g) as f:
        for l in f:
            q = l.split('\t', 1)[0]
            if q not in first:
                p = l.rstrip('\n').split('\t'); first[q] = (p[1], float(p[11]), float(p[2]), float(p[15]))
    sub = M[M.group == g]
    for r in sub.itertuples():
        h = first.get(r.model)
        nchk += 1
        if h is None:
            nbad += bool(r.has_afdb_hit)
        elif not (r.has_afdb_hit and r.target == h[0] and r.bits == h[1] and r.fident == h[2] and r.qtmscore == h[3]):
            nbad += 1
say('AFDB best hit re-read from foldsearch3 TSVs: models checked', nchk, '| mismatches with models_2004.tsv:', nbad)
if nbad:
    fail('models_2004.tsv best hits differ from foldsearch3')

# ---------------------------------------------------------------- clusters (re-read, as F3 step 1)
C = pd.read_csv(CLUST, sep='\t', header=None, names=['rep', 'member'])
say('cluster rows', len(C), 'reps', C.rep.nunique(), 'members', C.member.nunique())
name2groups = M.groupby('model').group.apply(list).to_dict()
coll_choice = {}
for nm, gl in name2groups.items():
    if len(gl) > 1:
        mm = md5(FS + 'mergedpdbs/methano_merged/%s.pdb' % nm)
        hits = [g for g in gl if md5(FS + 'mergedpdbs/%s/%s.pdb' % (g, nm)) == mm]
        say('collision', nm, gl, '-> clustered copy (md5):', hits)
        assert len(hits) == 1
        coll_choice[nm] = hits[0]
def grp_of(nm):
    return coll_choice.get(nm, name2groups[nm][0])
C['rep_group'] = C.rep.map(grp_of)
C['member_group'] = C.member.map(grp_of)
key2 = {(g, m): i for i, (g, m) in enumerate(zip(M.group, M.model))}
C['member_idx'] = [key2[(g, m)] for g, m in zip(C.member_group, C.member)]
# consistency with F3's recorded membership
chk = M.loc[C.member_idx, 'cluster_rep_model'].values == C.rep.values
say('cluster membership equals models_2004.cluster_rep_model for all members:', bool(chk.all()),
    '| unclustered models:', M.loc[~M.clustered, ['group', 'orf_id']].values.tolist())
if not chk.all():
    fail('cluster membership mismatch')


def reselect(surv):
    """F3 01_build_tables.py section 6, with excluded = ~surv (boolean Series aligned to M)."""
    excl = ~surv
    recs = []; out_rows = []
    for rep, sub in C.groupby('rep', sort=False):
        idx = list(sub.member_idx)
        mem = M.loc[idx]
        rep_idx = key2[(grp_of(rep), rep)]
        rem = mem[~excl.loc[idx]]
        rep_excl = bool(excl.loc[rep_idx])
        if len(rem) == 0:
            action = 'dropped_all_members_excluded'; new = None
        elif not rep_excl:
            action = 'rep_kept'; new = rep_idx
        else:
            withhit = rem[rem.has_afdb_hit]
            if len(withhit):
                cand = withhit.assign(_n=withhit.model).sort_values(['bits', 'qtmscore', 'qptm', '_n'],
                                                                    ascending=[False, False, False, True])
                action = 'rep_excluded_promoted'
            else:
                cand = rem.assign(_n=rem.model).sort_values(['qptm', '_n'], ascending=[False, True])
                action = 'rep_excluded_promoted_nohit'
            new = cand.index[0]
        recs.append(dict(cluster_rep=rep, cluster_rep_group=grp_of(rep),
                         cluster_rep_assembler=M.loc[rep_idx, 'assembler'],
                         cluster_rep_orf_id=M.loc[rep_idx, 'orf_id'], cluster_size=len(mem),
                         n_excluded=int(excl.loc[idx].sum()), rep_excluded=rep_excl, action=action,
                         new_rep_model=None if new is None else M.loc[new, 'model'],
                         new_rep_group=None if new is None else M.loc[new, 'group'],
                         new_rep_assembler=None if new is None else M.loc[new, 'assembler'],
                         new_rep_orf_id=None if new is None else M.loc[new, 'orf_id'],
                         new_rep_list=None if new is None else M.loc[new, 'list'],
                         new_rep_has_afdb_hit=None if new is None else bool(M.loc[new, 'has_afdb_hit']),
                         size_remaining=len(rem)))
        if new is not None:
            r = M.loc[new].to_dict(); r.update(cluster_rep=rep, action=action, cluster_size=len(mem),
                                               size_remaining=len(rem), note='')
            out_rows.append(r)
    CH = pd.DataFrame(recs)
    for i in M.index[~M.clustered]:
        r = M.loc[i].to_dict()
        r.update(cluster_rep=None, action='unclustered_singleton', cluster_size=1,
                 size_remaining=1 if surv.loc[i] else 0,
                 note='model file overwritten in methano_merged by its configSafe namesake; never clustered')
        if surv.loc[i]:
            out_rows.append(r)
    return CH, pd.DataFrame(out_rows)


def summ(df):
    """F3 02_stats_table3.py summ() (subset of keys reported there)."""
    n = len(df)
    tm = df.qtmscore >= 0.8; pl = df.qplddt >= 90; pt8 = df.qptm >= 0.8; pt5 = df.qptm >= 0.5
    d = dict(n=n,
             n_megahit=int((df.assembler == 'megahit').sum()),
             n_configSafe=int((df.assembler == 'configSafe').sum()),
             n_configUnsafe=int((df.assembler == 'configUnsafe').sum()),
             n_methanogen_list=int((df.list == 'methanogen').sum()),
             n_methanotroph_list=int((df.list == 'methanotroph').sum()),
             TM_ge_0p8=int(tm.sum()), pLDDT_ge_90=int(pl.sum()), pLDDT_ge_90_and_TM_ge_0p8=int((tm & pl).sum()),
             pTM_ge_0p8=int(pt8.sum()), pTM_ge_0p5=int(pt5.sum()),
             pTM_ge_0p8_and_pLDDT_ge_90=int((pt8 & pl).sum()),
             fident_lt_0p4_and_TM_ge_0p8=int(((df.fident < 0.4) & tm).sum()),
             median_fident=df.fident.median(), median_qplddt=df.qplddt.median(), median_tplddt=df.tplddt.median(),
             median_qtmscore=df.qtmscore.median(), median_qptm=df.qptm.median(),
             spearman_qplddt_qptm=df[['qplddt', 'qptm']].corr(method='spearman').iloc[0, 1],
             spearman_qplddt_tplddt=df[['qplddt', 'tplddt']].corr(method='spearman').iloc[0, 1],
             spearman_fident_qtm=df[['fident', 'qtmscore']].corr(method='spearman').iloc[0, 1])
    for k in ['TM_ge_0p8', 'pLDDT_ge_90', 'pLDDT_ge_90_and_TM_ge_0p8', 'pTM_ge_0p8', 'pTM_ge_0p5',
              'pTM_ge_0p8_and_pLDDT_ge_90']:
        d['pct_' + k] = round(100 * d[k] / n, 1) if n else np.nan
    return d


def counts(R, tag):
    say(tag, 'representatives (all lists, with/without hit):', len(R),
        R.groupby(['list', 'assembler']).size().to_dict())
    h = R[R.has_afdb_hit]
    say(tag, 'with AFDB hit, all lists:', len(h), h.groupby(['list', 'assembler']).size().to_dict())
    hm = h[h.list.eq('methanogen')]
    say(tag, 'with AFDB hit, METHANOGEN list:', len(hm), hm.groupby('assembler').size().to_dict())
    return hm, h

# ================================================================ A. reproduce F3 (2,004 minus 185)
say('\n=== A. reproduction of F3_recompute corrected set ===')
CH_a, R_a = reselect(~M.excluded_185.astype(bool))
say('cluster actions', CH_a.action.value_counts().to_dict())
hm_a, h_a = counts(R_a, 'A')
Rf = pd.read_csv(F3 + 'reps_corrected.tsv', sep='\t')
CHf = pd.read_csv(F3 + 'cluster_handling.tsv', sep='\t')
cols = ['group', 'assembler', 'orf_id', 'model', 'action', 'cluster_size', 'size_remaining']
okR = (R_a[cols].reset_index(drop=True).astype(str).equals(Rf[cols].reset_index(drop=True).astype(str)))
ccols = ['cluster_rep', 'cluster_rep_group', 'cluster_size', 'n_excluded', 'rep_excluded', 'action',
         'new_rep_model', 'new_rep_group', 'new_rep_assembler', 'new_rep_list', 'size_remaining']
okC = CH_a[ccols].fillna('NA').astype(str).reset_index(drop=True).equals(
    CHf[ccols].fillna('NA').astype(str).reset_index(drop=True))
n_by = hm_a.groupby('assembler').size().to_dict()
ok1150 = len(hm_a) == 1150 and n_by == {'megahit': 543, 'configSafe': 348, 'configUnsafe': 259}
say('reps identical to F3 reps_corrected.tsv (row by row):', okR, '| cluster handling identical to F3:', okC,
    '| 1,150 (543/348/259):', ok1150)
if not (okR and okC and ok1150):
    fail('reproduction of F3_recompute failed')
S_a = summ(hm_a)
Sf = pd.read_csv(F3 + 'fig3_summary_counts.tsv', sep='\t', index_col=0)['corrected_methanogen']
okS = all(np.isclose(float(Sf[k]), float(v)) for k, v in S_a.items() if k in Sf.index)
say('summary statistics identical to F3 fig3_summary_counts.tsv corrected_methanogen:', okS)
if not okS:
    fail('summary statistics differ from F3')

# ================================================================ B. new set (646 modeled)
say('\n=== B. new selection, surviving = modelled sequences of new_set.tsv ===')
N = pd.read_csv(NEW, sep='\t')
assert len(N) == 663 and N[['assembler', 'orf_id']].duplicated().sum() == 0
Nm = N[N.in_modelled_2004.astype(bool)]
say('new set rows', len(N), '| in_modelled_2004:', len(Nm), '| not modelled:', len(N) - len(Nm))
mkeys = dict(zip(zip(M.assembler, M.orf_id), M.index))
nk = list(zip(Nm.assembler, Nm.orf_id))
miss = [k for k in nk if k not in mkeys]
say('modelled new-set keys found in models_2004 on (assembler, orf_id):', len(nk) - len(miss), '| missing:', miss)
if miss:
    fail('modelled new-set keys missing from models_2004')
# group / list / sequence consistency
grp_ok = all(M.loc[mkeys[k], 'group'] == g for k, g in zip(nk, Nm.modelled_group))
lst_ok = all(M.loc[mkeys[k], 'list'] == l for k, l in zip(nk, Nm.list))
MD = pd.read_csv(MOD, sep='\t')
md5map = dict(zip(zip(MD.assembler, MD.orf_id), MD.seq_md5))
say('modelled_group agrees with models_2004.group:', grp_ok, '| list agrees:', lst_ok,
    '| same_sequence_as_modelled all True:', bool(Nm.same_sequence_as_modelled.all()))
# unmodeled 17: keys absent from the 2,004; how many would be (wrongly) hit by an id-only join
Nn = N[~N.in_modelled_2004.astype(bool)]
nn_in = [k for k in zip(Nn.assembler, Nn.orf_id) if k in mkeys]
ids2004 = collections.defaultdict(set)
for a, o in zip(M.assembler, M.orf_id):
    ids2004[o].add(a)
nn_idonly = [(a, o, sorted(ids2004[o])) for a, o in zip(Nn.assembler, Nn.orf_id) if o in ids2004]
say('17 not-modelled: present in 2,004 on (assembler, orf_id):', len(nn_in),
    '| would match an ORF id of the other CarpeDeam mode in an id-only join:', len(nn_idonly), nn_idonly)
# modeled 646: namesakes in the other CarpeDeam mode
other = {'configSafe': 'configUnsafe', 'configUnsafe': 'configSafe'}
nkset = set(nk)
ns = [(a, o) for a, o in nk if a in other and (other[a], o) in mkeys]
ns_also = [(a, o) for a, o in ns if (other[a], o) in nkset]
say('646 modelled: carpe keys whose ORF id also exists in the 2,004 under the other mode:', len(ns),
    '| of these, namesake itself in the new set:', len(ns_also))
surv = pd.Series(False, index=M.index)
surv.loc[[mkeys[k] for k in nk]] = True
assert int(surv.sum()) == 646
# cross-mode leakage check: every surviving model's (assembler, orf_id) is a new-set key
leak = [k for k in zip(M.assembler[surv], M.orf_id[surv]) if k not in nkset]
say('surviving models whose (assembler, orf_id) is not a new-set key (cross-mode leakage):', len(leak))
say('surviving by group', M[surv].groupby('group').size().to_dict(),
    '| clustered', int(M[surv].clustered.sum()), '| original reps among survivors', int(M[surv].is_original_rep.sum()),
    '| among old 185:', int(M[surv].excluded_185.sum()))

CH_b, R_b = reselect(surv)
ac = CH_b.action.value_counts().to_dict()
say('cluster actions (1,328 clusters)', ac)
say('promoted: from rep assembler -> new rep assembler',
    CH_b[CH_b.action.str.startswith('rep_excluded_promoted')].groupby(
        ['cluster_rep_assembler', 'new_rep_assembler']).size().to_dict())
say('dropped clusters by size: singletons', int(((CH_b.action == 'dropped_all_members_excluded') & (CH_b.cluster_size == 1)).sum()),
    '| multi-member', int(((CH_b.action == 'dropped_all_members_excluded') & (CH_b.cluster_size > 1)).sum()))
say('kept-rep clusters that lost non-rep members:',
    int(((CH_b.action == 'rep_kept') & (CH_b.size_remaining < CH_b.cluster_size)).sum()))
say('unclustered namesake (29706_2 unsafe) survives:', bool(surv[~M.clustered].any()))
hm_b, h_b = counts(R_b, 'B')
# how many of the 646 are representatives; the remainder are absorbed as members of kept clusters
say('surviving sequences that are representatives:', len(R_b), '| absorbed in a cluster with another survivor as rep:',
    646 - len(R_b))

# ================================================================ C. overlap with A4 clean_subset (683)
say('\n=== C. overlap with A4 clean_subset ===')
A = pd.read_csv(A4, sep='\t')
assert len(A) == 2004 and A[['assembler', 'orf_id']].duplicated().sum() == 0
cl = A[A.clean_subset == 1]
say('A4 clean_subset == 1:', len(cl), cl.groupby(['list', 'assembler']).size().to_dict())
ckeys = set(zip(cl.assembler, cl.orf_id))
N['in_clean_subset_683'] = [k in ckeys for k in zip(N.assembler, N.orf_id)]
N['in_A4_2004'] = [k in mkeys for k in zip(N.assembler, N.orf_id)]
allkeys = set(zip(N.assembler, N.orf_id))
say('clean_subset (683) keys in new 663:', len(ckeys & allkeys), '| in new modelled 646:', len(ckeys & nkset))
say('new 663 in clean_subset:', int(N.in_clean_subset_683.sum()), '| new 646 in clean_subset:',
    int(N[N.in_modelled_2004.astype(bool)].in_clean_subset_683.sum()))
say('new 663 in clean_subset by assembler:', N[N.in_clean_subset_683].groupby('assembler').size().to_dict(),
    '| new 646 not in clean_subset by assembler:',
    N[N.in_modelled_2004.astype(bool) & ~N.in_clean_subset_683].groupby('assembler').size().to_dict())
cl_not_new = cl[[k not in allkeys for k in zip(cl.assembler, cl.orf_id)]]
say('clean_subset not in the new set:', len(cl_not_new), cl_not_new.groupby('assembler').size().to_dict())
# id-only join would give
cl_ids = set(cl.orf_id); n_idonly = int(N.orf_id.isin(cl_ids).sum())
say('(for comparison, an id-only join would give', n_idonly, 'of 663 in clean_subset)')
# A4 flags of the 646 that are not in clean_subset
nm646 = N[N.in_modelled_2004.astype(bool)].merge(A[['assembler', 'orf_id', 'ancient_own_config', 'top_hit_on_list',
                                                     'clean_subset']], on=['assembler', 'orf_id'], how='left',
                                                  validate='1:1')
say('646 x A4 (ancient_own_config, top_hit_on_list):',
    nm646.groupby(['ancient_own_config', 'top_hit_on_list']).size().to_dict())

# ================================================================ outputs
summ_tab = pd.DataFrame({'F3_corrected_methanogen_reproduced': summ(hm_a),
                         'newset646_methanogen': summ(hm_b),
                         'newset646_alllists': summ(h_b)})
summ_tab.index.name = 'metric'
summ_tab.to_csv(OUT + 'q3_summary_counts.tsv', sep='\t')
pa = []
for k, df in [('newset646_methanogen', hm_b), ('newset646_alllists', h_b)]:
    for a, sub in df.groupby('assembler'):
        d = summ(sub); d.update(set=k, assembler=a); pa.append(d)
PA = pd.DataFrame(pa)[['set', 'assembler', 'n', 'TM_ge_0p8', 'pLDDT_ge_90', 'pLDDT_ge_90_and_TM_ge_0p8',
                       'pTM_ge_0p8', 'median_fident', 'median_qplddt', 'median_tplddt', 'median_qtmscore',
                       'median_qptm']]
PA.to_csv(OUT + 'q3_counts_by_assembler.tsv', sep='\t', index=False)
CH_b.to_csv(OUT + 'q3_cluster_handling_newset.tsv', sep='\t', index=False)
R_b.drop(columns=[c for c in ['pdb_path'] if c in R_b.columns]).to_csv(OUT + 'q3_reps_newset.tsv', sep='\t',
                                                                         index=False)
N.to_csv(OUT + 'q3_newset_clean_subset_overlap.tsv', sep='\t', index=False)
cl_not_new[['run', 'assembler', 'orf_id', 'list', 'ancient_own_config', 'top_hit_on_list', 'top_hit_accession',
            'top_hit_list']].to_csv(OUT + 'q3_clean_subset_not_in_newset.tsv', sep='\t', index=False)
say('\nsummary (methanogen = Fig.-3 definition):\n' + summ_tab.to_string())
say('\nby assembler:\n' + PA.to_string())
say('done')
log.close()
