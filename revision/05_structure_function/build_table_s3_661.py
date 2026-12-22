#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# LOGIC CHANGE: re-pointed: the tool outputs it checks against now come from f3 step 4 (kegg_completeness_661.tsv, kegg_tool/661/) instead of the separate S3_661/kegg_tool folder (same tool call, same values); in_fig3C for the check is taken from fig3C_data_661.tsv (step 5). The table itself is computed as before.
"""Supplementary Table S3 (TableS3_kegg_modules.tsv) for the 661 selected sequences (GBE revision, session 3,
2026-12-20).

Adapted from revision/supplementary_tables/build/build_table_s3_663.py (session 2). What changed:
  - completeness, matching KOs and missing KOs now come from the kegg-pathways-completeness tool (v1.3.0, bundled
    module data) run on the pooled KO list of the 661: S3_661/kegg_tool/kegg_completeness_661_tool_118modules.tsv
    (see S3_661/kegg_tool/README.md). The 663 builder took them from our re-implementation (f3_663). Values and
    matching KOs are the same; missing KOs differ for M00176, M00849 and M00880 (equally scoring paths; the tool's
    are taken). As in the tool output (and the 663 table), modules with completeness 0 have no matching or missing
    KOs (empty lists, n = 0);
  - KO support (n_seq_per_matching_ko, n_supporting_seqs) is recomputed for the 661 from the per-sequence KOs in
    S3_661/core/f3_661/eggnog_661.tsv and checked against f3_661/KO_support_661.tsv and
    f3_661/supp_table_kegg_modules_661.tsv;
  - the representative-only columns are recomputed WITH THE TOOL (same call as in kegg_tool/README.md), on the KO
    list of the Foldseek cluster representatives of the 661 (445 representatives; eggnog_661.tsv is_rep), the set
    these columns described in the 663 table and that the Supplement and the letter refer to ("the cluster
    representatives alone ..."). As a check, the tool is also run on the 439 Figure 3 representatives
    (methanogen list, AlphaFold DB hit) and on the pooled 661 list (must reproduce kegg_tool's output byte for byte);
    differences are printed, not written to the table;
  - removed: all first-version columns (completeness_first_version, matching_ko_first_version,
    shown_in_fig3C_first_version, kos_not_recovered_vs_first_version, delta_completeness_vs_first_version). No
    column names our re-implementation (there was none);
  - module metadata (pathway_name, class_level2, pathway_class, energy_metabolism, kegg_definition_tool_v1.3.0) as
    in the 663 table, checked against the tool's bundled data; shown_in_fig3C from f3_661 (checked against the
    tool-based Fig. 3C rule in kegg_tool); same 118 modules in the same order.
Paths are constants at the top. Writes to S3_661/supplementary_tables/ (copied over
revision/supplementary_tables/TableS3_kegg_modules.tsv by hand afterwards) and the tool runs to WORK.
Run: nice -n 19 ionice -c 3 python3 -I build_table_s3_661.py
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import collections
import filecmp
import os
import shutil
import subprocess
import sys

import pandas as pd

F3 = paths.WORK + '/05_structure_function/f3_661/'
TOOL_STEP4 = F3 + 'kegg_completeness_661.tsv'   # f3 step 4: tool output for the 661, all 118 modules
TOOLRAW = F3 + 'kegg_tool/661/kegg_661_pathways.tsv'                  # raw tool output for the 661 (64 modules)
POOLED_LIST = F3 + 'KO_list_661.csv'                                 # pooled KO mentions of the 661 (tool input)
EGG = F3 + 'eggnog_661.tsv'                                  # per-sequence KOs, is_rep, list, AFDB hit
KO_SUPPORT = F3 + 'KO_support_661.tsv'                       # check: KO -> n_seq_661, n_seq_reps_661
KO_LIST_REPS = F3 + 'KO_list_reps_661.csv'                   # check: KO mentions of the representatives
META = F3 + 'supp_table_kegg_modules_661.tsv'                # module metadata, shown_in_fig3C_661, checks
TABLE_663 = paths.PREV_TABLES + '/TableS3_kegg_modules.tsv'   # session-2 table (663), comparison only
VENV = paths.KPC_ENV + '/'
GIVE = VENV + 'bin/give_completeness'
BUNDLED_DEFS = VENV + 'lib/python3.13/site-packages/kegg_pathways_completeness/pathways_data/all_pathways.txt'
WORK = paths.WORK + '/05_structure_function/table_s3_tool_runs/'
OUT_DIR = paths.WORK + '/supplementary_tables/'
OUT = OUT_DIR + 'TableS3_kegg_modules.tsv'
N_MODULES = 118
N_REPS, N_FIG3_REPS = 445, 439

NFAIL = 0


def check(label, ok, info=''):
    global NFAIL
    print('CHECK %s %s %s' % ('PASS' if ok else 'FAIL', label, info))
    NFAIL += 0 if ok else 1


def ks(s):
    return [k for k in str(s).split(',') if k and k != 'nan']


# ------------------------------------------------------------------ inputs
_S4 = pd.read_csv(TOOL_STEP4, sep='\t', dtype=str, keep_default_na=False).set_index('module')
_F3C = pd.read_csv(F3 + 'fig3C_data_661.tsv', sep='\t', dtype=str)
_IN3C = set(_F3C[_F3C.version == 'new661'].module)
T118 = pd.DataFrame({'name': _S4.pathway_name, 'completeness': _S4.completeness_661,
                     'matching_ko': _S4.matching_ko_661, 'missing_ko': _S4.missing_ko_661,
                     'in_fig3C': [str(m in _IN3C) for m in _S4.index]}, index=_S4.index)
M = pd.read_csv(META, sep='\t', dtype=str, keep_default_na=False)
OLD = pd.read_csv(TABLE_663, sep='\t', dtype=str, keep_default_na=False)
A = pd.read_csv(EGG, sep='\t', dtype=str, keep_default_na=False)
A['KOs'] = A.KO_list.apply(ks)
A['is_rep'] = A.is_rep.eq('True')
A['fig3_rep'] = A.is_rep & A.list.eq('methanogen') & A.has_afdb_hit.eq('True')
check('661 sequences, %d representatives, %d Figure 3 representatives' % (N_REPS, N_FIG3_REPS),
      (len(A), int(A.is_rep.sum()), int(A.fig3_rep.sum())) == (661, N_REPS, N_FIG3_REPS),
      (len(A), int(A.is_rep.sum()), int(A.fig3_rep.sum())))
check('118 modules, same set and order in the tool table, f3_661 and the 663 table',
      len(M) == N_MODULES and list(M.module) == list(OLD.module) and set(M.module) == set(T118.index))

# ------------------------------------------------------------------ KO support among the 661
sup = {'all': collections.defaultdict(set), 'reps': collections.defaultdict(set), 'fig3': collections.defaultdict(set)}
for r in A.itertuples():
    for ko in set(r.KOs):
        sid = f'{r.assembler}:{r.orf_id}'
        sup['all'][ko].add(sid)
        if r.is_rep:
            sup['reps'][ko].add(sid)
        if r.fig3_rep:
            sup['fig3'][ko].add(sid)
pooled = [k for k in open(POOLED_LIST).read().strip().split(',') if k]
check('pooled KO list (tool input) = KO mentions of the 661 (multiset), 205 unique KOs',
      collections.Counter(pooled) == collections.Counter(k for ks_ in A.KOs for k in ks_) and len(set(pooled)) == 205,
      (len(pooled), len(set(pooled))))
KS = pd.read_csv(KO_SUPPORT, sep='\t', dtype=str).set_index('KO')
check('per-KO counts = f3_661 KO_support_661.tsv (n_seq_661 and n_seq_reps_661)',
      set(KS.index) == set(sup['all']) and all(int(KS.loc[k, 'n_seq_661']) == len(sup['all'][k]) and
                                               int(KS.loc[k, 'n_seq_reps_661']) == len(sup['reps'].get(k, ())) for k in KS.index))

# ------------------------------------------------------------------ tool runs (representatives; checks)
os.makedirs(WORK, exist_ok=True)
lists = {
    'reps_661': [k for r in A[A.is_rep].itertuples() for k in r.KOs],
    'fig3reps_661': [k for r in A[A.fig3_rep].itertuples() for k in r.KOs],
}
check('representatives KO list = f3_661 KO_list_reps_661.csv (multiset)',
      collections.Counter(lists['reps_661']) ==
      collections.Counter(k for k in open(KO_LIST_REPS).read().strip().split(',') if k))
shutil.copyfile(POOLED_LIST, WORK + 'KO_list_661.csv')
for name, kos in lists.items():
    with open(WORK + f'KO_list_{name}.csv', 'w') as f:   # one comma-separated line, as the tool's -l input
        f.write(','.join(kos))
env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
runs = {'661': 'KO_list_661.csv', 'reps_661': 'KO_list_reps_661.csv', 'fig3reps_661': 'KO_list_fig3reps_661.csv'}
tool = {}
with open(WORK + 'tool_commands.txt', 'w') as cmds:
    for name, lst in runs.items():
        outdir = WORK + f'tool_runs/{name}'
        cmd = [GIVE, '-l', lst, '-o', outdir, '-r', f'kegg_{name}']
        cmds.write(f'# cwd {WORK}\n' + ' '.join(cmd) + '\n')
        p = subprocess.run(cmd, cwd=WORK, env=env, capture_output=True, text=True)
        with open(WORK + f'tool_{name}.log', 'w') as lg:
            lg.write(' '.join(cmd) + '\n' + p.stdout + p.stderr + f'\nexit code {p.returncode}\n')
        if p.returncode != 0:
            sys.exit(f'STOP: tool run {name} failed (exit {p.returncode}); see {WORK}tool_{name}.log')
        fn = f'{outdir}/kegg_{name}_pathways.tsv'
        t = pd.read_csv(fn, sep='\t', dtype=str, keep_default_na=False).set_index('module_accession')
        tool[name] = t
        print(f'tool run {name}: {len(t)} modules > 0 -> {fn}')
check('tool rerun on the pooled 661 list reproduces kegg_tool output byte for byte',
      filecmp.cmp(WORK + 'tool_runs/661/kegg_661_pathways.tsv', TOOLRAW, shallow=False))


def tool_vals(name, m):
    t = tool[name]
    if m in t.index:
        return t.loc[m, 'completeness'], t.loc[m, 'matching_ko'], t.loc[m, 'missing_ko']
    return '0.0', '', ''


def per_ko(kos, s):
    return ';'.join(f'{ko}:{len(sup[s].get(ko, ()))}' for ko in ks(kos))


def nsup(kos, s):
    return len(set(x for ko in ks(kos) for x in sup[s].get(ko, ())))


# ------------------------------------------------------------------ table
rows = []
for _, m in M.iterrows():
    c, mk, mi = tool_vals('661', m['module'])
    rc, rmk, _ = tool_vals('reps_661', m['module'])
    rows.append({
        'module': m['module'], 'pathway_name': m['pathway_name'], 'class_level2': m['class_level2'],
        'pathway_class': m['pathway_class'], 'energy_metabolism': m['energy_metabolism'],
        'shown_in_fig3C': m['shown_in_fig3C_661'], 'kegg_definition_tool_v1.3.0': m['kegg_definition_tool_v1.3.0'],
        'completeness': c, 'n_matching_ko': len(ks(mk)), 'matching_ko': mk,
        'n_missing_ko': len(ks(mi)), 'missing_ko': mi,
        'n_seq_per_matching_ko': per_ko(mk, 'all'), 'n_supporting_seqs': nsup(mk, 'all'),
        'completeness_representatives': rc, 'matching_ko_representatives': rmk,
        'n_seq_per_matching_ko_representatives': per_ko(rmk, 'reps'),
    })
T = pd.DataFrame(rows).astype(str)
# The tool cuts module names at a colon (M00144 'NADH:quinone oxidoreductase, prokaryotes' -> 'NADH').
# Restore the full KEGG name for the reader; no value changes.
FULL_NAMES = {'M00144': 'NADH:quinone oxidoreductase, prokaryotes'}
TOOL_NAMES = dict(zip(T.module, T.pathway_name))
T['pathway_name'] = [FULL_NAMES.get(m, n) for m, n in zip(T.module, T.pathway_name)]

# ------------------------------------------------------------------ checks
defs = dict(l.rstrip('\n').split(':', 1) for l in open(BUNDLED_DEFS) if ':' in l)
check('definitions = the tool\'s bundled all_pathways.txt', all(defs[m].strip() == d.strip() for m, d in
                                                                zip(T.module, T['kegg_definition_tool_v1.3.0'])))
check('pathway names = the names in the tool output table (before restoring cut names)', all(T118.loc[m, 'name'] == n for m, n in TOOL_NAMES.items()))
check('completeness, matching and missing KOs = kegg_tool 118-module table',
      all(float(T118.loc[m, 'completeness']) == float(c) and T118.loc[m, 'matching_ko'] == mk and
          T118.loc[m, 'missing_ko'] == mi for m, c, mk, mi in zip(T.module, T.completeness, T.matching_ko, T.missing_ko)))
check('shown_in_fig3C = kegg_tool in_fig3C (tool-based Fig. 3C rule), 14 modules',
      all(T118.loc[m, 'in_fig3C'] == s for m, s in zip(T.module, T.shown_in_fig3C)) and (T.shown_in_fig3C == 'True').sum() == 14,
      int((T.shown_in_fig3C == 'True').sum()))
Mi = M.set_index('module')
check('n_supporting_seqs = f3_661 n_supporting_seqs_661', all(int(Mi.loc[m, 'n_supporting_seqs_661']) == int(n)
                                                             for m, n in zip(T.module, T.n_supporting_seqs)))
check('n_seq_per_matching_ko = f3_661 n_seq_per_matching_ko_661', all(Mi.loc[m, 'n_seq_per_matching_ko_661'] == v
                                                                     for m, v in zip(T.module, T.n_seq_per_matching_ko)))
same_reps = all(tool_vals('reps_661', m)[:2] == tool_vals('661', m)[:2] for m in T.module)
check(f'the {N_REPS} representatives give the same completeness and matching KOs as the pooled 661 (all 118 modules)', same_reps)
same_fig3 = [m for m in T.module if tool_vals('fig3reps_661', m)[:2] != tool_vals('661', m)[:2]]
print(f'[info] the {N_FIG3_REPS} Figure 3 representatives: modules whose completeness or matching KOs differ from the pooled 661:',
      same_fig3 or 'none')
diff_cnt = [m for m, kos in zip(T.module, T.matching_ko_representatives)
            if per_ko(kos, 'reps') != per_ko(kos, 'fig3')]
print(f'[info] modules whose per-KO representative counts would differ with the {N_FIG3_REPS} Figure 3 representatives '
      f'instead of the {N_REPS} cluster representatives: {len(diff_cnt)} {diff_cnt}')
print('[info] KOs carried by a cluster representative but by no Figure 3 representative:',
      sorted(set(sup['reps']) - set(sup['fig3'])))
check('completeness_representatives = f3_661 completeness_reps_661 (f3 step 4, tool) for all 118',
      all(float(Mi.loc[m, 'completeness_reps_661']) == float(c) for m, c in zip(T.module, T.completeness_representatives)))
check('n_seq_per_matching_ko_representatives = f3_661 n_seq_per_matching_ko_reps_661',
      all(Mi.loc[m, 'n_seq_per_matching_ko_reps_661'] == v for m, v in zip(T.module, T.n_seq_per_matching_ko_representatives)))

# comparison with the 663 table (shared columns)
shared = [c for c in T.columns if c in OLD.columns]
check('every column of the new table was in the 663 table', shared == list(T.columns))
print('columns dropped from the 663 table:', [c for c in OLD.columns if c not in T.columns])
O = OLD.set_index('module')
ndiff = 0
for m, r in T.set_index('module').iterrows():
    for c in shared[1:]:
        o, n = O.loc[m, c], r[c]
        same = (float(o) == float(n)) if c.startswith('completeness') else (o == n)
        if not same:
            ndiff += 1
            print(f'  differs from the 663 table: {m} {c}: {o!r} -> {n!r}')
print('cells that differ from the 663 table:', ndiff)
check('completeness strings identical to the 663 table (all 118)', (T.completeness.values == O.loc[T.module, 'completeness'].values).all())

c = T.completeness.astype(float)
print('modules > 0:', int((c > 0).sum()), '| energy metabolism > 0:', int(((c > 0) & T.energy_metabolism.eq('True')).sum()),
      '| at 100%:', int((c == 100).sum()), '| max:', T.loc[c.idxmax(), 'module'], c.max())
os.makedirs(OUT_DIR, exist_ok=True)
T.to_csv(OUT, sep='\t', index=False)
back = pd.read_csv(OUT, sep='\t', dtype=str, keep_default_na=False)
check('written table reads back identically', back.equals(T))
print(f'written {OUT}: {len(T)} rows, {T.shape[1]} columns')
print('columns:', ','.join(T.columns))
print('checks failed:', NFAIL)
sys.exit(1 if NFAIL else 0)
