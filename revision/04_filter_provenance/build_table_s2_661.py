#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
"""Supplementary Table S2 (TableS2_selection.tsv) for the 661 selected sequences (GBE revision, session 3, 2026-12-20).

Copied from revision/supplementary_tables/build/build_table_s2_663.py (session 2). What changed:
  - input: S3_661/core/a4b_661/filter_per_orf_661.tsv (the A4b per-ORF table filtered to the 661; same columns and
    definitions as A4b_filter_export_663/filter_per_orf_663.tsv); 661 rows instead of 663;
  - the same columns are dropped as for the 663 table (each asserted to hold its constant value first):
    from_36_0_allhits_library, id_collision_other_mode, id_collision_in_recon_list,
    other_mode_namesake_n_reads, clean_subset_aln100;
  - NEW: two per-ORF damage columns from S3_661/core/set_661.tsv (the per-ORF selection step, step 5 of the Methods),
    inserted after ancient_own_cluster and named like the other ancient_own_* columns:
      ancient_own_ct5_pos1          C->T frequency at 5' position 1 on the ORF's own reads (set_661.tsv CT5_1)
      ancient_own_ct5_max_pos1to5   largest C->T frequency over 5' positions 1-5 on its own reads (ct_max_1to5);
                                    the per-ORF step keeps a sequence if this is above 0.05
    No separate read-count column is added: ancient_own_n_reads equals set_661.tsv n_reads for all 661 (checked);
  - the archive/md5 guard of the 663 builder is gone (this script writes only to S3_661/supplementary_tables/);
    the result is copied over revision/supplementary_tables/TableS2_selection.tsv by hand afterwards;
  - new checks: the 661 rows are the 663 table's rows minus the 2 removed sequences (removed_2.tsv), in the same order
    and with every shared value unchanged; clean_subset (sensitivity subset) = 1 for 650 rows; every
    ancient_own_ct5_max_pos1to5 > 0.05 and equal to the maximum of CT5_1..CT5_5.
Paths are constants at the top.
Run: nice -n 19 ionice -c 3 python3 -I build_table_s2_661.py
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import csv
import hashlib
import os

S3 = paths.WORK + '/03_selection/661/'
SRC = paths.WORK + '/04_filter_provenance/a4b_661/filter_per_orf_661.tsv'          # 661 rows, A4b per-ORF columns
SET661 = S3 + 'set_661.tsv'                           # the 661 with the per-ORF damage values
REMOVED = S3 + 'removed_2.tsv'                        # the 2 sequences removed by the per-ORF step
TABLE_663 = paths.PREV_TABLES + '/TableS2_selection.tsv'
OUT_DIR = paths.WORK + '/supplementary_tables/'
OUT = OUT_DIR + 'TableS2_selection.tsv'
N = 661
N_CLEAN = 650
KEY = ('run', 'assembler', 'orf_id')
DROP = {'from_36_0_allhits_library': None, 'id_collision_other_mode': {'0'},
        'id_collision_in_recon_list': {'0'}, 'other_mode_namesake_n_reads': {'NA'}, 'clean_subset_aln100': {'1'}}
NEW_COLS = [('ancient_own_ct5_pos1', 'CT5_1'), ('ancient_own_ct5_max_pos1to5', 'ct_max_1to5')]
INSERT_AFTER = 'ancient_own_cluster'
md5 = lambda f: hashlib.md5(open(f, 'rb').read()).hexdigest()
read = lambda f: list(csv.DictReader(open(f), delimiter='\t', quoting=csv.QUOTE_NONE))
k = lambda r: tuple(r[c] for c in KEY)

rows = read(SRC)
assert len(rows) == N
cols = list(rows[0].keys())
for c, allowed in DROP.items():
    assert c in cols, c
    vals = {r[c] for r in rows}
    if allowed is not None:
        assert vals == allowed, (c, vals)
keep = [c for c in cols if c not in DROP]

# per-ORF damage values (one row per sequence, same 661 keys)
S = {k(r): r for r in read(SET661)}
assert len(S) == N and set(S) == {k(r) for r in rows}, 'set_661.tsv and the A4b table must hold the same 661 keys'
for r in rows:
    s = S[k(r)]
    assert r['ancient_own_n_reads'] == s['n_reads'], ('read count differs', k(r))
    assert s['perorf_pass'] == 'True' and float(s['ct_max_1to5']) > 0.05, k(r)
    assert abs(float(s['ct_max_1to5']) - max(float(s['CT5_%d' % i]) for i in range(1, 6))) < 1e-12, k(r)
    for new, src in NEW_COLS:
        r[new] = s[src]
i = keep.index(INSERT_AFTER) + 1
out_cols = keep[:i] + [c for c, _ in NEW_COLS] + keep[i:]

os.makedirs(OUT_DIR, exist_ok=True)
with open(OUT, 'w') as fo:
    fo.write('\t'.join(out_cols) + '\n')
    for r in rows:
        fo.write('\t'.join(r[c] for c in out_cols) + '\n')

# ---- checks
back = read(OUT)
assert len(back) == N and all(b[c] == r[c] for b, r in zip(back, rows) for c in out_cols)
old = read(TABLE_663)
removed = {k(r) for r in read(REMOVED)}
assert len(removed) == 2 and removed <= {k(r) for r in old}
old_kept = [r for r in old if k(r) not in removed]
assert [k(r) for r in old_kept] == [k(r) for r in back], 'row order must be the 663 order minus the 2 removed'
assert list(old[0].keys()) == keep, 'the shared columns must be those of the 663 table'
ndiff = sum(o[c] != b[c] for o, b in zip(old_kept, back) for c in keep)
assert ndiff == 0, ndiff
n_clean = sum(r['clean_subset'] == '1' for r in back)
assert n_clean == N_CLEAN, n_clean
lists = {}
for r in back:
    lists[r['list']] = lists.get(r['list'], 0) + 1
ct1 = sorted(float(r['ancient_own_ct5_pos1']) for r in back)
print('CHECK PASS: rows = 663 table minus', sorted(x[2] for x in removed), '; shared values unchanged (0 differing cells)')
print('CHECK PASS: clean_subset = 1 for', n_clean, 'of', N, '| list:', lists,
      '| ancient_own_config:', {v: sum(r['ancient_own_config'] == v for r in back) for v in {r['ancient_own_config'] for r in back}})
print('ancient_own_ct5_pos1: min %.4f, median %.4f; ancient_own_ct5_max_pos1to5 min %.4f'
      % (ct1[0], ct1[len(ct1) // 2], min(float(r['ancient_own_ct5_max_pos1to5']) for r in back)))
print(f'written {OUT}: {len(back)} rows, {len(out_cols)} columns (dropped {len(DROP)}: {", ".join(DROP)}; '
      f'added {len(NEW_COLS)}: {", ".join(c for c, _ in NEW_COLS)}); md5 {md5(OUT)}')
print('columns:', ','.join(out_cols))
