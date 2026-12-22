#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Added for the deposit: column source_label, sample_id of ERR10493309 (see below), LF line ends. Logic otherwise unchanged.
"""Supplementary Table S1 (TableS1_runs.tsv) for the 661 selected sequences.

All 100 runs of ENA project PRJEB55522 (one row per run, in the order of the manifest) with metadata, read counts, ORF
counts and the number of selected sequences. The columns come from manifest.tsv (build_manifest.py), except the ORF
counts (orf_counts.tsv) and selected_sequences (filter_per_orf_661.tsv). Two points that are not a plain copy:
  - source_label: the sample label of the library in the source study (Fernandez-Guerra et al.), i.e. the column
    figure_names of their public data release (manifest: fg_figure_name); empty for the 13 blanks;
  - sample_id of ERR10493309: KapK-199B instead of KapK-199A. The ENA alias of this run names sample KapK-199A, but the run
    is the capture data of library Lib-48 (extract 48), whose shotgun run ERR10493311 and whose label in the source
    study are KapK-199B.
Checks: against the 663-sequence version of the table ($ANCPROT_PREV_TABLES), only the expected cells differ.
Run: python3 -I build_table_s1_661.py
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import collections
import csv
import os

PER_ORF = paths.WORK + '/04_filter_provenance/a4b_661/filter_per_orf_661.tsv'      # the 661 selected sequences
MANIFEST = paths.WORK + '/00_runs_and_controls/manifest/manifest.tsv'                          # 100 runs (as for the 663 table)
ORF_COUNTS = paths.WORK + '/00_runs_and_controls/orf_counts.tsv'             # complete ORFs per run and assembler
TABLE_663 = paths.PREV_TABLES + '/TableS1_runs.tsv'
OUT_DIR = paths.WORK + '/supplementary_tables/'
OUT = OUT_DIR + 'TableS1_runs.tsv'
N_SELECTED = 661

orf = collections.defaultdict(dict)
for run, asm, n in csv.reader(open(ORF_COUNTS), delimiter='\t'):
    orf[run][asm] = int(n)
sel = collections.Counter(); selx = collections.Counter()
P = list(csv.DictReader(open(PER_ORF), delimiter='\t'))
for r in P:
    sel[r['run']] += 1
    if r['ancient_own_config'] in ('0', 'False', 'false', 'no'): selx[r['run']] += 1
assert len(P) == N_SELECTED and sum(selx.values()) == 0
rows = list(csv.DictReader(open(MANIFEST), delimiter='\t'))
for r in rows:
    r['source_label'] = r['fg_figure_name'] if r['library_type'] == 'sample' else ''
    assert bool(r['source_label']) == (r['library_type'] == 'sample'), r['run_accession']
    if r['run_accession'] == 'ERR10493309':
        assert r['sample_id'] == 'KapK-199A' and r['ext_id'] == '48' and r['source_label'].endswith('KapK-199B')
        r['sample_id'] = 'KapK-199B'
cols = [('run_accession','run_accession'),('library_label','run_name'),('ena_sample_alias','ena_sample_alias'),('library_type','library_type'),('used_in_this_study','used_in_this_study'),('ena_library_name','library'),('ext_id','extract_id'),('sample_id','sample_id'),('source_label','source_label'),('ena_sample_accession','ena_sample_accession'),('site','locality'),('member_unit','stratigraphic_unit'),('method','sequencing_strategy'),('read_count','ena_read_count'),('server_reads_initial','reads_merged'),('server_reads_derep','reads_merged_dedup'),('assemblies_nonempty_of_3','assemblies_with_contigs_of_3')]
out = []
for r in rows:
    d = {new: r[old] for old, new in cols}
    o = orf.get(r['library_label'], {}) if r['library_label'] else {}
    d['orfs_megahit'] = o.get('megahit.config0', 0); d['orfs_carpedeam_safe'] = o.get('carpedeam.configSafe', 0); d['orfs_carpedeam_unsafe'] = o.get('carpedeam.configUnsafe', 0)
    d['orfs_total'] = sum(o.values()); d['contributed_orfs'] = 'yes' if d['orfs_total'] > 0 else 'no'
    if r['used_in_this_study'] != 'yes':
        for k in ('orfs_megahit', 'orfs_carpedeam_safe', 'orfs_carpedeam_unsafe', 'orfs_total', 'contributed_orfs'): d[k] = 'NA'
        d['selected_sequences'] = 'NA'; d['assemblies_with_contigs_of_3'] = 'NA'; d['reads_merged'] = d['reads_merged'] or 'NA'; d['reads_merged_dedup'] = d['reads_merged_dedup'] or 'NA'
        out.append(d); continue
    d['selected_sequences'] = sel.get(r['library_label'], 0)
    out.append(d)
os.makedirs(OUT_DIR, exist_ok=True)
with open(OUT, 'w', newline='') as f:
    w = csv.DictWriter(f, list(out[0].keys()), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(out)
U = [d for d in out if d['used_in_this_study'] == 'yes']
print('rows', len(out), 'used', len(U), 'contributing', sum(d['contributed_orfs'] == 'yes' for d in U), 'orfs', sum(d['orfs_total'] for d in U),
      'selected', sum(d['selected_sequences'] for d in U), 'runs with selected > 0', sum(d['selected_sequences'] > 0 for d in U))
print('unmatched selected runs', set(sel) - {d['run_name'] for d in U})

# ---- checks
new = list(csv.DictReader(open(OUT), delimiter='\t'))
old = list(csv.DictReader(open(TABLE_663), delimiter='\t'))
assert 'selected_not_authenticated_in_own_assembly' not in new[0], 'column must be absent'
assert [c for c in new[0] if c != 'source_label'] == list(old[0].keys()), 'columns differ from the 663 table'
assert [r['run_accession'] for r in new] == [r['run_accession'] for r in old], 'row order differs from the 663 table'
diff = [(n['run_accession'], c, o[c], n[c]) for n, o in zip(new, old) for c in o if n[c] != o[c]]
print('cells that differ from the 663 table:', diff)
assert sorted(diff) == [('ERR10493281', 'selected_sequences', '373', '371'), ('ERR10493309', 'sample_id', 'KapK-199A', 'KapK-199B')], diff
assert sum(int(r['selected_sequences']) for r in new if r['selected_sequences'] != 'NA') == N_SELECTED
print('CHECK PASS: only the expected cells changed (ERR10493281 selected_sequences, ERR10493309 sample_id); column sums to', N_SELECTED)
print('columns (%d):' % len(new[0]), ','.join(new[0].keys()))
print('wrote', OUT)
