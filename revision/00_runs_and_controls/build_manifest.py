#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Build manifest.tsv. stdlib only, single thread. Reads (read-only) the server sample list + per-sample stats.
usage: build_manifest.py <manifest_dir>"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import sys, csv, re, os, collections
M = sys.argv[1]
EXT = f'{M}/external'
KD = f'{EXT}/kapk_data'
SRV = paths.PROJECT
csv.field_size_limit(10**9)

ena = list(csv.DictReader(open(f'{EXT}/ena_PRJEB55522.tsv'), delimiter='\t'))
kj = {r['SiteID_Unit_masl_LayerID_SampleID_ExtractID_LibraryID']: r
      for r in csv.DictReader(open(f'{KD}/kjaer2022_Sheet1_DNA_metadata.tsv'), delimiter='\t')}
fg = list(csv.DictReader(open(f'{KD}/data/cdata/KapK-cdata-manuscript-20221211.tsv'), delimiter='\t'))
fgctl = list(csv.DictReader(open(f'{KD}/data/cdata/KapK_samples-controls-20221211.tsv'), delimiter='\t'))
nobloom = {r['label'] for r in csv.DictReader(open(f'{KD}/data/cdata/KapK-cdata-manuscript-20221211-labels-nobloom.tsv'), delimiter='\t')}
def extkey(s):
    m = re.search(r'Ext-([A-Za-z0-9]+)', s); return m.group(1) if m else None
fg_by_ext = collections.defaultdict(list)
for r in fg: fg_by_ext[extkey(r['label_orig'])].append(r)
fgctl_by_ext = {extkey(r['label_orig']): r for r in fgctl}
# F-G initial read counts (their own stats) by label hash
import gzip
fg_init = {}
with gzip.open(f'{KD}/data/stats/all.stats-initial-summary.tsv.gz', 'rt') as f:
    for r in csv.DictReader(f, delimiter='\t'): fg_init[r['label']] = int(r['num_seqs'])
fg_mapped = {}
for l in open(f'{KD}/data/cdata/all.tp-classified-reads.tsv'):
    a, b = l.split(); fg_mapped[a] = int(b)

# server list (the 67 KapK rows; PES001 is an unrelated klapper2023 line in data/sample_files)
srv = {}
for l in open(f'{SRV}/data/sample_files/sample_id_greenland.txt'):
    p = l.rstrip('\n').split('\t')
    if 'KapK' in p[0]: srv[p[1].replace('.fq.gz', '')] = p[0]
# server per-sample read stats + assembly non-empty check
def stat_n(label, kind):
    fn = f'{SRV}/data/results/stats/{label}.stats-initial.txt' if kind == 'initial' else f'{SRV}/data/results/stats/{label}.raw-derep.stats.txt'
    try:
        L = open(fn).read().split('\n')
        h = L[0].split('\t'); v = L[1].split('\t'); return int(v[h.index('num_seqs')])
    except Exception: return ''
asm = {}
for l in open(os.environ['ASM_SIZES']):
    sz, fn = l.split(); s = fn.split('.raw-derep.')[0]; a = fn.split('assm.')[1]
    if fn.endswith('.fasta'): asm.setdefault(s, {})[a] = int(sz)
cols = ['run_accession', 'library_label', 'site', 'member_unit', 'sample_id', 'library_type', 'read_count', 'used_in_this_study',
        'ena_sample_alias', 'ena_library_name', 'ext_id', 'method', 'level', 'fg_figure_name', 'fg_used_in_analysis_nobloom', 'ena_site_prefix',
        'site_conflict', 'sample_id_conflict', 'server_reads_initial', 'server_reads_derep', 'fg_reads_initial', 'assemblies_nonempty_of_3', 'ena_sample_accession', 'notes']
out = csv.writer(open(f'{M}/manifest.tsv', 'w'), delimiter='\t', lineterminator='\n')
out.writerow(cols)
rows = []
for r in ena:
    alias = r['sample_alias']; run = r['run_accession']
    k = kj.get(alias)
    ext = extkey(alias)
    method = 'Capture' if alias.endswith('_C') else 'Shotgun'
    if k and k['Method'] != method: method += '!=' + k['Method']
    blank = k['Sample/Blank'] if k else ''
    notes = []
    ltype = 'sample'
    fgrow = None
    if alias.startswith('NA_'):
        c = fgctl_by_ext.get(ext)
        ltype = 'extraction blank' if (c and c['label_orig'].startswith('EC')) else ('library blank' if (c and c['label_orig'].startswith('LB')) else 'blank?')
        fgname = c['label_orig'] if c else ''
        site = 'none'; mu = ''; sid = ''; ena_site = 'NA'; used_nb = ''; lvl = ''
        fg_init_n = fg_init.get(c['label'], '') if c else ''
    else:
        c = fg_by_ext.get(ext, [None])[0] if fg_by_ext.get(ext) else None
        ena_site = alias.split('_')[0]
        fgname = c['figure_names'] if c else ''
        site = c['site'] if c else ena_site
        mu = c['member_unit'] if c else (k['Member/unit'] if k else '')
        sid = k['Sample ID'] if k else ''
        lvl = k['Level'] if k else ''
        used_nb = ('Yes' if (c and c['figure_names'] in nobloom) else 'No') if c else ''
        fg_init_n = fg_init.get(c['label'], '') if c else ''
    sconf = ''
    if not alias.startswith('NA_') and c and ena_site != site:
        sconf = f'ENA/Kjaer alias site {ena_site} vs Fernandez-Guerra site {site}'
    idconf = ''
    if not alias.startswith('NA_') and c and sid and sid not in c['label_orig']:
        idconf = f'alias sample {sid} vs FG label_orig {c["label_orig"]}'
    if method.startswith('Capture'): fg_init_n = ''
    lab = srv.get(run, '')
    used = 'yes' if lab else 'no'
    if lab and lab.split('_')[0] != alias.split('_')[0]: notes.append('server label prefix differs from ENA alias prefix')
    if lab and lab != alias.split('_Ext')[0] + '_' + lab.rsplit('_', 1)[1]: notes.append(f'server label vs alias base: {lab} vs {alias.split("_Ext")[0]}')
    nonempty = ''
    if lab:
        a = asm.get(lab, {})
        nonempty = sum(1 for v in a.values() if v > 0) if a else 0
    rows.append([run, lab, site, mu, sid, ltype if not alias.startswith('NA_') else ltype, r['read_count'], used, alias, r['library_name'], ext, method, lvl, fgname,
                 used_nb, ena_site, sconf, idconf, stat_n(lab, 'initial') if lab else '', stat_n(lab, 'derep') if lab else '', fg_init_n, nonempty, r['sample_accession'], '; '.join(notes)])
# sibling-run alias consistency (same Ext/Lib, shotgun vs capture)
by = collections.defaultdict(list)
for r in rows:
    if r[5] == 'sample': by[r[10]].append(r)
for e, v in by.items():
    stems = {re.sub(r'_Lib.*$', '', x[8]).replace('_Ext-' + e, '') for x in v}
    if len(stems) > 1:
        for x in v:
            sib = '; '.join(f'{y[0]}={y[8]}' for y in v if y is not x)
            x[23] = (x[23] + '; ' if x[23] else '') + 'ALIAS_CONFLICT_WITH_SIBLING_RUN ' + sib
rows.sort(key=lambda x: (x[7] != 'yes', x[2], x[8]))
for r in rows: out.writerow(r)
print(len(rows), 'rows;', sum(1 for r in rows if r[7] == 'yes'), 'used')
