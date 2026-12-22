#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Notebook 04 is read from the root of this repository (the run read a clone of the public repository; its code cells are identical).
# Logic unchanged.
"""Step 4 (notebook 04): keep authenticated ORFs.

mode 'substring' : the ORIGINAL notebook code, exec'd verbatim from the public repo's 04_pathway_match.ipynb
                   (= server 04_march_pathway_match.ipynb as run on 2025-03-19; the server copy was later edited to
                   read only '*toxin.tsv'). Keeps a row if its query is a substring of ANY SampleName in
                   ancient_orfs_min100.tsv (all datasets, all assemblers). Used here only to show what the bug admits.
mode 'exact'     : Bug 2 fixed. Keeps a row only if (run, assembler configuration, ORF id) is authenticated in its own
                   assembly. The authenticated set is read from ancient_orfs_min100.tsv, whose Subdir column
                   (<run>.raw-derep.mapping.<megahit.config0|carpedeam.configSafe|carpedeam.configUnsafe>.sorted_clustersMin100)
                   gives run and assembler, and is checked to be identical to the per-assembly authentication of the last
                   session (A1 orf_table_kapk.tsv.gz, ancient_own_config, built from the 115 cluster_report_k3.tsv files).
                   Output format as the notebook (csv.writer, tab, CRLF).
usage: s05_step4_auth_filter.py substring|exact IN_DIR OUT_DIR
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import sys, os, csv, json, re, gzip
mode, tsv_dir, result_dir = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
assert not result_dir.startswith(_os.path.abspath(paths.PROJECT))   # never write into the project tree
ANC = paths.RESULTS + '/other-evals/ancientness/ancient_orfs_min100.tsv'
NB = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', '04_pathway_match.ipynb')
A1 = paths.WORK + '/01_perorf_damage/orf_table_kapk.tsv.gz'
os.makedirs(result_dir, exist_ok=True)
files = sorted(f for f in os.listdir(tsv_dir) if f.endswith('.tsv'))
print(mode, tsv_dir, '->', result_dir, files, flush=True)
if mode == 'substring':
    nb = json.load(open(NB))
    code = [''.join(c['source']) for c in nb['cells'] if c['cell_type'] == 'code']
    g = {}
    exec(code[0], g); exec(code[1], g)          # imports; load_ancient_ids, filter_tsv (verbatim)
    names = g['load_ancient_ids'](ANC)
    for f in files:
        g['filter_tsv'](os.path.join(tsv_dir, f), names, result_dir)
elif mode == 'exact':
    CFG = {'megahit.config0': 'megahit', 'carpedeam.configSafe': 'configSafe', 'carpedeam.configUnsafe': 'configUnsafe'}
    anc = set()
    with open(ANC, newline='') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            sub = r['Subdir']
            m = re.match(r'^(.+)\.raw-derep\.mapping\.(megahit\.config0|carpedeam\.configSafe|carpedeam\.configUnsafe)\.sorted_clustersMin100$', sub)
            if not m: continue
            run, asm = m.group(1), CFG[m.group(2)]
            if 'KapK' not in run: continue         # other datasets (ECO, EMN, GDN, OAK, TAF) are not part of the paper
            orf = re.sub(r'_n\d+$', '', r['SampleName'])
            assert orf.startswith(run + '_'), (orf, run)
            anc.add((run, asm, orf))
    print('authenticated KapK (run, assembler, ORF) keys in ancient_orfs_min100.tsv:', len(anc), flush=True)
    # cross-check with the per-assembly authentication of the last session
    a1 = set()
    with gzip.open(A1, 'rt') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd)
        ib, ia, io, ix = h.index('run'), h.index('assembler'), h.index('orf_id'), h.index('ancient_own_config')
        for r in rd:
            if r[ix] == 'True': a1.add((r[ib], r[ia], r[io]))
    print('per-assembly authentication (A1, cluster reports):', len(a1), '| identical:', a1 == anc, flush=True)
    assert a1 == anc
    for f in files:
        n_in = n_out = 0
        with open(os.path.join(tsv_dir, f), newline='') as inf, open(os.path.join(result_dir, f), 'w', newline='') as outf:
            reader = csv.reader(inf, delimiter='\t'); writer = csv.writer(outf, delimiter='\t')
            header = next(reader); writer.writerow(header)
            iq, iasm = header.index('query'), header.index('assembler')
            for row in reader:
                if not row: continue
                n_in += 1
                q = row[iq]; run = re.split(r'_(?:mh|carpe)_\d+_\d+$', q)[0]
                if (run, row[iasm], q) in anc:
                    writer.writerow(row); n_out += 1
        print(f, 'rows in', n_in, 'kept', n_out, flush=True)
