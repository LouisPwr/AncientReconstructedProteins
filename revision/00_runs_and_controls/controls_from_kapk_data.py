#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Rebuild the equivalent of Fernandez-Guerra et al. Table S2 (control samples) from the public
2025-kapk-microbial-v2 data tarball (data/cdata, data/taxonomy). Single thread, stdlib only.
usage: controls_from_kapk_data.py <kapk_data/data dir> <outdir>
"""
import sys, gzip, csv, os, collections, math
D, OUT = sys.argv[1], sys.argv[2]
csv.field_size_limit(10**9)

# 1. labels
ctrl = {}   # hash -> label_orig
for r in csv.DictReader(open(f'{D}/cdata/KapK_samples-controls-20221211.tsv'), delimiter='\t'):
    ctrl[r['label']] = r['label_orig']
samp = {}
for r in csv.DictReader(open(f'{D}/cdata/KapK-cdata-manuscript-20221211.tsv'), delimiter='\t'):
    samp[r['label']] = r['label_orig']
allhash = set(ctrl) | set(samp)

# 2. summary (breadth >= 0.01 as in their script)
rows = {}  # (label, ref) -> n_reads
with gzip.open(f'{D}/taxonomy/tp-mapping-filtered.summary.tsv.gz', 'rt') as f:
    rd = csv.DictReader(f, delimiter='\t')
    for r in rd:
        if float(r['breadth']) >= 0.01:
            rows[(r['label'], r['reference'])] = (int(r['n_reads']), float(r['breadth']))
refs = {k[1] for k in rows}
# 3. taxonomy
tax = {}
with open(f'{D}/taxonomy/hires-organelles-viruses-arctic.tax.tsv') as f:
    for line in f:
        a, _, b = line.rstrip('\n').partition('\t')
        if a in refs:
            tax[a] = b
# 4. mdmg (sample column = first 10 chars of label hash)
short2hash = {h[:10]: h for h in allhash}
dmg = {}
with gzip.open(f'{D}/taxonomy/tp-mdmg.weight-1.csv.gz', 'rt') as f:
    hdr = f.readline().rstrip('\n').split(',')
    assert hdr[:5] == ['sample', 'tax_id', 'N_reads', 'damage', 'significance'], hdr[:5]
    for line in f:
        p = line.split(',', 5)
        h = short2hash.get(p[0])
        if h is not None:
            dmg[(h, p[1])] = (float(p[3]), float(p[4]), int(float(p[2])))

def dom(t):
    return t.split(';')[0]
# ---- controls table
w = csv.writer(open(f'{OUT}/controls_S2_equiv.tsv', 'w'), delimiter='\t')
w.writerow(['label_orig', 'reference', 'domain', 'tax_string', 'n_reads', 'breadth', 'damage', 'significance', 'has_mdmg', 'methan_in_tax'])
summ = collections.defaultdict(lambda: collections.Counter())
maxdmg = {}
for (h, ref), (n, b) in sorted(rows.items(), key=lambda kv: (ctrl.get(kv[0][0], 'zz'), -kv[1][0])):
    if h not in ctrl:
        continue
    t = tax.get(ref, 'NA')
    d = dmg.get((h, ref))
    w.writerow([ctrl[h], ref, dom(t), t, n, f'{b:.4f}', '' if d is None else d[0], '' if d is None else d[1], int(d is not None), int('methan' in t.lower())])
    c = summ[ctrl[h]]
    c['n_refs'] += 1; c['n_reads'] += n
    c['dom_' + dom(t)] += 1
    if 'methan' in t.lower(): c['methan_refs'] += 1
    if d is not None:
        c['n_refs_mdmg'] += 1
        maxdmg[ctrl[h]] = max(maxdmg.get(ctrl[h], -1), d[0])
        maxdmg.setdefault(ctrl[h] + '|sig', d[1])
w2 = csv.writer(open(f'{OUT}/controls_summary.tsv', 'w'), delimiter='\t')
doms = sorted({k for c in summ.values() for k in c if k.startswith('dom_')})
w2.writerow(['label_orig', 'n_refs_breadth>=0.01', 'sum_n_reads', 'n_refs_with_mdmg', 'max_damage'] + doms + ['methan_refs'])
for k in sorted(ctrl.values()):
    c = summ.get(k, collections.Counter())
    w2.writerow([k, c['n_refs'], c['n_reads'], c['n_refs_mdmg'], maxdmg.get(k, ''), *[c[d] for d in doms], c['methan_refs']])
# ---- threshold reproduction (eukaryotes in non-control samples, significance>=2)
def lsum_C(x):
    x = sorted(x); n = len(x)
    L = [n]; M = [n]; R = [n]; i = 0
    while i < 8 and L[i] > 1:
        i += 1
        L.append(math.floor(L[i-1] + 1) / 2)
        M.append(math.floor(L[i])); R.append(math.floor(L[i] + 0.5))
    # letters M,H,E,D,C,... correspond to i=1..; 'C' is the 5th
    res = {}
    for j, let in enumerate(['M', 'H', 'E', 'D', 'C', 'B', 'A', 'Z']):
        if j + 1 < len(L):
            lo = (x[int(M[j+1]) - 1] + x[int(R[j+1]) - 1]) / 2
            res[let] = lo
    return res
euk = [dmg[(h, ref)][0] for (h, ref) in rows if h in samp and (h, ref) in dmg and dmg[(h, ref)][1] >= 2 and dom(tax.get(ref, 'NA')) == 'd__Eukaryota']
print('n euk (sample, sig>=2, breadth>=0.01) =', len(euk))
ls = lsum_C(euk)
print('letter-value lower bounds (damage):', {k: round(v, 4) for k, v in ls.items()})
# also: samples-wide stats of archaea/methan
nm = 0; narch = 0
for (h, ref) in rows:
    if h in samp:
        t = tax.get(ref, '')
        narch += dom(t) == 'd__Archaea'
        nm += 'methan' in t.lower()
print('non-control sample (label,ref) rows with breadth>=0.01: total', sum(1 for k in rows if k[0] in samp), 'archaea', narch, 'methan-named', nm)
print('ctrl rows total', sum(1 for k in rows if k[0] in ctrl))
print('n_ctrl_hash_in_summary', len({k[0] for k in rows if k[0] in ctrl}), 'of', len(ctrl))
print('max damage over all control rows with mdmg:', max([v for k, v in maxdmg.items() if '|sig' not in k] or [None]))
