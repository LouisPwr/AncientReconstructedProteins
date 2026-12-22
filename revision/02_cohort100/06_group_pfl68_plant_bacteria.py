#!/usr/bin/env python3
# Deposit note: NEW script, written for the deposit (no script of the analysis wrote this table; it was made by
# hand from the same inputs). It reproduces the analysis file group_PFL68_plant_bacteria.tsv byte for byte (checked in
# the deposit test run with the analysis inputs).
"""Per group (P100, F100, Pbase): number of ORFs whose best hit is a protein of PFL68, a plant protein, a bacterial
protein or a protein of another archaeon, with percentages of the group and the number of distinct PFL68 proteins.

The categories are those of 05_subgroup_damage.py: PFL68 = best-hit accession of WGS project JALHVE (isolate PFL68,
block_accession_wgs.tsv); plants = kingdom Viridiplantae; Bacteria = domain Bacteria; other Archaea = domain Archaea
and not PFL68. Plants take precedence over PFL68 and PFL68 over the domain, as in 05 (no accession is in two of them).

Usage: 06_group_pfl68_plant_bacteria.py OUT
Inputs : OUT/orf_groups.tsv.gz (01), OUT/accession_annotation.tsv (03), OUT/block_accession_wgs.tsv (04)
Output : OUT/group_PFL68_plant_bacteria.tsv
Paper  : main text and Supplementary Section S3 (plants 41.9%, PFL68 39.9% of 976 proteins, bacteria 99.7% of the
         ORFs that were not authenticated; random sample: PFL68 13.8%, plants 8.7%, bacteria 48.3%).
Standard library only.
"""
import csv
import gzip
import sys

csv.field_size_limit(2**31 - 1)   # some nr headers (merged records) are very long
D = sys.argv[1]
ann = {r['accession']: r for r in csv.DictReader(open(D + '/accession_annotation.tsv', newline=''), delimiter='\t')}
pfl = {r['accession'] for r in csv.DictReader(open(D + '/block_accession_wgs.tsv', newline=''), delimiter='\t')
       if r['isolate'] == 'PFL68'}
count = {}
pfl_targets = {}
order = []
with gzip.open(D + '/orf_groups.tsv.gz', 'rt', newline='') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        g = r['group']
        if g not in count:
            count[g] = dict(n=0, PFL68=0, plants=0, Bacteria=0, other_Archaea=0)
            pfl_targets[g] = set()
            order.append(g)
        c = count[g]
        c['n'] += 1
        acc = r['top_target']
        a = ann.get(acc, {})
        if a.get('kingdom_euk') == 'Viridiplantae':
            c['plants'] += 1
        elif acc in pfl:
            c['PFL68'] += 1
            pfl_targets[g].add(acc)
        elif a.get('domain') == 'Bacteria':
            c['Bacteria'] += 1
        elif a.get('domain') == 'Archaea':
            c['other_Archaea'] += 1


def pct(x, n):
    return '%.2f' % (100 * x / n)


with open(D + '/group_PFL68_plant_bacteria.tsv', 'w', newline='') as fo:
    w = csv.writer(fo, delimiter='\t', lineterminator='\n')
    w.writerow(['group', 'n', 'PFL68', 'PFL68_pct', 'PFL68_distinct_targets', 'Viridiplantae', 'plant_pct',
                'Bacteria', 'bact_pct', 'other_Archaea', 'other_arch_pct'])
    for g in sorted(order, key=lambda x: {'P100': 0, 'F100': 1, 'Pbase': 2}.get(x, 3)):
        c = count[g]; n = c['n']
        w.writerow([g, n, c['PFL68'], pct(c['PFL68'], n), len(pfl_targets[g]), c['plants'], pct(c['plants'], n),
                    c['Bacteria'], pct(c['Bacteria'], n), c['other_Archaea'], pct(c['other_Archaea'], n)])
print(open(D + '/group_PFL68_plant_bacteria.tsv').read(), end='')
