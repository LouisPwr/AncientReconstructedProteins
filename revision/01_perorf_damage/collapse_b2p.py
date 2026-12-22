#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Collapse one BAM's bam2prof -meta output directory (two tiny .prof files per ORF)
into one long gzipped TSV.

Usage: python3 -I collapse_b2p.py <prof_dir> <bam_base> <out.tsv.gz>

Output columns: bam_base, orf_id, n, end(5p|3p), pos(1..L), A>C ... T>G (12 types,
values copied verbatim as printed by bam2prof). Row `pos` counts from the respective
end (5p file row 1 = 5'-terminal base, 3p file row 1 = 3'-terminal base).
Prints one stats line to stdout:
bam_base, n_files, n_orfs, n_orfs_both_ends, n_bad_files, L
"""
import gzip
import os
import re
import sys

prof_dir, bam_base, out_path = sys.argv[1:4]
prefix = bam_base + ".sorted_"
pat = re.compile(r"^(.*)_n(\d+)_(5p|3p)\.prof$")
TYPES = ["A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "G>A", "G>C", "G>T", "T>A", "T>C", "T>G"]

entries = sorted(e.name for e in os.scandir(prof_dir) if e.name.endswith(".prof"))
seen = {}
n_bad = 0
L_seen = set()
with gzip.open(out_path, "wt", compresslevel=6) as out:
    out.write("\t".join(["bam_base", "orf_id", "n", "end", "pos"] + TYPES) + "\n")
    for name in entries:
        if not name.startswith(prefix):
            n_bad += 1
            sys.stderr.write("unexpected prefix: %s\n" % name)
            continue
        m = pat.match(name[len(prefix):])
        if not m:
            n_bad += 1
            sys.stderr.write("unparsable: %s\n" % name)
            continue
        orf_id, n, end = m.group(1), m.group(2), m.group(3)
        with open(os.path.join(prof_dir, name)) as fh:
            lines = fh.read().rstrip("\n").split("\n")
        if lines[0].split("\t") != TYPES:
            n_bad += 1
            sys.stderr.write("bad header: %s\n" % name)
            continue
        rows = [ln.split("\t") for ln in lines[1:]]
        if any(len(r) != 12 for r in rows):
            n_bad += 1
            sys.stderr.write("bad row width: %s\n" % name)
            continue
        L_seen.add(len(rows))
        for i, r in enumerate(rows, start=1):
            out.write("\t".join([bam_base, orf_id, n, end, str(i)] + r) + "\n")
        seen.setdefault(orf_id, set()).add(end)

n_both = sum(1 for v in seen.values() if len(v) == 2)
print("\t".join(map(str, [bam_base, len(entries), len(seen), n_both, n_bad,
                          ",".join(map(str, sorted(L_seen)))])))
