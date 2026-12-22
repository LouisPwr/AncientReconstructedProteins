#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""
A4b step 0 (adapted from A4 scripts/00_folded_set.py; GBE revision, Dec 2026).
The NEW selected set (663 sequences) replaces the 2,004 folded sequences. Keys are (run, assembler, orf_id), read from
  $ANCPROT_WORK/03_selection/out/new_set.tsv
(cross-checked against the selection output itself, S2_selection_rerun/out/step4_exact/KapK_{methanogen,methanotroph}.tsv).
Keys that are also among the 2,004 (A4 folded_2004_keys.tsv) take their raw hits from A4's raw_hits_2004.tsv.gz;
for the remaining ("new") keys one grep pattern file per (run, assembler) raw MMseqs2 TSV is written, as in A4.

Usage: python3 -I 00_keys_663.py OUTDIR SCRATCHDIR
Writes: OUTDIR/keys_663.tsv   (run, assembler, assembler_cfg, list, orf_id, in_2004)
        SCRATCHDIR/patterns/<run>.<assembler_cfg>.pat, SCRATCHDIR/raw_files.tsv (new keys only)
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os, re, sys, csv, collections

P3 = paths.RESULTS
RAW = f"{P3}/assembly-prokka-mmseqs-nr"
S2 = paths.WORK + "/03_selection/out"
A4 = paths.WORK + "/04_filter_provenance/a4_2004"
A2CFG = {"megahit": "megahit.config0", "configSafe": "carpedeam.configSafe", "configUnsafe": "carpedeam.configUnsafe"}

out, scratch = sys.argv[1], sys.argv[2]
os.makedirs(f"{scratch}/patterns", exist_ok=True)


def run_of(orf):
    r = re.sub(r"_(mh|carpe)_\d+_\d+$", "", orf)
    assert r != orf, orf
    return r


rows, seen = [], set()
for d in csv.DictReader(open(f"{S2}/new_set.tsv"), delimiter="\t"):
    key = (d["run"], d["assembler"], d["orf_id"])
    assert run_of(d["orf_id"]) == d["run"], key
    assert key not in seen, f"duplicate key {key}"
    seen.add(key)
    rows.append((d["run"], d["assembler"], A2CFG[d["assembler"]], d["list"], d["orf_id"]))
assert len(rows) == 663, len(rows)
# cross-check with the selection output files
sel = set()
for lst in ("methanogen", "methanotroph"):
    with open(f"{S2}/step4_exact/KapK_{lst}.tsv", newline="") as fh:
        for d in csv.DictReader(fh, delimiter="\t"):
            sel.add((run_of(d["query"]), d["assembler"], d["query"], lst))
assert sel == {(r[0], r[1], r[4], r[3]) for r in rows}, "new_set.tsv keys/list differ from step4_exact"

old = set()
with open(f"{A4}/folded_2004_keys.tsv") as fh:
    next(fh)
    for l in fh:
        run, a, cfg, lst, orf = l.rstrip("\n").split("\t")
        old.add((run, a, orf))
with open(f"{out}/keys_663.tsv", "w") as fo:
    fo.write("run\tassembler\tassembler_cfg\tlist\torf_id\tin_2004\n")
    for r in sorted(rows):
        fo.write("\t".join(r) + f"\t{int((r[0], r[1], r[4]) in old)}\n")

by_file = collections.defaultdict(set)
for run, a, cfg, lst, orf in rows:
    if (run, a, orf) not in old:
        by_file[(run, cfg)].add(orf)
with open(f"{scratch}/raw_files.tsv", "w") as fo:
    for (run, cfg), orfs in sorted(by_file.items()):
        fn = f"{RAW}/{run}.raw-derep.prokka.{cfg}.tsv"
        with open(f"{scratch}/patterns/{run}.{cfg}.pat", "w") as fp:
            for o in sorted(orfs):
                fp.write(o + "\t\n")
        fo.write(f"{run}\t{cfg}\t{fn}\t{len(orfs)}\t{os.path.getsize(fn)}\n")
n_old = sum((r[0], r[1], r[4]) in old for r in rows)
print(f"keys={len(rows)} in_2004={n_old} new={len(rows) - n_old} raw_files_for_new={len(by_file)} "
      f"bytes={sum(os.path.getsize(f'{RAW}/{r}.raw-derep.prokka.{c}.tsv') for r, c in by_file)}")
print("by list x assembler:", sorted(collections.Counter((r[3], r[1]) for r in rows).items()))
