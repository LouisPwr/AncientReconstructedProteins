#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""
A4 step 0 (NEW code, GBE revision, Dec 2026).
Builds the list of the 2,004 folded sequences, keyed on (run, assembler, orf_id), from the
recovered selection output (server, read-only):
  P3/data/results/assembly-prokka-mmseqs-nr/merged/grouped/pathways/ancientMin100/KapK_uniq_asm/
      KapK_{methanogen,methanotroph}_{mega,safe,unsafe}.txt
and writes one grep pattern file per (run, assembler) raw MMseqs2 TSV ("<orf_id>\t" per line).

Usage: python3 -I 00_folded_set.py OUTDIR SCRATCHDIR
Writes: OUTDIR/folded_2004_keys.tsv  (run, assembler, assembler_cfg, list, orf_id)
        SCRATCHDIR/patterns/<run>.<assembler_cfg>.pat
        SCRATCHDIR/raw_files.tsv     (run, assembler_cfg, raw_tsv_path, n_orfs, bytes)
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os, re, sys, collections

P3 = paths.RESULTS
UNIQ = f"{P3}/assembly-prokka-mmseqs-nr/merged/grouped/pathways/ancientMin100/KapK_uniq_asm"
RAW = f"{P3}/assembly-prokka-mmseqs-nr"
# short name used in KapK_uniq_asm -> (assembler column value in merged files, raw file config tag)
ASM = {"mega": ("megahit", "megahit.config0"),
       "safe": ("configSafe", "carpedeam.configSafe"),
       "unsafe": ("configUnsafe", "carpedeam.configUnsafe")}

out, scratch = sys.argv[1], sys.argv[2]
os.makedirs(f"{scratch}/patterns", exist_ok=True)
rows = []
seen = set()
for lst in ("methanogen", "methanotroph"):
    for a, (acol, cfg) in ASM.items():
        with open(f"{UNIQ}/KapK_{lst}_{a}.txt") as fh:
            for line in fh:
                orf = line.strip()
                if not orf:
                    continue
                run = re.sub(r"_(mh|carpe)_\d+_\d+$", "", orf)
                assert run != orf, orf
                key = (run, acol, orf)
                assert key not in seen, f"duplicate key {key}"
                seen.add(key)
                rows.append((run, acol, cfg, lst, orf))
assert len(rows) == 2004, len(rows)

with open(f"{out}/folded_2004_keys.tsv", "w") as fo:
    fo.write("run\tassembler\tassembler_cfg\tlist\torf_id\n")
    for r in sorted(rows):
        fo.write("\t".join(r) + "\n")

by_file = collections.defaultdict(set)
for run, acol, cfg, lst, orf in rows:
    by_file[(run, cfg)].add(orf)
with open(f"{scratch}/raw_files.tsv", "w") as fo:
    for (run, cfg), orfs in sorted(by_file.items()):
        fn = f"{RAW}/{run}.raw-derep.prokka.{cfg}.tsv"
        with open(f"{scratch}/patterns/{run}.{cfg}.pat", "w") as fp:
            for o in sorted(orfs):
                fp.write(o + "\t\n")
        fo.write(f"{run}\t{cfg}\t{fn}\t{len(orfs)}\t{os.path.getsize(fn)}\n")
print(f"keys={len(rows)} files={len(by_file)} orfs_in_files={sum(len(v) for v in by_file.values())}")
