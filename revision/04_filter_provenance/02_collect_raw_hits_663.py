#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""
A4b step 2 (adapted from A4 scripts/02_collect_raw_hits.py; GBE revision, Dec 2026).
Builds raw_hits_663.tsv.gz = every raw MMseqs2 nr hit of the 663 selected ORFs, with ranks, in A4's format:
  - the 646 keys also among the 2,004: rows copied unchanged from A4_filter_export/raw_hits_2004.tsv.gz;
  - the 17 new keys: from the step-1 grep extracts, ranked with A4's code (contiguity / E-value order checked).
rank_raw = 1-based position in the ORF's contiguous block of the raw TSV (sorted by E-value; 1 = top hit);
rank_aln100 = rank among the ORF's rows with alnlen >= 100; NA otherwise.

Usage: python3 -I 02_collect_raw_hits_663.py OUTDIR SCRATCHDIR
Inputs : OUTDIR/keys_663.tsv, SCRATCHDIR/raw_files.tsv, SCRATCHDIR/raw_hits/<run>.<cfg>.tsv,
         A4_filter_export/raw_hits_2004.tsv.gz, A4_filter_export/nr_feb2025_records.tsv,
         S2_selection_rerun/out/step4_exact/KapK_{methanogen,methanotroph}.tsv
Outputs: OUTDIR/raw_hits_663.tsv.gz
         SCRATCHDIR/accessions_needed.txt   (top raw hit, top alnlen>=100 hit and matched target of every ORF)
         SCRATCHDIR/accessions_for_nr.txt   (the subset NOT already in A4's nr_feb2025_records.tsv -> step 3)
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import gzip, sys, csv, re, collections

out, scratch = sys.argv[1], sys.argv[2]
A4 = paths.WORK + "/04_filter_provenance/a4_2004"
S2 = paths.WORK + "/03_selection/out"
ACOL = {"megahit.config0": "megahit", "carpedeam.configSafe": "configSafe", "carpedeam.configUnsafe": "configUnsafe"}
HDR = ("run\tassembler\torf_id\trank_raw\trank_aln100\tn_raw_hits\ttarget\tfident\talnlen\tmismatch\tgapopen\t"
       "qstart\tqend\ttstart\ttend\tevalue\tbits\tqlen\ttlen\tqcov\ttcov\n")

keys_old, keys_new = set(), collections.defaultdict(set)
with open(f"{out}/keys_663.tsv") as fh:
    next(fh)
    for line in fh:
        run, acol, cfg, lst, orf, in2004 = line.rstrip("\n").split("\t")
        if in2004 == "1":
            keys_old.add((run, acol, orf))
        else:
            keys_new[(run, cfg)].add(orf)
print(f"keys in 2004: {len(keys_old)}; new: {sum(len(v) for v in keys_new.values())}")

n_rows = n_extra = n_inv = n_noncontig = n_old_rows = 0
per_orf_n = {}
top_accs = set()
with gzip.open(f"{out}/raw_hits_663.tsv.gz", "wt", compresslevel=6) as fo:
    fo.write(HDR)
    # ---- 646 keys: copy from A4 (unchanged rows)
    cur, block = None, []

    def flush_old(key, block):
        per_orf_n[key] = len(block)
        top_accs.add(block[0][6])
        a100 = [b for b in block if b[4] != "NA"]
        if a100:
            assert a100[0][4] == "1"
            top_accs.add(a100[0][6])

    with gzip.open(f"{A4}/raw_hits_2004.tsv.gz", "rt") as fh:
        h = fh.readline()
        assert h == HDR, h
        for l in fh:
            f = l.rstrip("\n").split("\t")
            key = (f[0], f[1], f[2])
            if key not in keys_old:
                continue
            if key != cur:
                if cur is not None:
                    flush_old(cur, block)
                assert key not in per_orf_n, ("non-contiguous in A4 file", key)
                cur, block = key, []
            block.append(f)
            fo.write(l)
            n_old_rows += 1
        if cur is not None:
            flush_old(cur, block)
    assert set(per_orf_n) == keys_old, len(per_orf_n)
    n_rows += n_old_rows
    # ---- 17 new keys: A4 step-2 code
    with open(f"{scratch}/raw_files.tsv") as rf:
        for line in rf:
            run, cfg, fn, n, size = line.rstrip("\n").split("\t")
            want = keys_new[(run, cfg)]
            blocks = collections.OrderedDict()
            prev = None
            with open(f"{scratch}/raw_hits/{run}.{cfg}.tsv") as fh:
                for l in fh:
                    f = l.rstrip("\n").split("\t")
                    assert len(f) == 20, (fn, l[:200])
                    q = f[0]
                    if q not in want:          # fixed-string grep can over-match; drop
                        n_extra += 1
                        continue
                    if q != prev:
                        if q in blocks:        # non-contiguous block
                            n_noncontig += 1
                        blocks.setdefault(q, [])
                        prev = q
                    blocks[q].append(f)
            missing = want - set(blocks)
            assert not missing, (run, cfg, sorted(missing)[:5])
            for q, rows in blocks.items():
                ev = [float(r[10]) for r in rows]
                n_inv += sum(1 for i in range(1, len(ev)) if ev[i] < ev[i - 1])
                k = 0
                for i, r in enumerate(rows, 1):
                    if int(r[3]) >= 100:
                        k += 1
                        r100 = str(k)
                    else:
                        r100 = "NA"
                    fo.write("\t".join([run, ACOL[cfg], q, str(i), r100, str(len(rows))] + r[1:16]) + "\n")
                    n_rows += 1
                per_orf_n[(run, ACOL[cfg], q)] = len(rows)
                top_accs.add(rows[0][1])
                a100 = [r for r in rows if int(r[3]) >= 100]
                if a100:
                    top_accs.add(a100[0][1])

matched_accs = set()
for c in ("methanogen", "methanotroph"):
    with open(f"{S2}/step4_exact/KapK_{c}.tsv", newline="") as fh:
        next(fh)
        for l in fh:
            l = l.rstrip("\r\n")
            if l:
                matched_accs.add(l.split("\t")[1])
print(f"matched accessions (step4_exact): {len(matched_accs)}; overlap with top-hit accessions: {len(matched_accs & top_accs)}")
need = top_accs | matched_accs
have = set()
with open(f"{A4}/nr_feb2025_records.tsv") as fh:
    next(fh)
    for l in fh:
        have.add(l.split("\t", 1)[0])
miss = sorted(need - have)
with open(f"{scratch}/accessions_needed.txt", "w") as fo:
    fo.write("".join(a + "\n" for a in sorted(need)))
with open(f"{scratch}/accessions_for_nr.txt", "w") as fo:
    fo.write("".join(a + "\n" for a in miss))
print(f"ORFs with raw hits: {len(per_orf_n)} (expected 663); rows copied from A4: {n_old_rows}")
print(f"raw hit rows written: {n_rows}; over-matched grep lines dropped (new keys): {n_extra}")
print(f"new keys: non-contiguous query blocks: {n_noncontig}; E-value order inversions within ORF blocks: {n_inv}")
print(f"accessions needed (top hits + top aln100 hits + matched): {len(need)}; already in A4 nr_feb2025_records: "
      f"{len(need & have)}; to look up: {len(miss)}")
ns = sorted(per_orf_n.values())
print(f"raw hits per ORF: min {ns[0]} median {ns[len(ns)//2]} max {ns[-1]}")
