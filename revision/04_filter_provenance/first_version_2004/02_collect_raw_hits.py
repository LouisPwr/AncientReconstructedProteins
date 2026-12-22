#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""
A4 step 2 (NEW code, GBE revision, Dec 2026).
Collapses the per-file raw-hit extracts (step 1) into one table with ranks, and checks them.

Raw MMseqs2 TSV (no header, 20 columns, Feb/Mar-2025 easy-search output):
  query target fident alnlen mismatch gapopen qstart qend tstart tend evalue bits qlen tlen qcov tcov
  qorfstart qorfend torfstart torfend
rank_raw     = 1-based position of the row within the ORF's contiguous block in the raw file
               (MMseqs2 writes each query's hits sorted by E-value; rank 1 = top hit).
rank_aln100  = rank among the ORF's rows with alnlen >= 100 (the first filter of notebook 02.AA); NA if alnlen < 100.

Usage: python3 -I 02_collect_raw_hits.py OUTDIR SCRATCHDIR
Inputs : OUTDIR/folded_2004_keys.tsv, SCRATCHDIR/raw_files.tsv, SCRATCHDIR/raw_hits/<run>.<cfg>.tsv
Outputs: OUTDIR/raw_hits_2004.tsv.gz          (all raw hits of the 2,004 ORFs, ranks prepended)
         SCRATCHDIR/accessions_for_nr.txt      (accessions whose Feb-2025 nr record is fetched in step 3:
                                                the top raw hit and the top alnlen>=100 hit of every ORF, plus every
                                                matched accession of ancientMin100/KapK_{methanogen,methanotroph}.tsv;
                                                the latter for taxids and to verify that the list lines are verbatim nr_h)
Prints consistency checks.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import gzip, sys, collections

out, scratch = sys.argv[1], sys.argv[2]
ACOL = {"megahit.config0": "megahit", "carpedeam.configSafe": "configSafe", "carpedeam.configUnsafe": "configUnsafe"}

keys = collections.defaultdict(set)   # (run, cfg) -> set(orf)
with open(f"{out}/folded_2004_keys.tsv") as fh:
    next(fh)
    for line in fh:
        run, acol, cfg, lst, orf = line.rstrip("\n").split("\t")
        keys[(run, cfg)].add(orf)

n_rows = n_extra = n_inv = n_noncontig = 0
per_orf_n = {}
top_accs = set()
with gzip.open(f"{out}/raw_hits_2004.tsv.gz", "wt", compresslevel=6) as fo:
    fo.write("run\tassembler\torf_id\trank_raw\trank_aln100\tn_raw_hits\ttarget\tfident\talnlen\tmismatch\tgapopen\t"
             "qstart\tqend\ttstart\ttend\tevalue\tbits\tqlen\ttlen\tqcov\ttcov\n")
    with open(f"{scratch}/raw_files.tsv") as rf:
        for line in rf:
            run, cfg, fn, n, size = line.rstrip("\n").split("\t")
            want = keys[(run, cfg)]
            blocks = collections.OrderedDict()
            closed = set()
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
                        if prev is not None:
                            closed.add(prev)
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

P3 = paths.RESULTS
AM = f"{P3}/assembly-prokka-mmseqs-nr/merged/grouped/pathways/ancientMin100"
matched_accs = set()
for c in ("methanogen", "methanotroph"):
    with open(f"{AM}/KapK_{c}.tsv", newline="") as fh:
        next(fh)
        for l in fh:
            l = l.rstrip("\r\n")
            if l:
                matched_accs.add(l.split("\t")[1])
print(f"matched accessions (ancientMin100): {len(matched_accs)}; overlap with top-hit accessions: {len(matched_accs & top_accs)}")
top_accs |= matched_accs
with open(f"{scratch}/accessions_for_nr.txt", "w") as fo:
    for a in sorted(top_accs):
        fo.write(a + "\n")
print(f"ORFs with raw hits: {len(per_orf_n)} (expected 2004)")
print(f"raw hit rows written: {n_rows}; over-matched grep lines dropped: {n_extra}")
print(f"non-contiguous query blocks: {n_noncontig}; E-value order inversions within ORF blocks: {n_inv}")
print(f"accessions for nr lookup (top hits + matched): {len(top_accs)}")
ns = sorted(per_orf_n.values())
print(f"raw hits per ORF: min {ns[0]} median {ns[len(ns)//2]} max {ns[-1]}")
