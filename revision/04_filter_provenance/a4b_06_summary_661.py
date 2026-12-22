#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""
A4b step 6 for the 661-sequence set: counts overall and by list and assembler (filter classes, which hit selected
the ORF, superkingdoms, genus of the selecting entry, sensitivity subset 'clean_subset').

Copied from A4b_filter_export_663/scripts/06_summary_663.py (GBE revision session 2) on 2026-12-20.
What changed:
  - a new first part (marked 'NEW') reads the A4b 663 tables and keeps the rows of the 661 sequences of
    S3 core/set_661.tsv (key run, assembler, orf_id); it writes them as filter_per_orf_661.tsv, filter_matches_661.tsv
    and keys_661.tsv. This is exactly what rerunning A4b 04 on the 661 would give: every row of these tables describes
    one sequence (its own raw nr hits and its single selecting hit) and does not depend on the other sequences.
  - labels 663 -> 661 and in_2004_646 -> in_2004_644 in the summary; nothing else in the summary code changed.
Usage: python3 -I a4b_06_summary_661.py OUTDIR      (OUTDIR = S3 core/a4b_661)
Inputs : A4b_filter_export_663/{filter_per_orf_663,filter_matches_663,keys_663,nr_feb2025_records_663}.tsv,
         S3 core/set_661.tsv
Outputs: OUTDIR/filter_per_orf_661.tsv, filter_matches_661.tsv, keys_661.tsv, summary_counts_661.tsv
         (long format: subset, metric, value, n), summary_tables_661.md
Definitions are A4's (README.md of A4_filter_export). 'selecting target' = the single matched hit (best_matched_*).
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import csv, sys, collections, statistics

O = sys.argv[1]
A4B = paths.WORK + "/04_filter_provenance/a4b_663"
SET = paths.WORK + "/03_selection/661/set_661.tsv"
rd = lambda f: list(csv.DictReader(open(f), delimiter="\t", quoting=csv.QUOTE_NONE))

# ---------------------------------------------------------------- NEW: keep the rows of the 661
keep = {(d["run"], d["assembler"], d["orf_id"]) for d in rd(SET)}
assert len(keep) == 661
for name in ("filter_per_orf", "filter_matches", "keys"):
    src = f"{A4B}/{name}_663.tsv"
    lines = open(src).read().splitlines(keepends=True)
    hdr = lines[0].rstrip("\n").split("\t")
    i = [hdr.index("run"), hdr.index("assembler"), hdr.index("orf_id")]
    body = [l for l in lines[1:] if tuple(l.rstrip("\n").split("\t")[j] for j in i) in keep]
    assert len(lines) - 1 == 663 and len(body) == 661, (name, len(lines) - 1, len(body))
    with open(f"{O}/{name}_661.tsv", "w") as fo:
        fo.write(lines[0] + "".join(body))
    print(f"{name}: {len(lines) - 1} rows -> {len(body)} rows ({O}/{name}_661.tsv)")

# ---------------------------------------------------------------- summary (06_summary_663.py, labels 661)
per = rd(f"{O}/filter_per_orf_661.tsv")
mat = rd(f"{O}/filter_matches_661.tsv")
nr = {d["accession"]: d for d in rd(f"{A4B}/nr_feb2025_records_663.tsv")}
in2004 = {(d["run"], d["assembler"], d["orf_id"]): d["in_2004"] for d in rd(f"{O}/keys_661.tsv")}
assert len(per) == 661 and len(mat) == 661
ASM = ["megahit", "configSafe", "configUnsafe"]
LST = ["methanogen", "methanotroph"]
PO = ["protein-name", "organism-name-only", "secondary-defline-only", "Clostridium-ethanogen-only"]
PV = ["top_raw_hit", "top_hit_after_alnlen100", "lower_ranked_hit"]
for d in per:
    k = (d["run"], d["assembler"], d["orf_id"])
    d["in_2004"] = in2004[k]
    g = nr[d["best_matched_accession"]]
    d["sel_genus"] = g["genus"]
    d["sel_taxonomy_source"] = g["taxonomy_source"]
    d["sel_organism_has_Methanogenium"] = "1" if "Methanogenium" in d["best_matched_organism"] else "0"
    r = int(d["best_matched_rank_raw"])
    d["sel_rank_raw_bin"] = "1" if r == 1 else "2" if r == 2 else "3-5" if r <= 5 else "6-10" if r <= 10 else ">10"
    d["sel_rank_aln100"] = d["best_matched_rank_aln100"]

rows = []


def add(subset, metric, value, n):
    rows.append((subset, metric, value, n))


COLS = ["list", "assembler", "in_2004", "passed_on", "passed_via", "sel_rank_raw_bin", "sel_rank_aln100",
        "best_matched_pattern_location", "best_matched_clostridium_nonmethan", "best_matched_superkingdom",
        "sel_taxonomy_source", "top_hit_on_list", "top_hit_list", "top_hit_passed_on", "top_hit_methan_in_title",
        "top_hit_superkingdom", "top_hit_taxonomy_source", "ancient_own_config", "clean_subset", "clean_subset_aln100",
        "n_matched_hits", "id_collision_other_mode", "from_36_0_allhits_library"]


def block(name, sub):
    add(name, "n_orfs", "all", len(sub))
    for col in COLS:
        for v, n in sorted(collections.Counter(d[col] for d in sub).items()):
            add(name, col, v, n)
        for by, levels in (("list", LST), ("assembler", ASM)):
            for b in levels:
                for v, n in sorted(collections.Counter(d[col] for d in sub if d[by] == b).items()):
                    add(name, f"{col}|{by}={b}", v, n)
    for a, b in (("passed_on", "passed_via"), ("passed_via", "top_hit_on_list"), ("passed_on", "top_hit_passed_on"),
                 ("top_hit_superkingdom", "best_matched_superkingdom"), ("in_2004", "clean_subset")):
        for v, n in sorted(collections.Counter((d[a], d[b]) for d in sub).items()):
            add(name, f"{a} x {b}", "|".join(v), n)
    org = [d for d in sub if d["passed_on"] == "organism-name-only"]
    for v, n in collections.Counter(d["sel_genus"] for d in org).most_common():
        add(name, "selecting_target_genus|passed_on=organism-name-only", v, n)
    for v, n in collections.Counter(d["sel_organism_has_Methanogenium"] for d in org).most_common():
        add(name, "selecting_target_organism_contains_Methanogenium|passed_on=organism-name-only", v, n)
    for v, n in collections.Counter(d["best_matched_organism"] for d in org).most_common():
        add(name, "selecting_target_organism|passed_on=organism-name-only", v, n)
    for v, n in collections.Counter(d["sel_genus"] for d in sub).most_common():
        add(name, "selecting_target_genus", v, n)
    rr = sorted(int(d["best_matched_rank_raw"]) for d in sub)
    if rr:
        add(name, "selecting_hit_rank_raw_median", "value", statistics.median(rr))
        add(name, "selecting_hit_rank_raw_max", "value", rr[-1])
    for v, n in sorted(collections.Counter(int(d["best_matched_rank_raw"]) for d in sub).items()):
        add(name, "selecting_hit_rank_raw", v, n)


block("all_661", per)
block("in_2004_644", [d for d in per if d["in_2004"] == "1"])
block("new_17", [d for d in per if d["in_2004"] == "0"])
clean = [d for d in per if d["clean_subset"] == "1"]
block("clean(ancient_own_config & top_raw_hit_on_list)", clean)
add("all_661", "unique_selecting_accessions", "all", len({d["best_matched_accession"] for d in per}))
for v, n in sorted(collections.Counter(m["pattern_location"] for m in mat).items()):
    add("matches_661", "pattern_location", v, n)
for v, n in sorted(collections.Counter(m["methan_word_pattern_location"] for m in mat).items()):
    add("matches_661", "methan_word_pattern_location", v, n)
with open(f"{O}/summary_counts_661.tsv", "w") as fo:
    fo.write("subset\tmetric\tvalue\tn\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")

# ---------------------------------------------------------------- markdown (A4 07_summary_tables.py style)
out = []
p = lambda s="": out.append(s)


def xtab(rows_, col, title, order=None, by="assembler", bylevels=None):
    bylevels = bylevels or ASM
    vals = order or sorted({r[col] for r in rows_})
    vals = vals + sorted({r[col] for r in rows_} - set(vals))
    p(f"**{title}** (n = {len(rows_)})")
    p()
    p("| " + col + " | " + " | ".join(bylevels) + " | total | % |")
    p("|---|" + "---:|" * (len(bylevels) + 2))
    for v in vals:
        c = [sum(1 for r in rows_ if r[col] == v and r[by] == b) for b in bylevels]
        t = sum(1 for r in rows_ if r[col] == v)
        p(f"| {v} | " + " | ".join(map(str, c)) + f" | {t} | {100 * t / max(1, len(rows_)):.1f} |")
    c = [sum(1 for r in rows_ if r[by] == b) for b in bylevels]
    p("| total | " + " | ".join(map(str, c)) + f" | {len(rows_)} | 100 |")
    p()


def both(rows_, col, title, order=None):
    xtab(rows_, col, title + " - by assembler", order)
    xtab(rows_, col, title + " - by list", order, by="list", bylevels=LST)


p("# Generated cross-tabulations for the 661 selected sequences (a4b_06_summary_661.py)")
p()
p("Definitions: A4_filter_export/README.md. The selecting target is the ORF's single matched hit "
  "(S2_selection_rerun/out/step4_exact), i.e. its best hit with alignment length >= 100.")
p()
p("## A. All 661")
p()
both(per, "passed_on", "Where the selection pattern matched in the selecting target's title (passed_on)", PO)
both(per, "passed_via", "Which hit selected the ORF (passed_via)", PV)
both(per, "sel_rank_raw_bin", "Raw rank of the selecting hit among the ORF's MMseqs2 hits",
     ["1", "2", "3-5", "6-10", ">10"])
xtab(per, "sel_rank_aln100", "Rank of the selecting hit among hits with alnlen >= 100")
both(per, "best_matched_superkingdom", "Superkingdom of the selecting target")
both(per, "top_hit_superkingdom", "Superkingdom of the top raw hit (rank 1)")
xtab(per, "top_hit_superkingdom", "Top raw hit superkingdom by selecting-target superkingdom", by="best_matched_superkingdom",
     bylevels=sorted({d["best_matched_superkingdom"] for d in per}))
both(per, "top_hit_on_list", "Top raw hit on one of the two lists")
both(per, "clean_subset", "clean_subset (ancient_own_config AND top raw hit on a list)")
xtab(per, "clean_subset", "clean_subset by membership in the 2,004", by="in_2004", bylevels=["1", "0"])
both(per, "ancient_own_config", "Authenticated in its own assembly (ancient_own_config)")
both(per, "best_matched_pattern_location", "Raw pattern location in the selecting target's title")
xtab(per, "passed_on", "passed_on by passed_via", PO, by="passed_via", bylevels=PV[:2])
org = [d for d in per if d["passed_on"] == "organism-name-only"]
p("## B. organism-name-only: genus and organism of the selecting target")
p()
xtab(org, "sel_genus", "Genus of the selecting target (taxonomy of nr_feb2025_records_663; taxonomy_source as in A4)")
xtab(org, "sel_organism_has_Methanogenium", "First-defline organism of the selecting target contains 'Methanogenium'")
p("| organism (first defline) | n |")
p("|---|---:|")
for v, n in collections.Counter(d["best_matched_organism"] for d in org).most_common():
    p(f"| {v} | {n} |")
p()
p("## C. ORFs outside clean_subset (top raw hit not on a list)")
p()
p("| run | assembler | orf_id | in_2004 | top_hit_accession | top_hit_title | top_hit_superkingdom | selecting target | rank_raw | selecting title |")
p("|---|---|---|---|---|---|---|---|---:|---|")
for d in per:
    if d["clean_subset"] != "1":
        p(f"| {d['run']} | {d['assembler']} | {d['orf_id']} | {d['in_2004']} | {d['top_hit_accession']} | "
          f"{d['top_hit_title'][:120]} | {d['top_hit_superkingdom']} | {d['best_matched_accession']} | "
          f"{d['best_matched_rank_raw']} | {d['best_matched_title'][:120]} |")
p()
p("## D. The 17 sequences not among the 2,004")
p()
xtab([d for d in per if d["in_2004"] == "0"], "passed_on", "passed_on (17 new)", PO)
xtab([d for d in per if d["in_2004"] == "0"], "clean_subset", "clean_subset (17 new)")
p("## E. Selecting hit")
p()
rr = sorted(int(d["best_matched_rank_raw"]) for d in per)
p(f"raw rank of the selecting hit: rank 1 {rr.count(1)}, rank 2 {rr.count(2)}, rank <= 5 {sum(r <= 5 for r in rr)}, "
  f"rank <= 10 {sum(r <= 10 for r in rr)}, median {statistics.median(rr)}, max {rr[-1]}")
p()
p(f"unique selecting accessions: {len({d['best_matched_accession'] for d in per})}")
p()
nrw = collections.Counter(int(d["n_raw_hits"]) for d in per)
p(f"raw hits per ORF: exactly 621 {nrw[621]}; min {min(nrw)}; max {max(nrw)}")
p()
open(f"{O}/summary_tables_661.md", "w").write("\n".join(out) + "\n")
