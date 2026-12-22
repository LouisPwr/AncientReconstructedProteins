#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
"""
A4 step 4 (NEW code, GBE revision, Dec 2026). Builds the Analysis-4 tables for the 2,004 folded sequences.
Every join keys on (run, assembler, orf_id); orf_id alone is not unique (CarpeDeam safe/unsafe share IDs).

Usage: python3 -I 04_build_tables.py OUTDIR
Inputs (server files are read-only):
  OUTDIR/folded_2004_keys.tsv, OUTDIR/raw_hits_2004.tsv.gz, OUTDIR/nr_feb2025_records.tsv (steps 0-3)
  P3/.../grouped/pathways/ancientMin100/KapK_{methanogen,methanotroph}.tsv   (rows that selected the 2,004)
  P3/data/results/pathwayIDs/{methanogen,methanotroph}_ids_nr.csv              (the two ID lists = nr_h records)
  P3/data/results/other-evals/ancientness/ancient_orfs_min100.tsv               (published ancient set)
  $ANCPROT_FIRST_VERSION/recon_damage/folded_2004_id_collision.tsv              (recon list of the 185, cross-check)
Outputs: OUTDIR/filter_matches_all.tsv, OUTDIR/filter_per_orf.tsv, OUTDIR/accessions_matched.tsv,
         OUTDIR/summary_counts.tsv ; consistency checks are printed (saved by the caller to logs/).

Definitions
  pattern               : 'ethanogen' (methanogen list) / 'methanotroph' (methanotroph list); case-sensitive substring,
                          the pattern that reproduces the list content (see methods_provenance.md; INFERRED command).
  first defline         : text before the first \\x01 of the nr_h record; protein = text between the accession and
                          the final '[...]'; organism = text inside the final '[...]'.
  methan-word occurrence: an occurrence of the pattern that is part of a word containing 'methan'
                          ('ethanogen' preceded by 'm' or 'M'; every 'methanotroph' occurrence).
  clostridium_nonmethan : methanogen-list record in which no occurrence of 'ethanogen' is a methan-word occurrence
                          (the record is on the list only through words such as 'autoethanogenum').
  passed_on (per ORF, over the ORF's matched hits, first rule that applies):
      protein-name                : a methan-word occurrence in the first-defline protein name of any matched hit
      organism-name-only          : else, a methan-word occurrence in the first-defline organism of any matched hit
      secondary-defline-only      : else, a methan-word occurrence only in a secondary merged defline
      Clostridium-ethanogen-only  : else (all matched hits are clostridium_nonmethan)
  passed_via (per ORF): top_raw_hit (a matched hit has rank_raw 1) / top_hit_after_alnlen100 (rank_aln100 1 but
                          the raw rank-1 hit has alnlen < 100) / lower_ranked_hit.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import csv, gzip, re, sys, collections, math

O = sys.argv[1]
P3 = paths.RESULTS
AM = f"{P3}/assembly-prokka-mmseqs-nr/merged/grouped/pathways/ancientMin100"
IDS = {"methanogen": f"{P3}/pathwayIDs/methanogen_ids_nr.csv",
       "methanotroph": f"{P3}/pathwayIDs/methanotroph_ids_nr.csv"}
PAT = {"methanogen": "ethanogen", "methanotroph": "methanotroph"}
ANC = f"{P3}/other-evals/ancientness/ancient_orfs_min100.tsv"
COLL = paths.FIRST_VERSION + "/recon_damage/folded_2004_id_collision.tsv"
LIB36 = "69_B2_100_L0_KapK-12-1-36_0"
CFG2A = {"megahit.config0": "megahit", "carpedeam.configSafe": "configSafe", "carpedeam.configUnsafe": "configUnsafe"}
METHAN = re.compile("methan", re.I)
checks = []


def chk(name, ok, detail=""):
    checks.append((name, "PASS" if ok else "FAIL", detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")


def run_of(orf):
    return re.sub(r"_(mh|carpe)_\d+_\d+$", "", orf)


# ---------------------------------------------------------------- folded set
folded = {}
with open(f"{O}/folded_2004_keys.tsv") as fh:
    next(fh)
    for l in fh:
        run, a, cfg, lst, orf = l.rstrip("\n").split("\t")
        folded[(run, a, orf)] = lst
chk("folded set size 2004", len(folded) == 2004, str(len(folded)))

# ---------------------------------------------------------------- ID lists (verbatim nr_h records)
title, onlist = {}, {}
list_lines = collections.Counter()
for c, fn in IDS.items():
    with open(fn, "rb") as fh:
        for raw in fh:
            s = raw.replace(b"\x00", b"").rstrip(b"\n").decode("utf-8", "replace").lstrip()
            if not s:
                continue
            list_lines[c] += 1
            acc = s.split(" ", 1)[0]
            assert acc not in onlist or onlist[acc] == c, f"accession on both lists: {acc}"
            onlist[acc] = c
            title[acc] = s
chk("list sizes 52625 / 31932", (list_lines["methanogen"], list_lines["methanotroph"]) == (52625, 31932),
    f"{list_lines['methanogen']} / {list_lines['methanotroph']}")
chk("list accessions unique and lists disjoint", len(onlist) == sum(list_lines.values()), str(len(onlist)))

# ---------------------------------------------------------------- Feb-2025 nr records (step 3)
nrrec = {}
with open(f"{O}/nr_feb2025_records.tsv") as fh:
    r = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
    for d in r:
        nrrec[d["accession"]] = d

# ---------------------------------------------------------------- matched rows (filter output after damage filter)
matched = []
for c in ("methanogen", "methanotroph"):
    with open(f"{AM}/KapK_{c}.tsv", newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for d in r:
            matched.append((c, d))
chk("matched rows 12908 + 73 = 12981", len(matched) == 12981, str(len(matched)))
want = collections.defaultdict(set)
for c, d in matched:
    key = (run_of(d["query"]), d["assembler"], d["query"])
    assert key in folded, key
    assert folded[key] == c, (key, c)
    want[key].add(d["target"])
chk("each matched accession is on the list of its class", all(onlist.get(d["target"]) == c for c, d in matched), "")
chk("all matched hits have alnlen >= 100", all(int(d["alnlen"]) >= 100 for _, d in matched), "")

# ---------------------------------------------------------------- raw hits (step 2), streamed
top, top100, rawsel = {}, {}, {}
nraw = collections.Counter()
on_list_n = collections.Counter()
best_onlist = {}
n_dup_target = 0
targets_seen = collections.defaultdict(set)
with gzip.open(f"{O}/raw_hits_2004.tsv.gz", "rt") as fh:
    r = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
    for d in r:
        key = (d["run"], d["assembler"], d["orf_id"])
        t = d["target"]
        if t in targets_seen[key]:
            n_dup_target += 1
        targets_seen[key].add(t)
        nraw[key] += 1
        if d["rank_raw"] == "1":
            top[key] = d
        if d["rank_aln100"] == "1":
            top100[key] = d
        if t in want.get(key, ()):
            rawsel[(key, t)] = d
        if t in onlist:
            on_list_n[key] += 1
            if key not in best_onlist:
                best_onlist[key] = d
del targets_seen
chk("every folded ORF has raw hits", all(k in top for k in folded), f"{sum(1 for k in folded if k in top)}")
chk("no duplicate target within an ORF's raw hits", n_dup_target == 0, str(n_dup_target))
chk("n_raw_hits column == counted rows", all(int(top[k]["n_raw_hits"]) == nraw[k] for k in folded), "")

mk = collections.defaultdict(list)
n_val_mismatch = 0
for c, d in matched:
    key = (run_of(d["query"]), d["assembler"], d["query"])
    rw = rawsel.get((key, d["target"]))
    assert rw is not None, ("matched hit not in raw TSV", key, d["target"])
    for col in ("fident", "alnlen", "qcov", "tcov", "qlen", "tlen", "qstart", "qend"):
        if abs(float(rw[col]) - float(d[col])) > 1e-9:
            n_val_mismatch += 1
    ev1, ev2 = float(rw["evalue"]), float(d["evalue"])
    if not (ev1 == ev2 or (ev1 > 0 and abs(ev1 - ev2) / ev1 < 1e-3)):
        n_val_mismatch += 1
    mk[key].append((c, d, rw))
chk("every matched (ORF, target) found in the raw TSV with identical fident/alnlen/qcov/tcov/qlen/tlen/qstart/qend/evalue",
    n_val_mismatch == 0, f"value mismatches {n_val_mismatch}")
chk("every folded ORF has >= 1 matched row", all(k in mk for k in folded), str(len(mk)))

# list titles == nr_h records read directly from the DB
n_eq = n_ne = n_na = 0
for acc in {d["target"] for _, d in matched}:
    rec = nrrec.get(acc)
    if rec is None or rec["nr_h_title"] == "NA":
        n_na += 1
    elif rec["nr_h_title"] == title[acc].replace("\x01", " ||| "):
        n_eq += 1
    else:
        n_ne += 1
chk("matched-accession titles in the ID lists are byte-identical to nr_h records of $ANCPROT_NR_DB",
    n_ne == 0 and n_na == 0, f"identical {n_eq}, different {n_ne}, not retrieved {n_na}")


# ---------------------------------------------------------------- title parsing
def split_defline(d):
    m = re.search(r"\[([^\]]*)\]\s*$", d)
    org = m.group(1).strip() if m else ""
    head = d[: m.start()] if m else d
    prot = head.split(" ", 1)[1].strip() if " " in head else ""
    return prot, org, (m.start(1) if m else None)


def occ_flags(t, lst):
    """Locate every occurrence of the list's pattern in the full title.
    Returns raw flags (protein, organism, secondary) and methan-word flags (protein, organism, secondary)."""
    pat = PAT[lst]
    defl = t.split("\x01")
    first = defl[0]
    prot, org, ostart = split_defline(first)
    pstart = len(first.split(" ", 1)[0]) + 1
    raw_f = [False, False, False]
    mw_f = [False, False, False]
    pos = 0
    for di, dl in enumerate(defl):
        for m in re.finditer(pat, dl):
            i = m.start()
            mw = (lst == "methanotroph") or (i > 0 and dl[i - 1] in "mM")
            if di > 0:
                loc = 2
            elif ostart is not None and i >= ostart:
                loc = 1
            else:
                loc = 0
            raw_f[loc] = True
            if mw:
                mw_f[loc] = True
    return prot, org, len(defl), raw_f, mw_f


def loc_label(f):
    if f[0] and f[1]:
        return "protein+organism"
    if f[0]:
        return "protein"
    if f[1]:
        return "organism"
    if f[2]:
        return "secondary_defline_only"
    return "none"


def hit_info(acc, lst):
    t = title[acc]
    prot, org, nd, rf, mf = occ_flags(t, lst)
    return dict(prot=prot, org=org, nd=nd, raw=rf, mw=mf, raw_loc=loc_label(rf), mw_loc=loc_label(mf),
                clost=int(lst == "methanogen" and not any(mf)),
                methan_prot=int(bool(METHAN.search(prot))), methan_org=int(bool(METHAN.search(org))),
                methan_any=int(bool(METHAN.search(t))), clostridium_word=int("Clostridium" in t),
                title=t.replace("\x01", " ||| "))


def fmt_bool(x):
    return "1" if x else "0"


# ---------------------------------------------------------------- ancient set, config-aware
anc = {}           # (run, asm, orf) -> (cluster, n)
with open(ANC) as fh:
    next(fh)
    for l in fh:
        p = l.split("\t", 3)
        sub, cl, sn = p[0], p[1], p[2]
        if "KapK" not in sub:
            continue
        m = re.match(r"(.+)\.raw-derep\.mapping\.(megahit\.config0|carpedeam\.configSafe|carpedeam\.configUnsafe)"
                     r"\.sorted_clustersMin100$", sub)
        assert m, sub
        m2 = re.match(r"(.+)_n(\d+)$", sn)
        anc[(m.group(1), CFG2A[m.group(2)], m2.group(1))] = (cl, int(m2.group(2)))
coll_recon = set()
with open(COLL) as fh:
    next(fh)
    for l in fh:
        tag, orf, a = l.rstrip("\n").split("\t")
        coll_recon.add((run_of(orf), a, orf))
OTHER = {"configSafe": "configUnsafe", "configUnsafe": "configSafe"}

# ---------------------------------------------------------------- filter_matches_all.tsv
acc_agg = collections.defaultdict(lambda: {"orfs": set(), "asm": set(), "runs": set()})
mrows = []
for key, lst_rows in mk.items():
    run, a, orf = key
    for c, d, rw in lst_rows:
        acc = d["target"]
        hi = hit_info(acc, c)
        rec = nrrec.get(acc, {})
        mrows.append([run, a, orf, c, acc, int(rw["rank_raw"]), rw["rank_aln100"], int(rw["n_raw_hits"]),
                      fmt_bool(rw["rank_raw"] == "1"), d["fident"], d["alnlen"], d["qcov"], d["tcov"], d["evalue"],
                      d["bits"], hi["prot"], hi["org"], hi["nd"], PAT[c],
                      fmt_bool(hi["raw"][0]), fmt_bool(hi["raw"][1]), fmt_bool(hi["raw"][2] and not (hi["raw"][0] or hi["raw"][1])),
                      hi["raw_loc"], hi["mw_loc"] if any(hi["mw"]) else "none(nonmethan_word_only)",
                      hi["methan_prot"], hi["methan_org"], hi["methan_any"], hi["clost"],
                      rec.get("taxid", "NA"), rec.get("superkingdom", "NA"), rec.get("phylum", "NA"),
                      rec.get("taxonomy_source", "NA"), hi["title"]])
        g = acc_agg[(acc, c)]
        g["orfs"].add(key); g["asm"].add(a); g["runs"].add(run)
mrows.sort(key=lambda x: (x[0], x[1], x[2], x[5]))
MH = ["run", "assembler", "orf_id", "list", "accession", "rank_raw", "rank_aln100", "n_raw_hits", "is_top_raw_hit",
      "fident", "alnlen", "qcov", "tcov", "evalue", "bits", "first_defline_protein", "first_defline_organism",
      "n_deflines", "selection_pattern", "pattern_in_protein", "pattern_in_organism",
      "pattern_in_secondary_defline_only", "pattern_location", "methan_word_pattern_location",
      "methan_in_protein", "methan_in_organism", "methan_anywhere_in_title", "clostridium_nonmethan",
      "taxid", "superkingdom", "phylum", "taxonomy_source", "nr_h_title_feb2025"]
with open(f"{O}/filter_matches_all.tsv", "w") as fo:
    fo.write("\t".join(MH) + "\n")
    for r in mrows:
        fo.write("\t".join(map(str, r)) + "\n")
chk("filter_matches_all rows 12981", len(mrows) == 12981, str(len(mrows)))
chk("unique matched accessions 6423", len({r[4] for r in mrows}) == 6423, str(len({r[4] for r in mrows})))

# ---------------------------------------------------------------- accessions_matched.tsv
AH = ["accession", "list", "selection_pattern", "n_folded_orfs_matched", "assemblers", "n_runs", "pattern_location",
      "methan_word_pattern_location", "methan_anywhere_in_title", "clostridium_nonmethan", "taxid", "superkingdom",
      "phylum", "genus", "taxonomy_source", "first_defline_protein", "first_defline_organism", "n_deflines", "nr_h_title_feb2025"]
with open(f"{O}/accessions_matched.tsv", "w") as fo:
    fo.write("\t".join(AH) + "\n")
    for (acc, c), g in sorted(acc_agg.items()):
        hi = hit_info(acc, c)
        rec = nrrec.get(acc, {})
        fo.write("\t".join(map(str, [acc, c, PAT[c], len(g["orfs"]), ",".join(sorted(g["asm"])), len(g["runs"]),
                                     hi["raw_loc"], hi["mw_loc"] if any(hi["mw"]) else "none(nonmethan_word_only)",
                                     hi["methan_any"], hi["clost"], rec.get("taxid", "NA"),
                                     rec.get("superkingdom", "NA"), rec.get("phylum", "NA"), rec.get("genus", "NA"),
                                     rec.get("taxonomy_source", "NA"), hi["prot"], hi["org"], hi["nd"], hi["title"]])) + "\n")
chk("accessions_matched rows = unique (accession, list)", len(acc_agg) == 6423, str(len(acc_agg)))


# ---------------------------------------------------------------- filter_per_orf.tsv
def top_title_info(acc):
    """Feb-2025 nr record of any accession (list title if on a list, else nr_h via step 3)."""
    rec = nrrec.get(acc)
    if acc in title:
        t = title[acc]
    elif rec and rec["nr_h_title"] != "NA":
        t = rec["nr_h_title"].replace(" ||| ", "\x01")
    else:
        t = ""
    first = t.split("\x01")[0]
    prot, org, _ = split_defline(first) if t else ("", "", None)
    return t.replace("\x01", " ||| "), prot, org, rec or {}


per = []
for key in sorted(folded):
    run, a, orf = key
    lst = folded[key]
    mm = sorted(mk[key], key=lambda x: int(x[2]["rank_raw"]))
    best_c, best_d, best_rw = mm[0]
    bhi = hit_info(best_d["target"], best_c)
    his = [hit_info(d["target"], c) for c, d, rw in mm]
    if any(h["mw"][0] for h in his):
        passed_on = "protein-name"
    elif any(h["mw"][1] for h in his):
        passed_on = "organism-name-only"
    elif any(h["mw"][2] for h in his):
        passed_on = "secondary-defline-only"
    else:
        assert all(h["clost"] for h in his)
        passed_on = "Clostridium-ethanogen-only"
    ranks = [int(rw["rank_raw"]) for _, _, rw in mm]
    r100 = [rw["rank_aln100"] for _, _, rw in mm]
    if 1 in ranks:
        via = "top_raw_hit"
    elif "1" in r100:
        via = "top_hit_after_alnlen100"
    else:
        via = "lower_ranked_hit"
    tp = top[key]
    t_title, t_prot, t_org, t_rec = top_title_info(tp["target"])
    top_list = onlist.get(tp["target"], "none")
    if top_list != "none":
        thi = hit_info(tp["target"], top_list)
        if thi["mw"][0]:
            top_loc = "protein-name"
        elif thi["mw"][1]:
            top_loc = "organism-name-only"
        elif thi["mw"][2]:
            top_loc = "secondary-defline-only"
        else:
            top_loc = "Clostridium-ethanogen-only"
    else:
        top_loc = "NA"
    a100 = top100.get(key)
    n_on_list = on_list_n[key]
    bol = best_onlist.get(key)
    own = anc.get(key)
    oth = anc.get((run, OTHER[a], orf)) if a in OTHER else None
    anc_own = own is not None
    coll = (not anc_own) and oth is not None
    per.append(dict(
        run=run, assembler=a, orf_id=orf, list=lst,
        from_36_0_allhits_library=fmt_bool(run == LIB36),
        ancient_own_config=fmt_bool(anc_own), ancient_own_n_reads=own[1] if own else "NA",
        ancient_own_cluster=own[0] if own else "NA",
        id_collision_other_mode=fmt_bool(coll), id_collision_in_recon_list=fmt_bool(key in coll_recon),
        other_mode_namesake_n_reads=oth[1] if (coll and oth) else "NA",
        n_raw_hits=nraw[key], n_raw_hits_on_list=n_on_list,
        best_onlist_raw_accession=bol["target"] if bol else "NA", best_onlist_raw_rank=bol["rank_raw"] if bol else "NA",
        n_matched_hits=len(mm),
        passed_on=passed_on, passed_via=via,
        best_matched_accession=best_d["target"], best_matched_rank_raw=best_rw["rank_raw"],
        best_matched_rank_aln100=best_rw["rank_aln100"], best_matched_fident=best_d["fident"],
        best_matched_alnlen=best_d["alnlen"], best_matched_qcov=best_d["qcov"], best_matched_tcov=best_d["tcov"],
        best_matched_evalue=best_d["evalue"], best_matched_pattern_location=bhi["raw_loc"],
        best_matched_clostridium_nonmethan=bhi["clost"],
        best_matched_superkingdom=nrrec.get(best_d["target"], {}).get("superkingdom", "NA"),
        best_matched_protein=bhi["prot"], best_matched_organism=bhi["org"], best_matched_title=bhi["title"],
        top_hit_accession=tp["target"], top_hit_fident=tp["fident"], top_hit_alnlen=tp["alnlen"],
        top_hit_qcov=tp["qcov"], top_hit_tcov=tp["tcov"], top_hit_evalue=tp["evalue"], top_hit_bits=tp["bits"],
        top_hit_on_list=fmt_bool(top_list != "none"), top_hit_list=top_list, top_hit_passed_on=top_loc,
        top_hit_methan_in_title=fmt_bool(bool(METHAN.search(t_title))),
        top_hit_taxid=t_rec.get("taxid", "NA"), top_hit_superkingdom=t_rec.get("superkingdom", "NA"),
        top_hit_phylum=t_rec.get("phylum", "NA"), top_hit_genus=t_rec.get("genus", "NA"),
        top_hit_taxonomy_source=t_rec.get("taxonomy_source", "NA"),
        top_hit_protein=t_prot, top_hit_organism=t_org, top_hit_title=t_title,
        top_aln100_accession=a100["target"] if a100 else "NA", top_aln100_rank_raw=a100["rank_raw"] if a100 else "NA",
        top_aln100_on_list=fmt_bool(a100 is not None and a100["target"] in onlist),
        clean_subset=fmt_bool(anc_own and top_list != "none"),
        clean_subset_aln100=fmt_bool(anc_own and a100 is not None and a100["target"] in onlist),
    ))
PH = list(per[0].keys())
with open(f"{O}/filter_per_orf.tsv", "w") as fo:
    fo.write("\t".join(PH) + "\n")
    for d in per:
        fo.write("\t".join(str(d[h]) for h in PH) + "\n")

# ---------------------------------------------------------------- checks on per-ORF table
chk("per-ORF rows 2004", len(per) == 2004, str(len(per)))
chk("id_collision (config-aware recompute) == recon list of 185",
    {(d["run"], d["assembler"], d["orf_id"]) for d in per if d["id_collision_other_mode"] == "1"} == coll_recon,
    f"{sum(d['id_collision_other_mode'] == '1' for d in per)} vs {len(coll_recon)}")
chk("every folded ORF is ancient in its own config or via the other-mode namesake",
    all(d["ancient_own_config"] == "1" or d["id_collision_other_mode"] == "1" for d in per), "")
chk("top raw hit titles retrieved for all ORFs", all(d["top_hit_title"] for d in per),
    f"{sum(1 for d in per if d['top_hit_title'])}")
non36 = [d for d in per if d["from_36_0_allhits_library"] == "0"]
chk("outside 36_0 the matched hit is always the pipeline top hit (rank_aln100 == 1)",
    all(d["best_matched_rank_aln100"] == "1" for d in non36) and all(d["n_matched_hits"] == 1 for d in non36),
    f"{sum(d['best_matched_rank_aln100'] == '1' for d in non36)}/{len(non36)}; "
    f"n_matched>1: {sum(d['n_matched_hits'] > 1 for d in non36)}")

# ---------------------------------------------------------------- summary counts
rows = []


def add(subset, metric, value, n):
    rows.append((subset, metric, value, n))


def block(name, sub, use_top=False):
    add(name, "n_orfs", "all", len(sub))
    for col in ("list", "assembler", "passed_via", "from_36_0_allhits_library", "id_collision_other_mode",
                "ancient_own_config", "top_hit_on_list", "top_hit_methan_in_title", "top_hit_superkingdom",
                "best_matched_superkingdom"):
        for v, n in sorted(collections.Counter(d[col] for d in sub).items()):
            add(name, col, v, n)
    col = "top_hit_passed_on" if use_top else "passed_on"
    for v, n in sorted(collections.Counter(d[col] for d in sub).items()):
        add(name, col, v, n)
    for a in ("megahit", "configSafe", "configUnsafe"):
        s2 = [d for d in sub if d["assembler"] == a]
        for v, n in sorted(collections.Counter(d[col] for d in s2).items()):
            add(name, f"{col}|assembler={a}", v, n)
        for v, n in sorted(collections.Counter(d["passed_via"] for d in s2).items()):
            add(name, f"passed_via|assembler={a}", v, n)
        for v, n in sorted(collections.Counter(d["list"] for d in s2).items()):
            add(name, f"list|assembler={a}", v, n)
    for lib in ("1", "0"):
        s2 = [d for d in sub if d["from_36_0_allhits_library"] == lib]
        for v, n in sorted(collections.Counter(d["passed_via"] for d in s2).items()):
            add(name, f"passed_via|from_36_0={lib}", v, n)
        for v, n in sorted(collections.Counter(d[col] for d in s2).items()):
            add(name, f"{col}|from_36_0={lib}", v, n)
    for v, n in sorted(collections.Counter((d["passed_via"], d["top_hit_on_list"]) for d in sub).items()):
        add(name, "passed_via x top_hit_on_list", "|".join(v), n)


block("all_2004", per)
clean = [d for d in per if d["clean_subset"] == "1"]
block("clean(ancient_own_config & top_raw_hit_on_list)", clean, use_top=True)
block("clean_by_matched_hits", clean)
clean100 = [d for d in per if d["clean_subset_aln100"] == "1"]
block("clean_aln100(ancient_own_config & top_alnlen100_hit_on_list)", clean100)
for v, n in sorted(collections.Counter((d["clean_subset"], d["clean_subset_aln100"]) for d in per).items()):
    add("all_2004", "clean_subset x clean_subset_aln100", "|".join(v), n)
for v, n in sorted(collections.Counter((d["ancient_own_config"], d["top_hit_on_list"]) for d in per).items()):
    add("all_2004", "ancient_own_config x top_hit_on_list", "|".join(v), n)
with open(f"{O}/summary_counts.tsv", "w") as fo:
    fo.write("subset\tmetric\tvalue\tn\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")
with open(f"{O}/logs/04_checks.tsv", "w") as fo:
    fo.write("check\tresult\tdetail\n")
    for c in checks:
        fo.write("\t".join(c) + "\n")
print("FAILED checks:", sum(1 for c in checks if c[1] == "FAIL"))
