# 04_filter_provenance: what the candidate filter matched, Supplementary Tables S2 and S5

For every selected sequence: all its raw MMseqs2 nr hits, the hit through which it passed the name-based filter (the
first hit of at least 100 residues, see Methods), where the substring occurs in that hit's nr record (protein name,
organism name or a secondary description), its best hit and the taxonomy of the hits, using the nr release of
18 February 2025 that was searched. Also: how the two ID lists were built (`grep -a` on the nr header file).

Paper items: Supplementary Table S2 (`build_table_s2_661.py`); Supplementary Table S5, the selection of the 661 by
assembler configuration (`a4b_06_summary_661.py`, `summary_tables_661.md`); Supplementary Section S2 and Methods on the
two lists (52,625 and 31,932 entries, identical to the output of `grep -a 'ethanogen'` and `grep -a 'methanotroph'`;
7,362 entries only through *Clostridium autoethanogenum*; no entry contains "methane": `06_list_evidence.sh`,
`06b_list_evidence.py`); input of Supplementary Table S1 (`filter_per_orf_661.tsv`).

Set the variables of `config.example.sh` first. Work folders: `$ANCPROT_WORK/04_filter_provenance/a4_2004` (first
version, 2,004 sequences), `.../a4b_663` (the 663), `.../a4b_661` (the 661); scratch `$ANCPROT_TMP/a4`, `$ANCPROT_TMP/a4b`.
The nr database is read from `$ANCPROT_NR_DB` (`nr.lookup`, `nr_h`, `nr_h.index`, `nr_mapping`) and its taxonomy dump
from `$ANCPROT_NR_TAXDUMP`.

| Script | What it does | Inputs | Outputs | Interpreter (as run) |
|---|---|---|---|---|
| `first_version_2004/00_folded_set.py OUTDIR SCRATCH` | Keys of the 2,004 sequences folded in the first version; grep patterns. | first-version selection output `$ANCPROT_RESULTS/assembly-prokka-mmseqs-nr/merged/grouped/pathways/ancientMin100/KapK_uniq_asm/`, raw hit tables | `a4_2004/folded_2004_keys.tsv`, `SCRATCH/patterns/`, `SCRATCH/raw_files.tsv` | `python3 -I` (Python 3.8.8), standard library |
| `01_extract_raw_hits.sh SCRATCH` | All raw MMseqs2 nr hits of the pattern ORFs from the raw per-assembly hit tables (shared by A4 and A4b). | SCRATCH patterns; raw hit tables of the workflow | `SCRATCH/raw_hits/` | bash, grep |
| `first_version_2004/02_collect_raw_hits.py OUTDIR SCRATCH` | Ranks and collects the raw hits; list of accessions for the nr lookup. | SCRATCH/raw_hits, `$ANCPROT_RESULTS` | `a4_2004/raw_hits_2004.tsv.gz`, `SCRATCH/accessions_for_nr.txt` | `python3 -I` (3.8.8), standard library |
| `03_nr_lookup.sh SCRATCH OUTDIR`, `03b_nr_records.py` | nr record (header, taxid, lineage) of every hit accession: `nr.lookup` -> ID, `nr_h.index` -> header, `nr_mapping` -> taxid; 03b reads the headers and the lineage. | `SCRATCH/accessions_for_nr.txt`; `$ANCPROT_NR_DB`, `$ANCPROT_NR_TAXDUMP` | `OUTDIR/nr_feb2025_records.tsv` | bash, mawk; `python3 -I` (3.8.8), standard library |
| `03c_taxonomy_fallback.py OUTDIR` | Taxonomy from the organism name in the header for records without a taxid. | `OUTDIR/nr_feb2025_records.tsv`, `$ANCPROT_NR_TAXDUMP` | same file, completed | `python3 -I` (3.8.8), standard library |
| `first_version_2004/04_build_tables.py OUTDIR` | Filter tables of the 2,004: per sequence and per matched hit. | `a4_2004/*`, `$ANCPROT_RESULTS` (ID lists, merged tables), `$ANCPROT_FIRST_VERSION/recon_damage/folded_2004_id_collision.tsv` | `a4_2004/filter_per_orf.tsv`, `filter_matches_all.tsv`, `accessions_matched.tsv` | `python3 -I` (3.8.8), standard library |
| `06_list_evidence.sh SCRATCH OUTDIR`, `06b_list_evidence.py` | One pass over `nr_h`: are the two ID lists exactly `grep -a ethanogen nr_h` and `grep -a methanotroph nr_h`? What would other patterns select? | `$ANCPROT_NR_DB/nr_h`, `$ANCPROT_RESULTS/pathwayIDs/*_ids_nr.csv` | `OUTDIR/list_pattern_evidence.tsv` | bash, grep; `python3 -I` (3.8.8), standard library |
| `00_keys_663.py OUTDIR SCRATCH` | Keys of the 663 (checked against step 4), flag "in the 2,004", patterns for the 17 new sequences. | `$ANCPROT_WORK/03_selection/out/`, `a4_2004/` | `a4b_663/keys_663.tsv`, SCRATCH patterns | `python3 -I`, `envs/anaconda_2025_12.yml` (3.13.9); standard library |
| `02_collect_raw_hits_663.py OUTDIR SCRATCH` | Raw hits of the 663 (646 from `raw_hits_2004.tsv.gz`, 17 ranked with the A4 code); missing accessions. | `a4_2004/raw_hits_2004.tsv.gz`, SCRATCH/raw_hits | `a4b_663/raw_hits_663.tsv.gz` | as above |
| `03d_merge_nr_records.py OUTDIR SCRATCH` | Adds the nr records of accessions not in the first-version table. | `a4_2004/nr_feb2025_records.tsv`, SCRATCH records | `a4b_663/nr_feb2025_records_663.tsv` | as above |
| `04_build_tables_663.py OUTDIR` | Filter tables of the 663. | `a4b_663/*`, `$ANCPROT_WORK/03_selection/out/`, `$ANCPROT_RESULTS`, `$ANCPROT_FIRST_VERSION/recon_damage/folded_2004_id_collision.tsv` | `a4b_663/filter_per_orf_663.tsv`, `filter_matches_663.tsv`, `accessions_matched_663.tsv`, `logs/04_checks.tsv` | as above |
| `run_all.sh` | Runs the A4b steps above for the 663 in order. | | `a4b_663/` | bash |
| `a4b_06_summary_661.py OUTDIR` | Subset of the A4b tables to the 661 and the summary by list and assembler (filter classes, selecting hit vs best hit, superkingdoms, genera, sensitivity subset). | `a4b_663/{filter_per_orf,filter_matches,keys,nr_feb2025_records}_663.tsv`, `$ANCPROT_WORK/03_selection/661/set_661.tsv` | `a4b_661/filter_per_orf_661.tsv`, `filter_matches_661.tsv`, `keys_661.tsv`, `summary_counts_661.tsv`, `summary_tables_661.md` | as above |
| `build_table_s2_661.py` | Supplementary Table S2: the columns of `filter_per_orf_661.tsv` for the paper (internal columns dropped), checks against the session-2 table. | `a4b_661/filter_per_orf_661.tsv`, `$ANCPROT_WORK/03_selection/661/`, `$ANCPROT_PREV_TABLES/TableS2_selection.tsv` (check only) | `$ANCPROT_WORK/supplementary_tables/TableS2_selection.tsv` | as above |

"Python 3.8.8" is the `python3` of the analysis account (Anaconda 2021.05 base installation,
`envs/py38_anaconda2021_05.yml`); these scripts use only
the standard library and run with any Python >= 3.8.

## Order

```
source config.sh; D=<this folder>
# first version (2,004 sequences): needed by the 663 steps and by 03_selection/s12
O=$ANCPROT_WORK/04_filter_provenance/a4_2004; S=$ANCPROT_TMP/a4; mkdir -p "$O/logs" "$S"
python3 -I $D/first_version_2004/00_folded_set.py "$O" "$S"
bash $D/01_extract_raw_hits.sh "$S"
python3 -I $D/first_version_2004/02_collect_raw_hits.py "$O" "$S"
bash $D/03_nr_lookup.sh "$S" "$O"
python3 -I $D/03c_taxonomy_fallback.py "$O"
python3 -I $D/first_version_2004/04_build_tables.py "$O"
bash $D/06_list_evidence.sh "$S" "$O"
# the 663 (after 03_selection steps 1-4)
bash $D/run_all.sh
# the 661 (after 03_selection/661/select_661_perorf.py)
mkdir -p "$ANCPROT_WORK/04_filter_provenance/a4b_661"      # the script does not create its output folder
python3 -I $D/a4b_06_summary_661.py "$ANCPROT_WORK/04_filter_provenance/a4b_661"
python3 -I $D/build_table_s2_661.py
```

## Changes for the deposit

- Paths, interpreter lines and comments (see the header of each script).
- `run_all.sh` calls the scripts from its own folder. The A4b comparisons with the first version and with the per-ORF
  table (`05_compare_2004.py`, `07_crosscheck_A1_tophits.py`) and the 663 summary (`06_summary_663.py`, replaced by
  `a4b_06_summary_661.py`) are not deposited; they write no table used by the paper.
- Not deposited from the first-version folder: `05_reproduce_selection.sh`, `05b_reproduce_ancient_step.py`
  (reproduction of the first-version selection, an audit), `07_summary_tables.py` (summary of the 2,004)
  and its `run_all.sh`.
