# 00_runs_and_controls: sequencing runs, negative controls, Tables 1, 2 and S1

Set the variables of `config.example.sh` first (`source config.sh`). Python scripts read them through
`revision/common/paths.py`. Outputs go below `$ANCPROT_WORK/00_runs_and_controls/` unless an argument says otherwise.

| Script | What it does | Inputs | Outputs | Paper item | Interpreter (as run) |
|---|---|---|---|---|---|
| `build_manifest.py` | One row per ENA run of project PRJEB55522 (100 runs): accessions, sample metadata, library type, read counts, and whether the run was analyzed (67 Kap København runs). | `<manifest_dir>/external/`: `ena_PRJEB55522.tsv` (ENA file report), `kapk_data/kjaer2022_Sheet1_DNA_metadata.tsv` (Kjær et al. 2022, Supplementary Table, sheet 1), `kapk_data/data/` (public data release of Fernández-Guerra et al., `cdata/` and `stats/`); `$ANCPROT_PROJECT/data/sample_files/sample_id_greenland.txt`, `$ANCPROT_PROJECT/data/results/stats/` | `<manifest_dir>/manifest.tsv` | input of Supplementary Table S1; Supplementary Section S1 (data) | `python3 -I`, standard library only (Python 3.8.8 on record) |
| `controls_from_kapk_data.py` | Rebuilds the negative-control table of Fernández-Guerra et al. (taxonomic profiling by read mapping, breadth >= 0.01, metaDMG damage) from their public data release. | `<kapk_data>/data` (`cdata/`, `taxonomy/`) | `<outdir>/controls_S2_equiv.tsv`, `<outdir>/controls_summary.tsv` | Supplementary Table S4 (negative controls) | `python3 -I`, standard library only (Python 3.8.8 on record) |
| `make_orf_counts.sh` | Number of ORFs per run and assembler configuration in the ORF files that were searched against nr. | `$ANCPROT_RESULTS/assembly-prokka-mmseqs-nr/*KapK*.raw-derep.prokka.*.ancient.orf.faa` | stdout, saved as `$ANCPROT_WORK/00_runs_and_controls/orf_counts.tsv` | ORF columns of Supplementary Table S1 | bash, grep |
| `build_table_s1_661.py` | Supplementary Table S1 for the 661 selected sequences: all 100 runs with metadata, read and ORF counts and the number of selected sequences per run. Includes the sample label of each library in the source study (`source_label`). Compares the result with the 663-sequence version of the table. | `$ANCPROT_WORK/00_runs_and_controls/manifest/manifest.tsv`, `$ANCPROT_WORK/00_runs_and_controls/orf_counts.tsv`, `$ANCPROT_WORK/04_filter_provenance/a4b_661/filter_per_orf_661.tsv`, `$ANCPROT_PREV_TABLES/TableS1_runs.tsv` (check only) | `$ANCPROT_WORK/supplementary_tables/TableS1_runs.tsv` | Supplementary Table S1 | `python3 -I`, `envs/anaconda_2025_12.yml` (Python 3.13.9); standard library only |
| `tables_1_2.py` | Tables 1 and 2 of the main text (read and contig statistics of the 67 runs), recomputed from the pipeline outputs. Written after the analysis; see its docstring. | `$ANCPROT_RESULTS` (`stats/`, `other-evals/seqkit_stats_contigs.tsv`, `read-renamed/`, `assembly-input-2/`, `assembly/`) | `$ANCPROT_WORK/00_runs_and_controls/tables_1_2/`, with the length histograms in `length_hist/` (Zenodo: `length_histograms.zip`) | Tables 1 and 2 | see `envs/README.md` |

## Order

```
source config.sh
M=$ANCPROT_WORK/00_runs_and_controls/manifest      # holds external/ (downloaded, see below)
ASM_SIZES=asm_sizes.txt python3 -I build_manifest.py "$M"     # ASM_SIZES: see Notes
python3 -I controls_from_kapk_data.py "$M/external/kapk_data/data" "$M"
bash make_orf_counts.sh > "$ANCPROT_WORK/00_runs_and_controls/orf_counts.tsv"
# after 04_filter_provenance (a4b_06_summary_661.py):
python3 -I build_table_s1_661.py
python3 tables_1_2.py
```

## Third-party inputs (not in this repository)

`build_manifest.py` and `controls_from_kapk_data.py` read files of other studies, which must be downloaded into
`<manifest_dir>/external/` first: the ENA file report of PRJEB55522 (`ena_PRJEB55522.tsv`), sheet 1 (DNA metadata) of
the supplementary table of Kjær et al. (2022, Nature) saved as TSV, and the public data release of Fernández-Guerra
et al. (Kap København microbial data, version 2) unpacked as `kapk_data/`.

## Notes

- `build_manifest.py` also reads the environment variable `ASM_SIZES` (not an `ANCPROT_` variable; kept as in the
  run): a text file with one line `<size in bytes> <file name>` per assembly file of
  `$ANCPROT_RESULTS/assembly/` (`<run>.raw-derep.assm.<config>.fasta` and `.faa`). It fills the column
  `assemblies_nonempty_of_3`. The command that wrote this file was not recorded; a listing such as
  `find "$ANCPROT_RESULTS/assembly" -name '*KapK*.assm.*' -printf '%s %f\n' > asm_sizes.txt` gives the same format.
- `build_table_s1_661.py` stops if the comparison with the 663-sequence table shows changes other than the expected ones
  (run ERR10493281: 373 -> 371 selected sequences; run ERR10493309: sample ID KapK-199B, see the docstring; and the added
  column `source_label`).
- `tables_1_2.py` counts the read and contig lengths once and keeps them in `length_hist/`; with the histograms of
  `length_histograms.zip` (Zenodo) in that folder, the N50 values need neither the reads nor the contigs.
