# 03_selection: candidate selection rerun, the 663 and the 661 sequences, folding, clustering and annotation of the new sequences

The candidate selection of the first version (notebooks 02-04 of `workflow/selection/`) was rerun with two bugs
fixed (step 1 of run 69_B2_100_L0_KapK-12-1-36_0 had been written by an older notebook version; step 4 matched the
authenticated ORFs by substring instead of exactly per assembly). Steps 1-4 give 663 sequences (`s00`-`s20f`, this
folder); step 5, the per-ORF damage criterion, gives the 661 sequences of the paper (`661/`). 646 of the 663 (644 of
the 661) had been folded in the first version; the other 17 were folded, searched and annotated here with the
settings of the original run.

Paper items: Methods (selection steps 1-5 and their counts 762,277 / 526,295 / 2,202 / 663 / 661; the two
properties of the procedure; 653 methanogen and 8 methanotroph sequences; folding of the 17; Foldseek clustering into
445 clusters; AlphaFold DB search of the 17; eggNOG annotation of the 17); Supplementary Section S2 (candidate selection); the selection tables in Zenodo.

Set the variables of `config.example.sh` first. **The scripts `s*.py` use paths relative to the working folder: run
them from `$ANCPROT_WORK/03_selection`** (`cd "$ANCPROT_WORK/03_selection"`), which holds `out/`, `logs/` and the
folders of the folding, search and annotation steps. The scripts in `661/` write below
`$ANCPROT_WORK/03_selection/661/`. Several scripts read first-version tables from `$ANCPROT_FIRST_VERSION/F3_recompute/`.

## Steps 1-4 and the 17 new sequences (this folder)

| Script | What it does | Main inputs | Main outputs | Paper item |
|---|---|---|---|---|
| `nbcode.py` | Prints the code cells of a Jupyter notebook (to diff the notebook versions). | a notebook | stdout | provenance of `s01`/`s02` |
| `s00_modelled_2004.py` | The 2,004 sequences folded in the first version (ColabFold inputs). | `$ANCPROT_RESULTS/colabfold/nr/`, `$ANCPROT_FIRST_VERSION/F3_recompute/models_2004.tsv` | `out/modelled_2004.tsv` | which sequences were already folded (644 / 17) |
| `s01_step1_notebook02.py OUTDIR RUN...` | Step 1 (notebook 02.AA) rerun with the notebook code executed verbatim. | `workflow/selection/notebooks/02.AA_merge_uniqeTarget_per_assembler.ipynb`, `$ANCPROT_RESULTS/assembly-prokka-mmseqs-nr/` | `out/step1/<run>_merged.tsv` | step 1 (bug 1, run 36_0) |
| `s02_step2_notebook03.py OUT.tsv [RUN=FILE]` | Step 2 (notebook 02.AB) with the rerun file of run 36_0. | `workflow/selection/notebooks/02.AB_grouping_one_per_target.ipynb`, `$ANCPROT_RESULTS/assembly-prokka-mmseqs-nr/merged/` | `out/step2/KapK_merged.tsv` | step 2 (526,295) |
| `s03_step1_check_and_candidates.py` | Checks step 1; candidate table of all ORFs with a hit of >= 100 residues. | `out/step1/`, merged tables, `$ANCPROT_WORK/01_perorf_damage/` | `out/step1_candidates.tsv.gz` | step 1 (762,277) |
| `s04_filtermethan.sh` | Step 3: `filtermethan.sh` of the workflow, verbatim except the path of the two ID lists; run inside `out/step2/`. | `KapK_merged.tsv`, `$ANCPROT_RESULTS/pathwayIDs/{methanogen,methanotroph}_ids_nr.csv` | `out/step2/pathways/` | step 3 (2,202) |
| `s05_step4_auth_filter.py substring\|exact IN_DIR OUT_DIR` | Step 4 (notebook 04): keeps authenticated ORFs, by substring (original) or exact per-assembly match (fixed). | notebook `04_pathway_match.ipynb` (repository root), `out/step2/pathways/`, `$ANCPROT_RESULTS/other-evals/ancientness/ancient_orfs_min100.tsv`, per-ORF table | `out/step4_substring/`, `out/step4_exact/` | step 4 (663; bug 2) |
| `s06_newset_report.py` | The new set (663) by run and assembler; comparison with the 2,004. | `out/step4_exact/`, `out/modelled_2004.tsv` | `out/new_set.tsv`, `out/new_set_by_run_assembler.tsv`, `out/new_set_not_modelled.tsv` | the 663 and the 17 |
| `s07_task2_consequences.py` | Counts after each step and the two consequences of the design (targets lost by authenticated ORFs; targets with up to three sequences). | `out/step1_candidates.tsv.gz`, `out/step2/`, `out/step4_exact/`, `out/new_set.tsv`, ID lists | `out/task2_*.tsv` | input of `661/s07_task2_consequences_661.py` |
| `s08_task3_perorf_damage.py` | Per-ORF damage of the 663 on their own reads. | `out/new_set.tsv`, `$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz` | `out/task3_perorf_damage.tsv`, `out/task3_fail.tsv` | input of Supplementary Figure S3; step 5 |
| `s09_substring_classes.py` | Classes of the ORFs that the substring test of notebook 04 lets through (bug 2). | `out/step4_substring/`, the first-version step-4 output | `out/bug2_substring_classes.tsv` | Methods (exact per-assembly match of step 4) |
| `s10_fig2b_hitdef.py` | Checks the hit definition of Figure 2B (own best hit of each authenticated ORF). | per-ORF table | stdout / log | Figure 2B (456,797 ORFs with a hit) |
| `s11_run36_old_vs_new.sh` | Run 36_0: published merged table vs the rerun of step 1 (bug 1). | `$ANCPROT_RESULTS/.../merged/69_B2_100_L0_KapK-12-1-36_0_merged.tsv`, `out/step1/` | stdout / log | step 1 (bug 1) |
| `s12_q3_reps_newset.py` | Foldseek representatives and Figure 3 statistics of the new selection with the first-version clustering (report only). | `$ANCPROT_FIRST_VERSION/F3_recompute/`, `$ANCPROT_RESULTS/foldseek/` (including the first-version cluster file `mergedpdbs/methano_merged_cluster/methano_cluster_cluster.tsv`, which is not provided), `$ANCPROT_WORK/04_filter_provenance/a4_2004/filter_per_orf.tsv` | `out/q3/` | session-2 report only |
| `s14_unmodelled_original_holders.py` | For each of the 17, which ORF held its target in the original selection (report only). | merged tables, `out/` | `out/s14_unmodelled_original_holders.tsv` | report only |
| `s15_extract_unmodelled.py` | Protein sequences of the 17. | `out/new_set_not_modelled.tsv`, ORF files of the workflow | `out/s15_unmodelled_17.{faa,tsv}` | the 17 |
| `s16a_colabfold_input.py`, `s16_colabfold_17.sh` | ColabFold 1.5.5 input and run for the 17 (MSA with `colabfold_search`, `alphafold2_ptm`, no templates, 2 seeds x 5 models, 3 recycles). | `out/s15_unmodelled_17.faa`; `$ANCPROT_COLABFOLD_ENV`, `$ANCPROT_COLABFOLD_DB` | `colabfold_17/` | Methods (folding of the 17) |
| `s17_colabfold_17_summary.py` | Selected model of each of the 17 (highest pTM, rule of the original run). | `colabfold_17/`, `$ANCPROT_FIRST_VERSION/F3_recompute/` | `out/s17_colabfold_17_summary.tsv` | the models of the 17 |
| `s18a_stage_663_models.py`, `s18_foldseek_663.sh` | Stages the 663 selected models; Foldseek 11 clustering of the 663 (superseded by `661/`) and AlphaFold DB search of the 17 (used). | `out/new_set.tsv`, `$ANCPROT_RESULTS/colabfold/nr/MODEL_OUT`, `colabfold_17/`; `$ANCPROT_FOLDSEEK`, `$ANCPROT_AFDB` | `foldseek_663/` (`models_663.tsv`, `search/new17_afdb.tsv`) | Methods (AlphaFold DB search of the 17 with Foldseek 11) |
| `s19a_afdb_tplddt_17.py` | Reference pLDDT of the best AlphaFold DB hits of the 17 (AFDB API, network access). | `foldseek_663/search/`, `$ANCPROT_RESULTS/foldseek/pdbout/` | `afdb_pdbout_17/tplddt_17.tsv` | pLDDT of the matched database models (Figure 3) |
| `s19b_eggnog_input_17.py`, `s20_eggnog_17.sh` | eggNOG-mapper input of the 17; first run with the bundled DIAMOND 2.0.11 and validation run on the 646 (superseded). | `foldseek_fasta/all.fasta` of the workflow; `$ANCPROT_EMAPPER_ENV`, `$ANCPROT_RESULTS/eggnog/db` | `eggnog_17/` | superseded by `s20e` |
| `s20a_eggnog_validation_input.py`, `s20b_eggnog_validation_compare.py` | Validation input (the 646) and comparison with the original eggNOG output. | `$ANCPROT_RESULTS/eggnog/results/eggnog_output.emapper.annotations`, `eggnog_17/` | `eggnog_17/validation_646/`, log | no number of the paper |
| `s20c_diamond_probe.sh`, `s20d_probe_compare.py` | Which DIAMOND release reproduces the original annotation (probe set of 55 sequences). | `$ANCPROT_DIAMOND_ROOT/diamond_<version>/`, `$ANCPROT_EMAPPER_ENV` | `eggnog_17/diamond_probe/v<version>/`, log | no number of the paper |
| `s20e_eggnog_663_diamond2111.sh`, `s20f_split_and_validate.py` | Production run on all 663 with DIAMOND 2.1.11; extracts the 17 and validates the 646 against the original output. | as above | `eggnog_17/run663_diamond2.1.11/`, `eggnog_17/out/eggnog_17.emapper.*` | annotation of the 17 (Methods) |

## Step 5 and the 661 (`661/`)

| Script | What it does | Main inputs | Main outputs | Paper item |
|---|---|---|---|---|
| `select_661_perorf.py --new-set --orf-table --out --removed [--check]` | Step 5: keeps the sequences with C->T above 0.05 at any of the first five 5' positions on their own reads (663 -> 661). | `out/new_set.tsv`, `$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz`, `out/task3_perorf_damage.tsv` (check) | `661/set_661.tsv`, `661/removed_2.tsv` | step 5 (661) |
| `set_counts_661.py` | Counts of the 661 next to the 663 (lists, assemblers, runs, first batch vs the 17). | `out/`, `661/set_661.tsv`, `661/removed_2.tsv` | `661/selection/set_counts_661.tsv`, `set_661_by_run_assembler.tsv` | 653 methanogen / 8 methanotroph; Methods counts |
| `s07_task2_consequences_661.py` | The counts and consequences of `s07` recomputed for the 661. | `out/` (step-1 candidates, step 2, new set, task-2 tables), `661/set_661.tsv`, ID lists | `661/selection/task2_*_661.tsv` | Methods (15,058 and 16,482 lost targets; 21 targets / 22 ORFs; 433 targets, 76 / 76, 62 / 46; 21 sequences depend on the file order) |
| `stage_661_models.py` | Links to the selected model of each of the 661. | `foldseek_663/models_663.tsv`, `661/set_661.tsv` | `661/foldseek_661/models_661.tsv`, `pdbs_661/` | input of the clustering |
| `foldseek_cluster_661.sh [BASE PDB_DIR PREFIX]` | Foldseek 11 `easy-cluster -c 0.9 -e 0.01 --min-seq-id 0.3` of the 661 models. `foldseek_cluster_661.log` is the log of the run (machine name removed). | `661/foldseek_661/pdbs_661/`; `$ANCPROT_FOLDSEEK` | `661/foldseek_661/cluster/new661_cluster.tsv` | 445 clusters (Methods; Supplementary Section S4) |
| `eggnog_644_agreement.py` | eggNOG re-annotation (DIAMOND 2.1.11) vs the original annotation for the 644 first-batch sequences of the 661. | `$ANCPROT_RESULTS/eggnog/results/eggnog_output.emapper.annotations`, `eggnog_17/run663_diamond2.1.11/`, `$ANCPROT_WORK/05_structure_function/f3_661/models_661_full.tsv` | `661/selection/eggnog_644_agreement.tsv` | no number of the paper |

## Order (as run)

```
source config.sh; D=<this folder>; mkdir -p "$ANCPROT_WORK/03_selection" && cd "$ANCPROT_WORK/03_selection"
mkdir -p out/step2 logs 661/selection     # output folders that s02, s12 and the 661/ scripts do not create
python3 -I $D/s00_modelled_2004.py
python3 -I $D/s01_step1_notebook02.py out/step1 69_B2_100_L0_KapK-12-1-36_0
python3 -I $D/s03_step1_check_and_candidates.py
python3 -I $D/s02_step2_notebook03.py out/step2/KapK_merged.tsv 69_B2_100_L0_KapK-12-1-36_0=out/step1/69_B2_100_L0_KapK-12-1-36_0_merged.tsv
(cd out/step2 && bash $D/s04_filtermethan.sh)
python3 -I $D/s05_step4_auth_filter.py substring out/step2/pathways out/step4_substring
python3 -I $D/s05_step4_auth_filter.py exact out/step2/pathways out/step4_exact
python3 -I $D/s06_newset_report.py
python3 -I $D/s07_task2_consequences.py;  python3 -I $D/s08_task3_perorf_damage.py
python3 -I $D/s09_substring_classes.py;   python3 -I $D/s10_fig2b_hitdef.py;  bash $D/s11_run36_old_vs_new.sh
python3 $D/s12_q3_reps_newset.py           # needs 04_filter_provenance/first_version_2004 first
python3 -I $D/s14_unmodelled_original_holders.py;  python3 -I $D/s15_extract_unmodelled.py
python3 -I $D/s16a_colabfold_input.py;  bash $D/s16_colabfold_17.sh;  python3 -I $D/s17_colabfold_17_summary.py
python3 -I $D/s18a_stage_663_models.py; bash $D/s18_foldseek_663.sh
python3 $D/s19a_afdb_tplddt_17.py;  python3 $D/s19b_eggnog_input_17.py
bash $D/s20_eggnog_17.sh;  python3 -I $D/s20a_eggnog_validation_input.py;  python3 -I $D/s20b_eggnog_validation_compare.py
bash $D/s20c_diamond_probe.sh;  python3 -I $D/s20d_probe_compare.py
bash $D/s20e_eggnog_663_diamond2111.sh;  python3 -I $D/s20f_split_and_validate.py
# step 5 and the 661
python3 -I $D/661/select_661_perorf.py --new-set out/new_set.tsv \
    --orf-table "$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz" \
    --out 661/set_661.tsv --removed 661/removed_2.tsv --check out/task3_perorf_damage.tsv
python3 -I $D/661/set_counts_661.py;  python3 -I $D/661/s07_task2_consequences_661.py
python3 -I $D/661/stage_661_models.py;  bash $D/661/foldseek_cluster_661.sh
# after 05_structure_function/f3_661 step 1 (models_661_full.tsv):
python3 -I $D/661/eggnog_644_agreement.py
```

`s20`, `s20c` and `s20e` run eggNOG-mapper from `$ANCPROT_EMAPPER_ENV` (`envs/emapper_2.1.12.yml`) with the DIAMOND
binary of `$ANCPROT_DIAMOND_ROOT/diamond_2.1.11/` first on `PATH` (s20e), and the original eggNOG 5.0.2 database of the
workflow (`$ANCPROT_RESULTS/eggnog/db`, read only).

## Model choice of the 17: ties

`s17_colabfold_17_summary.py` keeps the rule of the original run: the model with the highest pTM, compared with a
strict `>` in the order in which `os.scandir` lists the score files. pTM is stored with two decimals, so ties are
common, and they are resolved by the directory order of the file system. In the deposit test (on a copy of
`colabfold_17/` in another folder), 4 of the 17 sequences got a different model with the same pTM (mean pLDDT
differing by at most 0.19). The models used in the paper are listed explicitly in the Zenodo files
`selected_models_661.tsv` and `model_scores_all_661.tsv` (the latter shows the ties); compare with them, or use them in
place of `out/s17_colabfold_17_summary.tsv` and `colabfold_17/colabfold_results_17.json`, to reproduce the downstream
values exactly. The first 644 models were chosen by the original run (`$ANCPROT_RESULTS/colabfold/nr/`) and are read,
not recomputed.

## Interpreters (as run)

- `661/*.py`: `python3 -I` from `envs/anaconda_2025_12.yml` (Python 3.13.9; recorded in the README of the analysis).
- `s12_q3_reps_newset.py`: Python 3.8.8 started without `-I`, so with the user site packages (`envs/py38_s12.yml`).
- `s01`, `s02`, `s05`: `python3 -I` = Python 3.8.8 (Anaconda 2021.05 base installation, `envs/py38_anaconda2021_05.yml`; pandas 1.2.4), recorded in
  their timing logs. `s19a`, `s19b`: `python3` (header). The other `s*.py` scripts: the interpreter was not recorded
  per script; the session ran `python3 -I` from the same `PATH` (Python 3.8.8). Scripts marked "standard library" in
  the table of `envs/README.md` run with any Python >= 3.8.
- Shell steps: bash with `mawk`; ColabFold 1.5.5 from `$ANCPROT_COLABFOLD_ENV`; Foldseek 11 (`$ANCPROT_FOLDSEEK`).

## Changes for the deposit

Paths, interpreter lines and comments only (see the header of each script). `s01` and `s02` read the
notebooks deposited in `workflow/selection/notebooks/`, `s05` the notebook `04_pathway_match.ipynb` of the repository
root. The functions these scripts call are identical to those of the notebooks that were run, apart from
comments added in the deposited copies.
`s20c` and `s20e` find eggNOG-mapper in `$ANCPROT_EMAPPER_ENV` and DIAMOND in `$ANCPROT_DIAMOND_ROOT`.
