# 05_structure_function: structure statistics, KEGG modules, Figure 3, Table 3, Supplementary Table S3

`f3_661/` computes everything about the models and annotations of the 661 selected sequences: model and
representative tables, the structure statistics of Figure 3A/B (Supplementary Table S8), the pooled KO list, KEGG
module completeness, Figure 3C, Table 3, the sensitivity subset and the manuscript version of Figure 3.
`build_table_s3_661.py` writes Supplementary Table S3.

Set the variables of `config.example.sh` first. Outputs: `$ANCPROT_WORK/05_structure_function/f3_661/` (`OUT`; or the
folder in the environment variable `F3_OUT`), Table S3 in `$ANCPROT_WORK/supplementary_tables/`. Inputs come from
`03_selection` (`$ANCPROT_WORK/03_selection/`: models, Foldseek clusters and searches, eggNOG annotation of the 17),
`04_filter_provenance` (`a4b_661/filter_per_orf_661.tsv`), the workflow results (`$ANCPROT_RESULTS`: ColabFold
scores, Foldseek searches and reference pLDDT of the first batch, eggNOG output, the first-version KO list
`eggnog/results/KO_list.csv` and tool output `eggnog/results/keggCompletness/methane_pathways.tsv`), and first-version
tables for comparison (`$ANCPROT_FIRST_VERSION/F3_recompute/`). All shared paths are in `f3_661/f3common.py`.

| Script | What it does | Main outputs (in `OUT`) | Paper item |
|---|---|---|---|
| `f3_661/f3common.py` | Paths, set definition (661; 663 only as a regression check with `F3_SET=663 F3_OUT=<dir>`), logger, helpers. | | |
| `f3_661/01_build_tables_661.py` | Per-model table (selected model, pTM, pLDDT, best AlphaFold DB hit, TM-score, identity, reference pLDDT, cluster) and representatives. | `models_661_full.tsv`, `reps_661.tsv` | Figure 3A/B; Table S8 |
| `f3_661/02_stats_fig3AB_661.py` | Figure 3A/B numbers: representatives with a methanogen-list hit and an AlphaFold DB hit (439), TM-score >= 0.8 (340), pLDDT >= 90 and TM-score >= 0.8 (219), and the other counts and medians; counts by assembler configuration. | `fig3_summary_counts_661.tsv`, `fig3_counts_by_assembler_661.tsv`, `fig3AB_points_661*.tsv` | Figure 3A/B; Methods and Results counts; Table S8 |
| `f3_661/03_ko_lists_661.py` | eggNOG annotation of all 661 (first batch from the original run, the 17 from `03_selection`) and pooled KO lists (all sequences; cluster representatives). | `eggnog_661.tsv`, `KO_list_661.csv`, `KO_list_reps_661.csv`, `KO_support_661.tsv`, `new_KOs_vs_original.tsv` | KO list (Zenodo); 647 annotated |
| `f3_661/04_kegg_completeness_tool_661.py` | **Deposit version** (see below): KEGG module completeness with kegg-pathways-completeness 1.3.0 (`give_completeness`) on the pooled list and on the representatives; checks that the same call reproduces the first-version tool output byte for byte. | `kegg_completeness_661.tsv`, `kegg_tool/<run>/` | 64 of 118 modules above 0; the 445 representatives give the same completeness; Table S3 |
| `f3_661/05_supp_table_fig3C_661.py` | Module table with KO support; Figure 3C data (energy-metabolism modules, one per short name). | `supp_table_kegg_modules_661.tsv`, `supp_table_kegg_module_KO_support_long_661.tsv`, `fig3C_data_661.tsv`, `fig3C_compare_661*.tsv` | Figure 3C (14 modules) |
| `f3_661/06_table3_661.py` | Table 3 (KOs of the Figure 3C module classes and their sequences). | `table3_661*.tsv`, `table3_class_KOs_661.tsv` | Table 3 |
| `f3_661/07_plot_fig3_661.py` | Draft Figure 3 (with the first-version values of Figure 3C as dashed lines). | `figures/fig3_661*.{png,pdf}` | draft |
| `f3_661/08_sensitivity_subset_661.py` | Statistics restricted to the sequences whose best hit is on a list (650 sequences, 432 representatives). | `sensitivity_661_summary_counts.tsv`, `sensitivity_661_fractions.tsv` | Supplementary Section S4 (sensitivity); Table S8 |
| `f3_661/09_fig3_manuscript.py` | Manuscript version of Figure 3. | `figures/Figure_3_manuscript.{png,pdf}` | Figure 3 |
| `f3_661/fig3_panels_core.py` | Style constants and panel functions of the first-version Figure 3 script (verbatim). | | Figure 3 |
| `f3_661/run_all.sh` | Runs steps 1-9 in order and stops if any `CHECK FAIL` line is logged. | `logs/` | |
| `build_table_s3_661.py` | Supplementary Table S3: completeness, matching and missing KOs of the 118 modules for the pooled 661 list (tool output), KO support, representative-only columns recomputed with the tool on `KO_list_reps_661.csv`, module metadata; many checks (including against step 4 and against the session-2 table). | `$ANCPROT_WORK/supplementary_tables/TableS3_kegg_modules.tsv`; tool runs in `$ANCPROT_WORK/05_structure_function/table_s3_tool_runs/` | Supplementary Table S3 |

Interpreter (as run): `python3 -I` from `envs/anaconda_2025_12.yml` (Python 3.13.9, pandas 2.3.3, numpy 2.3.5,
matplotlib 3.10.6, seaborn 0.13.2), 2 threads. kegg-pathways-completeness runs from its own environment
`$ANCPROT_KPC_ENV` (`envs/kpc_1.3.0.yml`), called as `$ANCPROT_KPC_ENV/bin/give_completeness -l <list> -o <dir> -r <prefix>`
in the folder of the list, with the bundled module data (no `-w`, `-p` or `-m`).

## Order

```
source config.sh
# after 03_selection (models, clusters, eggNOG of the 17) and 04_filter_provenance (a4b_661):
bash f3_661/run_all.sh
python3 -I build_table_s3_661.py
```

## Logic change: KEGG completeness from the tool, not from our re-implementation

In the analysis, step 4 (`04_kegg_completeness_661.py`) computed module completeness with our own
re-implementation of the kegg-pathways-completeness algorithm, validated against the tool, and the tool itself was run
on the 661 list separately for Table S3. The re-implementation is not deposited. Instead:

- `04_kegg_completeness_tool_661.py` (new) calls the tool on `KO_list_661.csv` and `KO_list_reps_661.csv` and writes
  `kegg_completeness_661.tsv` with the same columns as before, except `reimpl_original_all2004` and
  `completeness_F3_corrected` (re-implementation values for the first-version list), which are no longer written; the
  file `KOs_outside_118_definitions.tsv` is replaced by a check on the tool output. Validation: the same call on the
  first-version list reproduces the first-version tool output `methane_pathways.tsv` byte for byte.
- `05_supp_table_fig3C_661.py` and `06_table3_661.py` read the tool values through `kegg_completeness_661.tsv`; in
  step 5 the columns `completeness_F3_corrected` and `delta_661_vs_F3_corrected` are removed.
- `build_table_s3_661.py` takes the tool output it checks against from step 4 (`kegg_completeness_661.tsv`,
  `kegg_tool/661/`) instead of a separate tool folder, and the Figure 3C flag from `fig3C_data_661.tsv`.
- On the 661, tool and re-implementation give the same completeness and the same matching KOs for all 118 modules;
  only the missing KOs of M00176, M00849 and M00880 differ (equally scoring paths; Table S3 always used the tool's).
  Figure 3, Table 3, the sensitivity tables and Table S3 are unchanged. In a test run of the deposited scripts every
  table was byte-identical to the analysis output except: `kegg_completeness_661.tsv`,
  `supp_table_kegg_modules_661.tsv` and `fig3C_compare_661_by_module.tsv` (the removed columns, and the tool's missing
  KOs for these three modules), and the column `source_file` of `eggnog_661.tsv` (a file path). The PNG figures were
  byte-identical, the PDFs differ only in their embedded creation date; Table S3 was byte-identical to the published
  table.

## Other changes for the deposit

Paths, interpreter lines and comments (see the header of each script). `f3common.py` no longer defines the path of
the module-definition file of the re-implementation. `build_table_s3_661.py` is the version that wrote the installed
Table S3 (with the full KEGG name of M00144).
