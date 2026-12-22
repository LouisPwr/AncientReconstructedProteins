# Ancient Reconstructed Proteins

Code for the paper **"Ancient Reconstructed Proteins: A Workflow for Recovering and Modeling
Protein Structures from Ancient Metagenomes"** by Louis Kraft, Peter Wad Sackett and Gabriel
Renaud.

The workflow recovers protein-coding sequences from highly damaged ancient metagenomic data and
models their structures. It assembles the reads of each sequencing run with MEGAHIT and with the
damage-aware assembler CarpeDeam (safe and unsafe modes), screens the contigs for ancient DNA
damage, predicts open reading frames (ORFs) with Prodigal, maps the reads back to the ORFs and
authenticates each ORF by the damage pattern of its reads (AdDeam), searches the ORFs against the
NCBI nr database with MMseqs2, selects candidate sequences, predicts their structures with
ColabFold, compares them with the AlphaFold database using Foldseek, and annotates them with
eggNOG-mapper and KEGG module completeness. It is applied to 67 sequencing runs of sediments of
the Kap København Formation, North Greenland (ENA PRJEB55522). This repository contains the
Snakemake pipeline, the workflow steps that ran outside Snakemake, and the scripts behind every
number, table and figure of the paper and its Supplement.

## How to cite

Kraft L, Sackett PW, Renaud G. Ancient Reconstructed Proteins: A Workflow for Recovering and
Modeling Protein Structures from Ancient Metagenomes. *Genome Biology and Evolution*
[JOURNAL REFERENCE].

Until the paper is published, please cite the preprint:

Kraft L, Sackett PW, Renaud G. 2026. Ancient Reconstructed Proteins: A Framework for Resurrecting
Protein Structures from Million-Year-Old Metagenomes. *bioRxiv*.
https://doi.org/10.64898/2026.08.20.745946

Code (release v2.0) and data: Zenodo, https://doi.org/10.5281/zenodo.25167330. The paper cites
this version DOI. Citation metadata: [`CITATION.cff`](CITATION.cff).

## Data

The data files of the paper are on Zenodo (https://doi.org/10.5281/zenodo.25167330): the
predicted structures of the 661 selected sequences with their scores and the list of selected
models, the annotation tables, Supplementary Tables S1–S3, the per-ORF damage table, the cluster
reports of the AdDeam repeat, the tables of the 100% identity cohort, the two accession
lists used by the candidate filter, the damage profiles given to CarpeDeam and the read- and
contig-length histograms behind Tables 1 and 2. Large intermediate files are not in this repository.

Several Zenodo files are outputs of the scripts here and can replace a step that needs data that are not
redistributed (see the traceability table below). The per-ORF table `perorf_damage_table.tsv.gz` is the file
`orf_table_kapk.tsv.gz` that `revision/01_perorf_damage/build_orf_table.py` writes, without its internal column
`folded_2004`, which no other script reads. It can be used as `$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz`.

## Repository layout

```
README.md, LICENSE, CITATION.cff, .gitignore
config.example.sh            every path that has to be set (see Setup)
envs/                        environment files of the analyses in revision/ (see envs/README.md)
01_..07_*.ipynb, annotations.json, sample_id_greenland.txt
                             notebooks of the first version of this repository (see below)
snakemake_pipeline/          Snakemake rules used in this study, with example config and cluster files
workflow/                    workflow steps run outside Snakemake
  authentication/            AdDeam on contigs (contig screen) and on ORFs
  selection/                 name filter and selection notebooks (notebooks/)
  structure/                 ColabFold MSAs and folding, Foldseek search and clustering
  annotation/                eggNOG-mapper
revision/                    scripts of the analyses reported in the paper
  common/paths.py            reads the configuration (ANCPROT_* variables)
  00_runs_and_controls/      runs, negative controls, Tables 1 and 2, Tables S1 and S4
  01_perorf_damage/          per-ORF damage table, numbers of Supplementary Section S3
  02_cohort100/              ORFs with an identical best hit (100% identity cohort)
  03_selection/              candidate selection (663 -> 661 sequences), folding, clustering and
                             annotation of the 17 new sequences; 661/: step 5 and the 661
  04_filter_provenance/      what the name filter matched; Tables S2 and S5
  05_structure_function/     f3_661/: Figure 3, Table 3, KEGG modules, Table S7; Table S3
  06_damage_robustness/      repeat of the AdDeam clustering, cluster threshold (Table S6),
                             membership probabilities
  figures/                   Figure 2, Supplementary Figures S1-S3, Figure 1 (optional)
```

The notebooks `01_`–`07_` in the root are those of the first version of this repository
(commit 236b4ae). They keep their names so that existing links keep working; only their paths were
changed (relative to the folder of the notebook, with the results in `../data/results/`). The results
of the paper come from `snakemake_pipeline/`, `workflow/` and `revision/`.

ORFs were predicted with Prodigal (v2.6.3). Rule, folder and file names that contain `prokka`
(for example `assembly-prokka-mmseqs-nr/`) are historical: Prokka was not used.

## Setup

1. Configuration. All locations (input data, databases, tool installations, output directory)
   are set by environment variables with the prefix `ANCPROT_`; the scripts in `revision/`,
   `workflow/` and `snakemake_pipeline/` contain no site-specific paths.
   ```
   cp config.example.sh config.sh      # edit config.sh; do not commit it
   source config.sh                    # in every shell that runs the scripts
   ```
   `config.example.sh` explains each variable. Python scripts read them through
   `revision/common/paths.py`, which stops with an error naming any variable that is needed but
   not set.
2. Environments. `envs/` has one file per Python environment of the analyses in `revision/`
   (exact versions; `envs/README.md` says which scripts use which). The Snakemake rules use no
   conda environments; the tools must be on `PATH` or set in the pipeline config (versions below
   and in `snakemake_pipeline/README.md`).
3. External inputs, not redistributed here:
   - sequencing data: ENA project PRJEB55522 (67 runs of the Kap København Formation were
     analyzed);
   - NCBI nr, FASTA release downloaded on 18 February 2025 and built with
     `mmseqs databases NR nr tmp` (707,028,945 sequences);
   - ColabFold databases (UniRef30 2302 and the ColabFold environmental database 202108) for
     `colabfold_search`;
   - AlphaFold database, UniProt entries, model version 4, as a Foldseek database;
   - eggNOG 5.0.2 database for eggNOG-mapper;
   - the public data release of Fernández-Guerra *et al.* (https://doi.org/10.1101/2023.06.10.544454;
     https://github.com/GeoGenetics/2025-kapk-microbial), used for the negative controls.

## Software versions

| Step | Software and version |
|---|---|
| Workflow manager | Snakemake 7.32.4 |
| Read preparation | leeHom 1.2.17 (adapter trimming and merging); seqkit 2.9.0; vsearch (duplicate removal; version not recorded). BBTools 38.31 for the read-extension and normalization options of the pipeline, which were not used here |
| Assembly | MEGAHIT v1.2.9; CarpeDeam (commit fb24433, a development version after release v1.0.0; it adds the option `--min-cov-safe` used here) |
| ORF prediction | Prodigal v2.6.3 |
| Read mapping | bwa 0.7.17; samtools 1.13 |
| Damage profiles and clustering | AdDeam: a development version (March 2025; its clustering step is identical to commit f9841ff) for the ORF-level clustering; an earlier development version (commit not recorded) for the contig screen; AdDeam 1.0.0 for the repeat in Supplementary Section S3 |
| Protein database search (nr) | MMseqs2 (commit 3bcbdbab) |
| Multiple sequence alignments | `colabfold_search` with MMseqs2 15-6f452 (644 sequences) and with the MMseqs2 of the ColabFold installation, 17-b804f (the 17 sequences folded separately; for 8 of the 644 both versions gave identical MSAs) |
| Structure prediction | ColabFold 1.5.5 (localColabFold) |
| Structure search (AlphaFold database) | Foldseek 10 for 644 models, Foldseek 11 for the other 17 |
| Structure clustering | Foldseek 11 |
| Functional annotation | eggNOG-mapper 2.1.12 with the eggNOG 5.0.2 database |
| KEGG module completeness | kegg-pathways-completeness 1.3.0 |

AdDeam: https://github.com/LouisPwr/AdDeam (commit f9841ff:
https://github.com/LouisPwr/AdDeam/commit/f9841ffe5be06f360d1679930a370b41b4f3541c; release
1.0.0: https://github.com/LouisPwr/AdDeam/releases/tag/1.0.0). CarpeDeam:
https://github.com/LouisPwr/CarpeDeam (commit fb24433, `git describe`: v1.0.0-29-gfb24433;
release v1.0.0: https://github.com/LouisPwr/CarpeDeam/releases/tag/v1.0.0).

For the contig-level damage screen, it was not recorded how the lists of BAM paths were written and which script
turned the cluster reports into the list of contigs that passed (`ancient_headers_all.csv`).

## Paper item → script → input → output

Scripts are given relative to `revision/` (each folder has a README with the order of the steps, the interpreter and
the exact inputs and outputs). In the input and output columns, `$W` is `$ANCPROT_WORK`, `$RES` is `$ANCPROT_RESULTS`
(the results folder of the Snakemake pipeline and the workflow steps), and "Z:" marks a file of the Zenodo deposit that
holds the same data (an input that is not redistributed can often be replaced by it). Output paths are below `$W`
unless they start with `$RES`. "Results" and "Methods" refer to the main text, "S1"-"S4" to the sections of the
Supplement.

Table S1 to S7 and Figures S1 to S3 are those of the Supplement; Tables S1-S3 are separate files (also on Zenodo).

### Tables

| Paper item | Script | Input | Output |
|---|---|---|---|
| Table 1 (reads of the 67 runs) | `00_runs_and_controls/tables_1_2.py` | `$RES/stats/<run>.raw.stats.txt`, `<run>.raw-derep.stats.txt`, `$RES/read-renamed/<run>.fq.gz` and `$RES/assembly-input-2/<run>.raw-derep.fastq.gz` (N50 only; Z: `length_histograms.zip`) | `00_runs_and_controls/tables_1_2/table1_reads.tsv`, `tables_1_2.tex` |
| Table 2 (contigs); Results: 9.6 million contigs, 14.3 billion bp, 7.7 million (11.8 billion bp) from CarpeDeam, N50 1,711-2,455 | `00_runs_and_controls/tables_1_2.py` | `$RES/other-evals/seqkit_stats_contigs.tsv`, `$RES/assembly/<run>.raw-derep.assm.<config>.fasta` (N50 only; Z: `length_histograms.zip`) | `00_runs_and_controls/tables_1_2/table2_contigs.tsv`, `tables_1_2.tex` |
| Table 3 (structure statistics by pathway class) | `05_structure_function/f3_661/run_all.sh` (step `06_table3_661.py`, after steps 1-5) | outputs of `03_selection` (models, Foldseek clusters and searches, eggNOG of the 17) and `04_filter_provenance` (`a4b_661/`); `$RES/colabfold/nr/`, `$RES/foldseek/`, `$RES/eggnog/results/` (Z: `model_scores_all_661.tsv`, `selected_models_661.tsv`, `foldseek_results_661.tsv`, `eggnog_output_661.zip`); `$ANCPROT_KPC_ENV` | `05_structure_function/f3_661/table3_661.tsv`, `table3_661_members.tsv` |
| Table S1 (the 100 runs) | `00_runs_and_controls/build_manifest.py`, `make_orf_counts.sh`, `build_table_s1_661.py` | `00_runs_and_controls/manifest/external/` (ENA file report of PRJEB55522, Kjær et al. 2022 sheet 1, public data release of Fernández-Guerra et al.), `$ANCPROT_PROJECT/data/sample_files/sample_id_greenland.txt`, `$RES/stats/`, `$RES/assembly-prokka-mmseqs-nr/*KapK*.ancient.orf.faa`, `04_filter_provenance/a4b_661/filter_per_orf_661.tsv` | `supplementary_tables/TableS1_runs.tsv` (= Z: `TableS1_runs.tsv`) |
| Table S2 (the 661 selected sequences) | `04_filter_provenance/`: `first_version_2004/*`, `01`, `03`, `03c`, `06`, `run_all.sh`, `a4b_06_summary_661.py`, `build_table_s2_661.py` | raw MMseqs2 hit tables in `$RES/assembly-prokka-mmseqs-nr/`, `$ANCPROT_NR_DB` (`nr.lookup`, `nr_h`, `nr_h.index`, `nr_mapping`), `$ANCPROT_NR_TAXDUMP`, `03_selection/out/`, `03_selection/661/set_661.tsv` | `supplementary_tables/TableS2_selection.tsv` (= Z: `TableS2_selection.tsv`) |
| Table S3 (118 KEGG modules) | `05_structure_function/build_table_s3_661.py` (after `f3_661/run_all.sh`) | `05_structure_function/f3_661/` (`kegg_completeness_661.tsv`, `kegg_tool/661/`, `KO_list_661.csv`, `KO_list_reps_661.csv`, `KO_support_661.tsv`, `fig3C_data_661.tsv`); `$ANCPROT_KPC_ENV` | `supplementary_tables/TableS3_kegg_modules.tsv` (= Z: `TableS3_kegg_modules.tsv`) |
| Table S4 (negative controls); S1 and Methods: no archaea, no "methan", highest damage 0.050 | `00_runs_and_controls/controls_from_kapk_data.py` | `00_runs_and_controls/manifest/external/kapk_data/data/` (public data release of Fernández-Guerra et al.: `cdata/`, `taxonomy/`) | `00_runs_and_controls/manifest/controls_summary.tsv`, `controls_S2_equiv.tsv` |
| Table S5 (how the 661 passed the selection); S2 and Results: 644 / 17 through the best hit / best hit of >= 100 residues, 475 (71.9%) organism name, 467 *Methanogenium*, 183 (27.7%) protein name, 3 secondary description, 644 (97.4%) archaeal best hits, 371 from run KapK-12-1-27_0 | `04_filter_provenance/a4b_06_summary_661.py` | `04_filter_provenance/a4b_663/` (from `run_all.sh`), `03_selection/661/set_661.tsv` | `04_filter_provenance/a4b_661/summary_counts_661.tsv`, `summary_tables_661.md` |
| Table S6 (cluster threshold); S3: 6.2% / 4.3% at 0.10, 0.112 -> 0.096, 67 (132) of the 661 lost | `06_damage_robustness/threshold_check_rerun.py`, run on the paper clustering (`--clusters $RES/addeam-orf-clustering --suffix _clustersMin100`) and on repeat (b) (defaults) | `$RES/addeam-orf-clustering/`, `$RES/addeam-orf-clustering-rerun/` (Z: `addeam_repeat_b_reads30bp_k3.zip`), `01_perorf_damage/orf_table_kapk.tsv.gz` (Z: `perorf_damage_table.tsv.gz`), `03_selection/661/set_661.tsv` | stdout (the table), `--out` (per-sequence TSV of the 661) |
| Table S7 (structure statistics of the 439 representatives) | `05_structure_function/f3_661/02_stats_fig3AB_661.py` | `f3_661/models_661_full.tsv`, `reps_661.tsv` (step 1) | `05_structure_function/f3_661/fig3_summary_counts_661.tsv` |

### Figures

| Paper item | Script | Input | Output |
|---|---|---|---|
| Figure 1 (workflow overview with the counts of each step) | `figures/fig1/make_fig1.py` with `fig1_config.json` (optional; the counts come from the rows below) | `Figure_1.png` of the first version in the working folder | `Figure_1_661.png` |
| Figure 2A (345 cluster profiles, 25 positions) | `01_perorf_damage/build_orf_table.py`, `figures.py`; `figures/make_figure2.py` | `01_perorf_damage/cluster_profiles_25pos.tsv` (Z: `perorf_supporting_tables.zip`), `figures/drafts/fig2A_redraw_data_cluster_curves.tsv` | `figures/paper/Figs_revised/Figure_2.png`, `figures/fig2/Figure_2.pdf`, `fig2A_data_cluster_curves.tsv`, `fig2A_data_medians.tsv` |
| Figure 2B (E-value, coverage, identity of the best hits of 456,797 ORFs) | `figures/make_figure2.py` (hit definition checked by `03_selection/s10_fig2b_hitdef.py`) | `01_perorf_damage/orf_table_kapk.tsv.gz` (Z: `perorf_damage_table.tsv.gz`) | `Figure_2.png`, `figures/fig2/fig2B_data_histograms.tsv`, `fig2B_data_kde.tsv` |
| Figure 2C (per-ORF C->T by identity class) | `figures/make_figure2.py` | per-ORF table (as above) | `Figure_2.png`, `figures/fig2/fig2C_data_summary.tsv`, `fig2C_data_violin_hist.tsv` |
| Figure 3A, 3B (pTM, pLDDT, TM-score, identity of 439 representatives) | `05_structure_function/f3_661/run_all.sh` (steps `01`, `02`, `09_fig3_manuscript.py`) | `03_selection/661/foldseek_661/cluster/new661_cluster.tsv` (Z: `foldseek_cluster_661.tsv`), `03_selection/foldseek_663/`, `03_selection/afdb_pdbout_17/`, `03_selection/colabfold_17/`, `$RES/colabfold/nr/`, `$RES/foldseek/` (Z: `model_scores_all_661.tsv`, `foldseek_results_661.tsv`) | `05_structure_function/f3_661/figures/Figure_3_manuscript.png`, `fig3AB_points_661.tsv` |
| Figure 3C (KEGG module completeness, 14 modules) | `05_structure_function/f3_661/run_all.sh` (steps `03`, `04`, `05`, `09`) | `$RES/eggnog/results/eggnog_output.emapper.annotations`, `03_selection/eggnog_17/out/` (Z: `eggnog_output_661.zip`); `$ANCPROT_KPC_ENV` | `Figure_3_manuscript.png`, `05_structure_function/f3_661/fig3C_data_661.tsv` |
| Figure S1 (per-ORF damage at 25 positions) | `figures/make_figure2.py` | per-ORF table | `figures/paper/SuppFigs_revised/FigS_perorf_violins.png`, `figures/fig2/FigS_perorf_violins_data_*.tsv` |
| Figure S2 (best-hit identity vs per-ORF damage) | `figures/figS10_identity_vs_damage.py` (then copied, see `figures/README.md`) | per-ORF table, `01_perorf_damage/cluster_profiles_25pos.tsv` | `figures/fig2/figS10/fig2_identity_vs_damage.png` (= `FigS_identity_vs_damage_2d.png`), `_data.tsv` |
| Figure S3 (damage of the 661 on their own reads); Results and S4: median 0.324 (0.259-0.394), G->A 0.328 | `figures/figS3_damage_661.py` | `03_selection/out/task3_perorf_damage.tsv`, per-ORF table | `figures/figS3_damage/FigS3_damage_661.png`, `FigS3_damage_661_numbers.tsv`, `_summary.tsv` |

### Numbers in the text

| Paper item | Script | Input | Output |
|---|---|---|---|
| Methods, S1: 67 runs, 35 libraries (32 also after capture), 100 runs of the project (20 not analyzed), 13 negative controls (9 extraction and 4 library blanks) | `00_runs_and_controls/build_manifest.py` | as Table S1 | `00_runs_and_controls/manifest/manifest.tsv`; Table S1 |
| Results, S1: 40 runs with ORFs (localities 119 / 69 / 50 / 75: 22 / 13 / 4 / 1); 1,931,752 ORFs (MEGAHIT 327,026, safe 766,786, unsafe 837,940) | `00_runs_and_controls/make_orf_counts.sh`, `build_table_s1_661.py` | `$RES/assembly-prokka-mmseqs-nr/*KapK*.ancient.orf.faa`, manifest | `00_runs_and_controls/orf_counts.tsv`; Table S1 |
| Results: "for 8 assemblies, the step produced no output" | no script; `tables_1_2.py` reports 8 assemblies without contigs (`tables_1_2/tables_1_2.log`) | `$RES/assembly/` | |
| Methods: nr release of 18 February 2025 with 707,028,945 sequences | command `mmseqs databases NR nr tmp`; the count is the number of entries of the database, `wc -l < "$ANCPROT_NR_DB/nr.index"` | `$ANCPROT_NR_DB` | |
| Results, Discussion: 993,281 clustered ORFs, 568,158 authenticated (57.2%; MEGAHIT 125,533, safe 209,374, unsafe 233,251), 425,123 not authenticated (42.8%), 48.6% of the ORFs with < 100 reads, 938,471 not clustered | `01_perorf_damage/build_membership.py`, `build_orf_table.py`, `summarize.py` | `$RES/addeam-orf-clustering/` (cluster reports), `$RES/other-evals/ancientness/ancient_orfs_min100.tsv`, `$ANCPROT_FIRST_VERSION/recon_damage/` | `01_perorf_damage/membership_kapk.tsv.gz`, `orf_table_kapk.tsv.gz` (Z: `perorf_damage_table.tsv.gz`), `summary_tables/funnel.tsv`, `summary_autogen.md` |
| Results: 541,890 distinct identifiers of the authenticated ORFs | `figures/fig2_numbers.py` | per-ORF table | `figures/fig2/fig2_numbers.tsv` |
| Results, Figure 2A caption: 115 BAM files, 345 profiles, 227 passing (first position median 0.40, range 0.05-0.66), 118 failing (at most 0.045, median 0.008), interior 0.03 / 0.004 | `figures/make_figure2.py`; `01_perorf_damage/summarize.py` | `01_perorf_damage/cluster_profiles_25pos.tsv` | `figures/fig2/fig2A_data_medians.tsv`; `01_perorf_damage/summary_tables/cluster_level_summary.tsv` |
| Results, Discussion, S3 (per-ORF damage): 0.415 (0.333-0.500), 91.6% / 1.6% above 0.05, 1.1% between 0.05 and 0.10, 47,684 (8.4%) authenticated without own damage, 7,632 exactly 0, 75% in 11 clusters (0.051-0.148), 188 of 227 clusters with 84.5%, 2% / 32% by read support, 110 BAM files (0.019-0.667, median 0.407), 94.2% agreement, 39,087 removed / 18,682 added, 37% with any of 12 substitution types, no-hit ORFs 0.447 / 95.7%, removal fractions by identity class (25.6% ... 35.7%) | `01_perorf_damage/summarize.py`, `extra_numbers.py` | `01_perorf_damage/orf_table_kapk.tsv.gz`, `cluster_profiles_25pos.tsv` | `01_perorf_damage/summary_tables/*.tsv`, `summary_autogen.md`, `extra_numbers.tsv` (Z: `perorf_supporting_tables.zip`) |
| S3: 20,061 ORFs checked, 17 differ (at most 0.003); 143 ORFs with only the stored 5-position values | `01_perorf_damage/check_pos1to5_large.py`, `test_len5_vs_len25.sh`; `build_orf_table.py` | `01_perorf_damage/profiles25/`, stored profiles in `$RES/addeam-orf-clustering/` | `01_perorf_damage/checks/prof25_vs_march_large_sample.tsv`, `logs/check_pos1to5_large.log`, `logs/step4_checks.txt` |
| Results (database search): 456,797 (80.4%) with a hit, 111,361 (19.6%) without, median identity 87%, one in nine below 50%, 24,543 (5.4%) at 100%, E-value 0 for 6,548; S3: median E-value 3e-77, coverage 0.99, identity 0.87 (0.68-0.97) | `figures/fig2_numbers.py` | per-ORF table | `figures/fig2/fig2_numbers.tsv` |
| S3: 78.5% covered over >= 90%; 110,180 distinct identifiers without a hit; 72.5% of the undamaged authenticated ORFs from five BAM files; cohort read support (median 241) and coverage (0.99); 1,341 of 1,518 from the five files | `02_cohort100/check_42_numbers.py` | per-ORF table, `02_cohort100/orf_groups.tsv.gz`, `accession_annotation.tsv` | `02_cohort100/check_42/check_42_numbers.log`, `top5_bam_files_undamaged.tsv`, `cohort_reads_qcov.tsv` |
| S3: 6,415 authenticated ORFs (1.4%) whose best hit is below 99% identity but with another hit of >= 99% | `01_perorf_damage/extra_numbers.py` | per-ORF table | `01_perorf_damage/summary_tables/extra_numbers.tsv` |
| Results, Discussion, S3 (100% identity cohort): 38,141 / 24,543 (64.3%) / 13,598 ORFs, medians 0.40 vs 0.42, broader definition 82,507, shorter ORFs, 5,443 / 6,590 targets | `01_perorf_damage/summarize.py` | per-ORF table | `01_perorf_damage/summary_tables/cohort_100pct.tsv`, `identity_qcov_status.tsv`, `summary_autogen.md` |
| Results, Discussion, S3 (taxa of the cohort): plants 41.9%, PFL68 39.9% (976 proteins), bacteria 99.7%; 2,943 bacterial, 1,518 undamaged; random sample PFL68 13.8%, plants 8.7%, bacteria 48.3%; 22,877 / 2,410 / 27 / 82 (57, 25) accessions, 589 / 552 ORFs; *Salix*, *Populus*; 5,007 organelle proteins; *Marinobacter* ...; medians 0.440 / 0.382 | `02_cohort100/01_select_groups.py` ... `05_subgroup_damage.py`, `06_group_pfl68_plant_bacteria.py` | per-ORF table, `$ANCPROT_NR_DB` (`nr.lookup`, `nr_h`, `nr_h.index`, `nr_mapping`), `$ANCPROT_NR_TAXDUMP`, NCBI E-utilities (GenPept records of the PFL68 accessions) | `02_cohort100/*.tsv`, `group_PFL68_plant_bacteria.tsv`, `subgroup_damage.tsv` (Z: `cohort100_tables.zip`) |
| Methods, S2: the two name lists (52,625 and 31,932 entries, identical to `grep -a`; 7,362 only through *Clostridium autoethanogenum*; no "methane") | `04_filter_provenance/06_list_evidence.sh`, `06b_list_evidence.py` | `$ANCPROT_NR_DB/nr_h`, `$RES/pathwayIDs/{methanogen,methanotroph}_ids_nr.csv` (Z: `nr_name_lists_2025-02-18.zip`) | `04_filter_provenance/a4_2004/list_pattern_evidence.tsv` |
| Methods, S2 (selection steps): 762,277 after step 1, 526,295 after step 2, 2,202 after step 3 (2,186 + 16), 663 after step 4, 661 after step 5 (653 methanogen, 8 methanotroph) | `03_selection/s01`-`s06`, `661/select_661_perorf.py`, `661/set_counts_661.py` | `$RES/assembly-prokka-mmseqs-nr/` (hit tables, `merged/`), `workflow/selection/notebooks/`, `04_pathway_match.ipynb`, `$RES/pathwayIDs/`, `$RES/other-evals/ancientness/ancient_orfs_min100.tsv`, per-ORF table | `03_selection/out/step1/`, `out/step2/KapK_merged.tsv`, `out/step2/pathways/`, `out/step4_exact/`, `out/new_set.tsv`, `661/set_661.tsv`, `661/selection/set_counts_661.tsv` |
| Methods (two properties of the selection): 15,058 and 16,482 authenticated ORFs that lost their target; 21 targets (22 ORFs) without a selected sequence; 433 targets, 76 with two and 76 with three sequences, 62 and 46 from one run; 21 sequences that depend on the file order; 371 of the 661 from run KapK-12-1-27_0 | `03_selection/s07_task2_consequences.py`, `661/s07_task2_consequences_661.py`, `661/set_counts_661.py` | `03_selection/out/` | `03_selection/661/selection/task2_counts_661.tsv`, `task2_target_multiplicity_661.tsv`, `task2_missed_list_targets_661.tsv`, `task2_ties_661.tsv`, `set_661_by_run_assembler.tsv` |
| Methods: 644 sequences folded in the first batch, 17 folded separately | `03_selection/s00_modelled_2004.py`, `s06_newset_report.py`, `s15`-`s17`, `661/set_counts_661.py` | `$RES/colabfold/nr/`, `$ANCPROT_FIRST_VERSION/F3_recompute/models_2004.tsv` | `03_selection/out/new_set_not_modelled.tsv`, `colabfold_17/`, `661/selection/set_counts_661.tsv` |
| Methods, Results, S4: 445 Foldseek clusters (324 singletons) | `03_selection/661/stage_661_models.py`, `661/foldseek_cluster_661.sh` | `03_selection/foldseek_663/models_663.tsv`, the model files (Z: `selected_structures_661.zip`); `$ANCPROT_FOLDSEEK` | `03_selection/661/foldseek_661/cluster/new661_cluster.tsv` (= Z: `foldseek_cluster_661.tsv`) |
| Methods: AlphaFold DB search of the 17 with Foldseek 11; 6 representatives with the reference pLDDT from the AlphaFold DB API, 2 without | `03_selection/s18_foldseek_663.sh`, `s19a_afdb_tplddt_17.py`; `05_structure_function/f3_661/01_build_tables_661.py`, `02_stats_fig3AB_661.py` | `03_selection/colabfold_17/`, `$ANCPROT_AFDB`, `$RES/foldseek/pdbout/` | `03_selection/foldseek_663/search/new17_afdb.tsv`, `afdb_pdbout_17/tplddt_17.tsv`; `05_structure_function/f3_661/models_661_full.tsv`, `fig3_summary_counts_661.tsv` |
| Results, S4, Table S7: 439 representatives (292 / 91 / 56), TM >= 0.8 for 340 (77.4%), 219 also pLDDT >= 90, 226 pLDDT >= 90, 267 pTM >= 0.8, 437 with a reference pLDDT, 26 at identity 0.2-0.4 with TM >= 0.8, median identity 0.61 (range 0.2-0.96), medians of Table S7 | `05_structure_function/f3_661/02_stats_fig3AB_661.py` | `f3_661/models_661_full.tsv`, `reps_661.tsv` | `05_structure_function/f3_661/fig3_summary_counts_661.tsv`, `fig3_counts_by_assembler_661.tsv`, `fig3AB_points_661.tsv` |
| S4 (sensitivity): 650 sequences with the best hit on a list, 432 representatives, no fraction changes by more than one percentage point | `05_structure_function/f3_661/08_sensitivity_subset_661.py` | `f3_661/models_661_full.tsv`, `04_filter_provenance/a4b_661/filter_per_orf_661.tsv` | `05_structure_function/f3_661/sensitivity_661_summary_counts.tsv`, `sensitivity_661_fractions.tsv` |
| Methods: 647 of the 661 annotated | `05_structure_function/f3_661/03_ko_lists_661.py`; `03_selection/s20e`, `s20f` (annotation of the 17) | `$RES/eggnog/results/eggnog_output.emapper.annotations`, `03_selection/eggnog_17/` (Z: `eggnog_output_661.zip`); `$ANCPROT_EMAPPER_ENV` | `05_structure_function/f3_661/eggnog_661.tsv` |
| Results, S4 (KEGG): 205 KOs, 34 in energy metabolism, 118 modules, 64 above 0, none complete, the 445 representatives give the same values, Figure 3C values (72.5%, 33.3%, 25.0%, 16.7%, 12.5%, 22.2%, 50.0%, 36.4%, 35.7%, 25.0%, 23.1%, 14.3%, 50.0%, 33.3%) | `05_structure_function/f3_661/03_ko_lists_661.py`-`06_table3_661.py` | eggNOG output (above); `$ANCPROT_KPC_ENV` | `05_structure_function/f3_661/KO_list_661.csv` (Z: `KO_list_661.txt`), `kegg_completeness_661.tsv`, `fig3C_data_661.tsv`, `supp_table_kegg_modules_661.tsv`, `table3_class_KOs_661.tsv` |
| S3 (robustness), Discussion: repeat (a) 567,295 kept, 1,304 added, 8.5%; repeat (b) 993,401 clustered, 563,879 (99.2%) kept, 4,279 removed, 12,900 added, 102 of 120, 9.7%; 17,077 status changes (1.7%), 93% undamaged; all 661 stay authenticated | `06_damage_robustness/rerun_addeam.sh` (the repeats), `compare_addeam_runs.py` | `$RES/assembly-orf-map/` (BAM lists and BAM files), AdDeam 1.0.0 (`$ANCPROT_ADDEAM_ENV`); `$RES/addeam-orf-clustering/`, `-rerun-original/`, `-rerun/` (Z: `addeam_repeat_a_same_options_k3.zip`, `addeam_repeat_b_reads30bp_k3.zip`), per-ORF table, `03_selection/661/set_661.tsv` | stdout; `--outdir`: `compare_per_list.tsv`, `compare_changed_orfs.tsv`, `compare_661.tsv` |
| (no number of the paper) membership probabilities of the undamaged authenticated ORFs, checked during the revision | `06_damage_robustness/membership_check.py` | `$RES/addeam-orf-clustering/`, per-ORF table, `01_perorf_damage/membership_kapk.tsv.gz` | `--outdir`: `membership_check_*.tsv`, `membership_check.md` |

`03_selection/s12_q3_reps_newset.py` (a report of the second revision session) and the first-version statistics it
reads are not behind any number of the paper.

## Licenses

- Code in this repository: MIT License, see [`LICENSE`](LICENSE).
- Data on Zenodo (https://doi.org/10.5281/zenodo.25167330): Creative Commons Attribution 4.0
  International (CC-BY-4.0).
