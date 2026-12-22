# Environments of the analyses in `revision/`

Each file lists the exact versions of the Python packages that the scripts import, as they
were installed when the analyses ran. Create an environment with
`conda env create -f envs/<file>.yml`. The Snakemake rules use no conda environments; their tools
must be on `PATH` or set in the pipeline config (versions in the top-level README and in
`snakemake_pipeline/README.md`).

| File | Python | Packages | Used by (as run) |
|---|---|---|---|
| `py38_anaconda2021_05.yml` | 3.8.8 | pandas 1.2.4, numpy 1.20.1, scipy 1.6.2, matplotlib 3.3.4 | `revision/01_perorf_damage/*.py`; `revision/03_selection/s00`-`s11`, `s14`-`s18a`, `s20a`, `s20b`, `s20d`, `s20f` (`s01`, `s02`, `s05` recorded in their timing logs; the others ran from the same session `PATH`); `revision/04_filter_provenance/first_version_2004/*.py`, `03b_nr_records.py`, `03c_taxonomy_fallback.py`, `06b_list_evidence.py`; `revision/00_runs_and_controls/build_manifest.py`, `controls_from_kapk_data.py` |
| `py38_s12.yml` | 3.8.8 | pandas 1.5.3, numpy 1.22.1 | `revision/03_selection/s12_q3_reps_newset.py` (the same interpreter started without `-I`, so the user site packages were loaded) |
| `py312_system.yml` | 3.12.3 | pandas 2.1.4, numpy 1.26.4, scipy 1.11.4, matplotlib 3.6.3 | `revision/figures/make_figure2.py`, `fig2_numbers.py`, `figS10_identity_vs_damage.py`; `revision/02_cohort100/01_select_groups.py`, `03_annotate_summarize.py`; `revision/00_runs_and_controls/tables_1_2.py` (written after the analysis; full run with this interpreter) |
| `anaconda_2025_12.yml` | 3.13.9 | pandas 2.3.3, numpy 2.3.5, scipy 1.16.3, matplotlib 3.10.6, seaborn 0.13.2, Pillow 12.0.0 | `revision/05_structure_function/f3_661/*.py`, `build_table_s3_661.py`; `revision/04_filter_provenance/00_keys_663.py`, `02_collect_raw_hits_663.py`, `03d_merge_nr_records.py`, `04_build_tables_663.py` (through `run_all.sh`), `a4b_06_summary_661.py`, `build_table_s2_661.py`; `revision/03_selection/661/*.py`; `revision/00_runs_and_controls/build_table_s1_661.py`; `revision/figures/figS3_damage_661.py`, `fig1/make_fig1.py`; `revision/06_damage_robustness/*.py` (reproduction of the paper numbers) |
| `emapper_2.1.12.yml` | 3.8.8 | eggNOG-mapper 2.1.12 (pip; eggNOG 5.0.2 database) | `revision/03_selection/s20_eggnog_17.sh`, `s20c_diamond_probe.sh`, `s20e_eggnog_663_diamond2111.sh` |
| `kpc_1.3.0.yml` | 3.13.9 | kegg-pathways-completeness 1.3.0 (pip) | `give_completeness`, called by `revision/05_structure_function/f3_661/04_kegg_completeness_tool_661.py` and `build_table_s3_661.py` |
| `addeam_1.0.0.yml` | 3.13.5 | AdDeam 1.0.0 (conda) | `revision/06_damage_robustness/rerun_addeam.sh` |

Interpreter not recorded: `revision/02_cohort100/04_block_wgs.py`, `05_subgroup_damage.py` (need pandas; any of
the environments above), `revision/03_selection/s19a_afdb_tplddt_17.py`, `s19b_eggnog_input_17.py` (header:
`python3`). `revision/02_cohort100/check_42_numbers.py` was recorded as `python3 -I` without the path; its outputs
are reproduced byte for byte by `py312_system.yml` and `anaconda_2025_12.yml` but not by `py38_anaconda2021_05.yml`
(scipy 1.6.2 has another Mann-Whitney default), so use one of the two newer environments.
`revision/02_cohort100/06_group_pfl68_plant_bacteria.py` was written for the deposit (standard library).

Standard library only (run with any Python >= 3.8): `revision/00_runs_and_controls/*.py`, the
`revision/04_filter_provenance` scripts, `revision/06_damage_robustness/compare_addeam_runs.py`,
`threshold_check_rerun.py`, `revision/02_cohort100/01_select_groups.py`, `03_annotate_summarize.py`,
`06_group_pfl68_plant_bacteria.py`, and the `revision/03_selection` steps that only read and write tables.

Deposit test run: the scripts were run again from this repository with the interpreters of the table (and, for
`s12_q3_reps_newset.py`, also with `anaconda_2025_12.yml`), and their outputs compared with the analysis outputs.
`05_subgroup_damage.py` was tested with
`anaconda_2025_12.yml`, `06_group_pfl68_plant_bacteria.py` with `py312_system.yml` and `anaconda_2025_12.yml`, `check_42_numbers.py` with
all three Python environments (see above).

Command-line tools of the Snakemake pipeline (not in these files): leeHom 1.2.17, samtools 1.13, seqkit 2.9.0,
BBTools 38.31; the version of vsearch was not recorded. The other tools are in the table of the top-level README.

Notes:
- `py38_anaconda2021_05.yml` describes the base environment of an Anaconda 2021.05 installation started as
  `python3 -I` (isolated mode, no user site packages). `py38_s12.yml` is the same interpreter started without `-I`.
- `py312_system.yml` describes the system Python of an Ubuntu 24.04 server (distribution
  packages). conda-forge may not offer matplotlib 3.6.3 for Python 3.12; the file says what to
  do in that case.
- ColabFold 1.5.5 was used through localColabFold (conda environment `$ANCPROT_COLABFOLD_ENV`:
  colabfold 1.5.5, alphafold-colabfold 2.3.7, jax 0.4.35); the MSAs were computed with
  `colabfold_search` and the MMseqs2 binary `$ANCPROT_MMSEQS` (release 15-6f452) for the 644 sequences of the
  first batch, and with the MMseqs2 of the ColabFold environment (17-b804f) for the 17 sequences folded separately
  (`revision/03_selection/s16_colabfold_17.sh`; a test on 8 sequences gave identical MSAs). These environments are
  not reproduced here; see the tool versions in the top-level README.
