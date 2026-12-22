# config.example.sh - locations used by the scripts of this repository.
#
# How to use it:
#   cp config.example.sh config.sh     # config.sh is your local copy; do not commit it
#   (edit config.sh: replace every /path/to/... by the location on your system)
#   source config.sh                   # in every shell that runs the scripts
#
# Shell scripts read these variables directly; Python scripts read them through
# revision/common/paths.py, which stops with an error naming the variable if a needed one
# is not set. No script has a built-in default for any of them.
# Each script lists the variables it needs in its header; you only have to set those.

# Root of the workflow project: the directory in which the Snakemake pipeline
# (snakemake_pipeline/) was run. Its results are below data/results.
export ANCPROT_PROJECT=/path/to/project

# Results of the Snakemake pipeline and of the non-Snakemake workflow steps
# (stats/, assembly/, assembly-orf-map/, addeam-orf-clustering/, colabfold/, foldseek/, eggnog/, ...).
export ANCPROT_RESULTS="$ANCPROT_PROJECT/data/results"

# Working directory of the Snakemake pipeline (absolute path), normally the snakemake_pipeline/
# folder of this repository; written into snakemake_pipeline/config/config.yaml as wdir (envsubst).
export ANCPROT_PIPELINE_DIR=/path/to/AncientReconstructedProteins/snakemake_pipeline

# Root directory for the outputs of the analyses in revision/ (each analysis writes into
# its own subdirectory below it).
export ANCPROT_WORK=/path/to/work

# Directory with the MMseqs2 database of NCBI nr (FASTA release of 18 February 2025, built
# with "mmseqs databases NR"): files nr, nr_h, nr.lookup, nr_mapping, ...; the database
# itself is $ANCPROT_NR_DB/nr.
export ANCPROT_NR_DB=/path/to/nr_dir

# Directory with the local ColabFold databases used by colabfold_search
# (uniref30_2302_db, colabfold_envdb_202108_db, ...).
export ANCPROT_COLABFOLD_DB=/path/to/colabfold_db

# localColabFold installation: the conda environment that provides colabfold_batch and
# colabfold_search (ColabFold 1.5.5).
export ANCPROT_COLABFOLD_ENV=/path/to/localcolabfold/colabfold-conda

# MMseqs2 binary passed to colabfold_search for the MSAs (release 15-6f452).
export ANCPROT_MMSEQS=/path/to/MMseqs2-15-6f452/build/bin/mmseqs

# Foldseek database of the AlphaFold database (UniProt entries, model version 4): the
# database name as given to "foldseek easy-search" (path prefix of the database files).
export ANCPROT_AFDB=/path/to/foldseek-db/uniprot

# eggNOG-mapper data directory with the eggNOG 5.0.2 database (eggnog.db, eggnog_proteins.dmnd, ...).
export ANCPROT_EGGNOG_DATA=/path/to/eggnog_data

# AdDeam: a checkout of https://github.com/LouisPwr/AdDeam or an installation prefix
# (see the README for the AdDeam version of each step).
export ANCPROT_ADDEAM=/path/to/AdDeam

# AdDeam development version used for the contig-level damage screen (before the rename of
# 9 March 2025): a checkout that contains bam2prof.py and cluster.py
# (workflow/authentication/addeamParallel.sh).
export ANCPROT_ADDEAM_DEV=/path/to/AdDeam_dev

# Maximum number of threads any single tool or script may use.
export ANCPROT_THREADS=4

# Directory for temporary files (large for the MMseqs2 and Foldseek steps).
export ANCPROT_TMP=/path/to/tmp

# ---- Added for the analysis scripts in revision/ (00_ to 06_, figures/) ----

# Tables from the first version of the analysis that some revision scripts read but that no
# script of this repository writes (session-1 reconstruction of the first submission):
#   recon_damage/kapk_orf_idxstats.tsv.gz, recon_damage/folded_2004_ids.tsv,
#   recon_damage/folded_2004_id_collision.tsv, recon_damage/fig2b_besthits_id_collision.tsv
#                                                (per-ORF read counts; the 2,004 sequences folded in
#                                                 the first version; the 185 of them with an ID
#                                                 collision between assembler modes; the first-version
#                                                 Figure 2B best hits with such a collision)
#   F3_recompute/{models_2004.tsv, reps_corrected.tsv, cluster_handling.tsv, fig3_summary_counts.tsv,
#                 supp_table_kegg_modules.tsv, fig3C_data.tsv, table3_corrected.tsv}
#                                                (first-version Figure 3 / Table 3 tables, used for
#                                                 comparisons and checks)
export ANCPROT_FIRST_VERSION=/path/to/first_version_tables

# Session-2 versions (663 sequences) of TableS1_runs.tsv, TableS2_selection.tsv and
# TableS3_kegg_modules.tsv. The table builders compare their output with them (checks only).
export ANCPROT_PREV_TABLES=/path/to/supplementary_tables_663

# NCBI taxonomy dump (names.dmp, nodes.dmp, merged.dmp, delnodes.dmp) downloaded together with
# the nr database by "mmseqs databases NR" (in the original installation a tmp/<id>/taxonomy
# folder inside $ANCPROT_NR_DB).
export ANCPROT_NR_TAXDUMP=/path/to/nr_dir/tmp/taxonomy

# Foldseek 11 binary (commit b853a934220a12e4a1815dbc7640b88dc9f17c75): clustering of the
# selected models and the AlphaFold DB search of the 17 sequences folded separately.
export ANCPROT_FOLDSEEK=/path/to/foldseek/bin/foldseek

# Python environment with kegg-pathways-completeness 1.3.0 (envs/kpc_1.3.0.yml); must contain
# bin/give_completeness and the package's bundled pathways_data/.
export ANCPROT_KPC_ENV=/path/to/kpc_1.3.0

# Python environment with eggNOG-mapper 2.1.12 (envs/emapper_2.1.12.yml): bin/python3, bin/emapper.py.
export ANCPROT_EMAPPER_ENV=/path/to/emapper_2.1.12

# Directory with one folder per DIAMOND release, each holding the diamond binary:
# diamond_2.1.11/ (production eggNOG-mapper run) and the releases compared by s20c_diamond_probe.sh.
export ANCPROT_DIAMOND_ROOT=/path/to/diamond_releases

# Conda environment with AdDeam 1.0.0 (envs/addeam_1.0.0.yml): bin/addeam-bam2prof.py,
# bin/addeam-cluster.py (repeat of the ORF-level damage profiles and clustering,
# revision/06_damage_robustness/rerun_addeam.sh).
export ANCPROT_ADDEAM_ENV=/path/to/addeam_1.0.0_env
