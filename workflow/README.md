# workflow/: steps of the original analysis outside Snakemake

These are the scripts and notebooks of the original analysis (2025) that ran outside the Snakemake
pipeline (`snakemake_pipeline/`), in the versions that produced the results. They are copies of the
originals in which only locations were changed: absolute paths became the `ANCPROT_` variables of
`config.example.sh` (repository root), the personal conda installation became
`source "$(conda info --base)/etc/profile.d/conda.sh"`, and each file got a short "Deposit note"
comment. Commands, options and logic are unchanged (for the notebooks, see below), including fixed thread counts, SLURM headers and
the hard-coded list names. Set the variables with `source config.sh` before running a script. For
SLURM jobs, submit from that shell, because sbatch passes the environment on to the job.

## Order of the steps

| Step | File | Input | Output (below `$ANCPROT_RESULTS`) |
|---|---|---|---|
| 0. nr database | command `mmseqs databases NR nr tmp` (MMseqs2) | NCBI nr FASTA (18 February 2025) | MMseqs2 database `nr` (`$ANCPROT_NR_DB`) |
| 1. Assembly, contig- and ORF-level nr search, read mapping | `../snakemake_pipeline/` | reads | `assembly/`, `assembly-mmseqs-nr/`, `assembly-contig-map/`, `assembly-prokka-mmseqs-nr/`, `assembly-orf-map/` |
| 2. Contig-level damage screen | `authentication/addeamParallel.sh` | contig-mapping BAMs | `addeam-clustering/` (see "Not recorded" below) |
| 3. ORF-level damage clustering | `authentication/addeam.sh` | ORF-mapping BAMs | `addeam-orf-clustering/*_clustersMin100` |
| 4. Damaged ORFs | `selection/notebooks/01_A_ancientorfs_paths.ipynb` | step 3 | `other-evals/ancientness/ancient_orfs_min100.tsv` (threshold 0.05) |
| 5. One row per ORF and run | `selection/notebooks/02.AA_merge_uniqeTarget_per_assembler.ipynb` | nr hits of the ORFs | `assembly-prokka-mmseqs-nr/merged/*_merged.tsv` |
| 6. One table per sample group | `selection/notebooks/02.AB_grouping_one_per_target.ipynb` | step 5 | `assembly-prokka-mmseqs-nr/merged/grouped/KapK_merged.tsv` |
| 7. Methanogen and methanotroph hits | `selection/filtermethan.sh` | step 6, `pathwayIDs/*_ids_nr.csv` | `.../grouped/pathways/KapK_methanogen.tsv`, `KapK_methanotroph.tsv` |
| 8. MSAs | `structure/msa.sh` | `colabfold/nr/inputSeqs/*.faa` | `colabfold/nr/msaOut/` |
| 9. Structure prediction | `structure/fold_sbatch.sh`, `structure/fold_jobs.tsv` | step 8 | `colabfold/nr/MODEL_OUT/` |
| 10. AlphaFold database search | `structure/foldseek3.sh` | merged models of step 9 | `foldseek/foldsearch3/` |
| 11. Functional annotation | `annotation/eggnog.sh`, `annotation/eggnog.py` | `foldseek/mergedpdbs/pool_id/foldseek_fasta/all.fasta` | `eggnog/results/eggnog_output.emapper.*` |

The notebooks at the repository root (`01_` to `07_`) are the public versions of the selection and
analysis notebooks of the first submission. The ones in `selection/notebooks/` contain
the code that produced the files used in the paper; a "Deposit note" comment says where they differ from
the notebooks as last saved on the original server.

Not recorded: for the contig-level damage screen (step 2), how the lists of BAM paths were written and
which script turned the cluster reports into the list of contigs that passed
(`$ANCPROT_RESULTS/ancient_headers_all.csv`, read by the Snakemake pipeline).

## The six fold jobs

`structure/fold_jobs.tsv` lists the six ColabFold array jobs: list, number of sequences, array
range, SLURM job ID, script and outcome. `fold_sbatch.sh` is the original script, as run for the
methanotroph mega list (job 79597). The three methanogen jobs (75113, 75546 and 75561) used copies of
it that differed only in the list and the array size, so they kept the 2-hour limit and had no limit
on concurrent tasks. These copies were not kept. The two other methanotroph jobs used
`fold_sbatch2.sh` and `fold_sbatch3.sh`, which differ from `fold_sbatch.sh` in the list and the array
size (`fold_sbatch3.sh` also requests a single node). To repeat a job, set `a3mlist` and `--array`
(0 to the number of lines of the list minus 1) in a copy of `fold_sbatch.sh`.

## Variables used

| Variable | Used by |
|---|---|
| `ANCPROT_RESULTS` | all scripts and notebooks |
| `ANCPROT_ADDEAM` | `authentication/addeam.sh` (put `addeam-bam2prof.py` and `addeam-cluster.py` on `PATH`) |
| `ANCPROT_ADDEAM_DEV` | `authentication/addeamParallel.sh` (AdDeam checkout with `bam2prof.py` and `cluster.py`) |
| `ANCPROT_COLABFOLD_ENV` | `structure/msa.sh`, `structure/fold_sbatch.sh` |
| `ANCPROT_COLABFOLD_DB` | `structure/msa.sh` |
| `ANCPROT_MMSEQS` | `structure/msa.sh` (MMseqs2 binary for colabfold_search) |
| `ANCPROT_AFDB` | `structure/foldseek3.sh` |
| `ANCPROT_EGGNOG_DATA` | `annotation/eggnog.py` |

## Versions

- AdDeam: a development version (March 2025; its clustering step is identical to commit f9841ff),
  for the ORF-level clustering (`addeam.sh`); an earlier development version (commit not recorded) for the contig-level screen
  (`addeamParallel.sh`).
- colabfold_search with MMseqs2 15-6f452 (`msa.sh`); ColabFold 1.5.5 (b0bbeb5) for
  `colabfold_batch` (`fold_sbatch.sh`). The 17 sequences folded later
  (`revision/03_selection/s16_colabfold_17.sh`) used the MMseqs2 of the ColabFold installation,
  17-b804f (identical MSAs in a test on 8 sequences).
- Foldseek 10.941cd33 (`foldseek3.sh`).
- eggNOG-mapper 2.1.12 (`eggnog.py`).
- MMseqs2 commit 3bcbdbab for the nr searches (Snakemake pipeline).
