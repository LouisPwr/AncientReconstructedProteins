#!/bin/bash
#SBATCH --job-name=colabfold_batch
#SBATCH --output=colabfold_%A_%a.out
#SBATCH --error=colabfold_%A_%a.err
#SBATCH --array=0-5
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --partition=gpu

# Deposit note: as run for the methanotroph mega list (job 79597, 2025-03-20). The other five fold
# jobs used copies of this script with another a3mlist and --array (one of them also restricted
# to a single node); see fold_jobs.tsv.
# Needs: ANCPROT_RESULTS and ANCPROT_COLABFOLD_ENV, exported to the job (source config.sh before sbatch).

# Read the file path from filelist.txt using the SLURM_ARRAY_TASK_ID
# Note: SLURM array indices start at 0, so we add 1 to get the correct line number
a3mlist="${ANCPROT_RESULTS:?}/colabfold/nr/msaOut/methanotroph_mega.list"

FILE=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" ${a3mlist})

# Extract the base filename (without .a3m extension) for naming the output directory
BASENAME=$(basename "$FILE" .a3m)
BASEDIR=$(basename "$a3mlist" .list)

OUTPUT="${ANCPROT_RESULTS:?}/colabfold/nr/MODEL_OUT/${BASEDIR}/${BASENAME}"

# Activate your conda environment
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ANCPROT_COLABFOLD_ENV:?}"

# Run the colabfold_batch command
colabfold_batch "$FILE" "$OUTPUT" --num-seeds 2 --num-model 5 --num-recycle 3

