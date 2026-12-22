#!/bin/bash
#SBATCH --job-name=foldseek_search
#SBATCH --array=0-9           # Adjust this range based on the number of groups (6 groups => indices 0 to 5)
#SBATCH --cpus-per-task=50
#SBATCH --mem=800G
#SBATCH --time=32:00:00       # Adjust the time limit as needed
#SBATCH --output=foldseek_%A_%a.out
#SBATCH --error=foldseek_%A_%a.err

# Deposit note: produced foldsearch3/ (job 83718, 2025-03-22, Foldseek 10.941cd33; the commands in the
# job logs match this file), the AlphaFold-database hits of the models of the original selection.
# Needs: ANCPROT_RESULTS, ANCPROT_AFDB (see config.example.sh) and a conda environment named foldseek.
# Array of merged pdb file paths.
merged_files=(
"${ANCPROT_RESULTS:?}/foldseek/mergedpdbs/methanogen_unsafe_db/methanogen_unsafe"
"${ANCPROT_RESULTS:?}/foldseek/mergedpdbs/methanotroph_unsafe_db/methanotroph_unsafe"
"${ANCPROT_RESULTS:?}/foldseek/mergedpdbs/methanogen_safe_db/methanogen_safe"
"${ANCPROT_RESULTS:?}/foldseek/mergedpdbs/methanogen_unsafe_db/methanogen_unsafe"
"${ANCPROT_RESULTS:?}/foldseek/mergedpdbs/methanotroph_safe_db/methanotroph_safe"
"${ANCPROT_RESULTS:?}/foldseek/mergedpdbs/methanotroph_unsafe_db/methanotroph_unsafe"
"${ANCPROT_RESULTS:?}/foldseek/mergedpdbs/methanogen_mega_db/methanogen_mega"
"${ANCPROT_RESULTS:?}/foldseek/mergedpdbs/methanotroph_mega_db/methanotroph_mega"
)

# Select the merged file for this array task using SLURM_ARRAY_TASK_ID
query_file=${merged_files[$SLURM_ARRAY_TASK_ID]}


source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate foldseek

name=$(basename "$query_file" .pdb)
outdir="${ANCPROT_RESULTS:?}/foldseek/foldsearch3"
mkdir -p ${outdir}

outname="${outdir}/${name}.tsv"

# Run foldseek easy-search.
# The command format is: foldseek easy-search <query_file> <target_db> <output_prefix> <temp_folder>
foldseek easy-search "$query_file" "${ANCPROT_AFDB:?}" ${outname} "tmp/tmp3_${name}" --format-output query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qcov,tcov,alntmscore,qtmscore,ttmscore,prob --threads 50 --split-memory-limit 500G



#--format-mode 0 --format-output query,target,evalue,gapopen,pident,fident,nident,qstart,qend,qlen,tstart,tend,tlen,alnlen,bits,mismatch,qcov,tcov,qset,qsetid,tset,tsetid,lddt,qtmscore,ttmscore,alntmscore,prob 




# --format-output query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qca,tca,alntmscore,qtmscore,ttmscore,prob,qcov,tcov --threads 50 --split-memory-limit 550G 

