#!/bin/bash
#SBATCH --job-name=eggnog_mapper
#SBATCH --output=eggnog_mapper_%j.out
#SBATCH --error=eggnog_mapper_%j.err
#SBATCH --time=24:00:00            # Adjust as needed
#SBATCH --cpus-per-task=34
#SBATCH --mem=128G                  # Adjust memory as needed
#SBATCH --partition=all      # Replace with your cluster's partition
#SBATCH --ntasks=1

# Deposit note: as run on 2025-03-26 (job 93557; eggNOG-mapper 2.1.12 in a conda environment named
# eggnog), submitted from $ANCPROT_RESULTS/eggnog, where eggnog.py was kept (copy it there; eggnog.py
# writes to ./results).
# Needs: ANCPROT_RESULTS; eggnog.py also needs ANCPROT_EGGNOG_DATA (see config.example.sh).

# Load modules or activate conda environment if needed
# Example for conda:


source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate eggnog 

# Run the Python script
python "${ANCPROT_RESULTS:?}/eggnog/eggnog.py"

