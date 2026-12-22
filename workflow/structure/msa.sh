#!/bin/bash
# Deposit note: computed the MSAs of the original selection (msaOut/, 2025-03-19), run by hand with
# colabfold_search and a self-compiled MMseqs2 15-6f452. faa.list lists the six input FASTA files
# (methanogen/methanotroph x mega/safe/unsafe) in $ANCPROT_RESULTS/colabfold/nr/inputSeqs.
# Needs: ANCPROT_COLABFOLD_ENV, ANCPROT_RESULTS, ANCPROT_MMSEQS, ANCPROT_COLABFOLD_DB
# (see config.example.sh).

# Load Conda environment
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ANCPROT_COLABFOLD_ENV:?}"

# Define input file list
FILE_LIST="${ANCPROT_RESULTS:?}/colabfold/nr/inputSeqs/faa.list"

# Define output directory
OUTPUT_DIR="${ANCPROT_RESULTS:?}/colabfold/nr/msaOut"

# Ensure output directory exists
mkdir -p "$OUTPUT_DIR"

# Read each file from the list and process it sequentially
while IFS= read -r INPUT_FILE; do
    # Extract filename without path for output directory
    FILE_ID=$(basename "$INPUT_FILE" .faa)

    # Check if the input file exists
    if [[ ! -f "$INPUT_FILE" ]]; then
        echo "Error: FASTA file $INPUT_FILE not found!" >&2
        continue  # Skip to next file instead of exiting
    fi

    # Create output subdirectory
    mkdir -p "${OUTPUT_DIR}/${FILE_ID}"

    # Run ColabFold search
    colabfold_search --mmseqs "${ANCPROT_MMSEQS:?}" --threads 32 "$INPUT_FILE" "${ANCPROT_COLABFOLD_DB:?}/" "${OUTPUT_DIR}/${FILE_ID}"

    echo "ColabFold search completed for $INPUT_FILE"
done < "$FILE_LIST"

