#!/bin/bash
# Usage: ./process_txt_files.sh
#
# Deposit note: contig-level damage screen with an earlier AdDeam development version (commit not
# recorded): bam2prof.py -meta and cluster.py -q 1 -m 100 on the contig-mapping BAMs.
# Needs: ANCPROT_RESULTS and ANCPROT_ADDEAM_DEV (checkout of that AdDeam version, providing
# bam2prof.py and cluster.py), GNU parallel.
# Input: one .txt file per contig-mapping BAM in $ANCPROT_RESULTS/assembly-contig-map, holding the
# path of that BAM.

# Set paths
dirA="${ANCPROT_RESULTS:?}/assembly-contig-map"
dirB="${ANCPROT_RESULTS:?}/addeam-clustering"

# Create the output directory if it doesn't exist
mkdir -p "$dirB"

# Export variables so they are visible to GNU parallel
export dirA dirB

# Function to process a single file
process_file() {
    file="$1"
    base=$(basename "$file" .txt)
    profiles="${dirB}/${base}_profiles"
    clusters="${dirB}/${base}_clusters"

    if [ ! -d "$profiles" ] || [ -z "$(ls -A "$profiles" 2>/dev/null)" ]; then
        mkdir -p "$profiles" "$clusters"
        echo "Processing file: $file (running bam2prof.py and cluster.py)"
        python "${ANCPROT_ADDEAM_DEV:?}/bam2prof.py" -meta -o "$profiles" "$file"
        python "${ANCPROT_ADDEAM_DEV:?}/cluster.py" -i "$profiles" -o "$clusters" -q 1 -m 100

    elif [ ! -d "$clusters" ] || [ -z "$(ls -A "$clusters" 2>/dev/null)" ]; then
        mkdir -p "$clusters"
        echo "Processing file: $file (running only cluster.py)"
        python "${ANCPROT_ADDEAM_DEV:?}/cluster.py" -i "$profiles" -o "$clusters" -q 1 -m 100

    else
        echo "Skipping $file (already processed)"
    fi
}

export -f process_file  # Make function available to parallel

# Run in parallel (1 thread per file)
find "$dirA" -name "*.txt" | parallel --jobs 10 process_file {}
