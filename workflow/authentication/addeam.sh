#!/bin/bash
# Usage: ./process_txt_files.sh
#
# Deposit note: ORF-level damage clustering with an AdDeam development version (March 2025; its
# clustering step is identical to commit f9841ff), which produced
# addeam-orf-clustering/*_clustersMin100. This is the April 2025
# copy; it differs from the version that ran only in shortened paths.
# Needs: ANCPROT_RESULTS (see config.example.sh); addeam-bam2prof.py and addeam-cluster.py on
# PATH (for an AdDeam checkout: export PATH="$ANCPROT_ADDEAM:$PATH").
# Input: one .txt file per ORF-mapping BAM in $ANCPROT_RESULTS/assembly-orf-map, holding the
# path of that BAM (these lists were written outside this script).

# Set the path to the directory with your txt files (dirA)
dirA="${ANCPROT_RESULTS:?}/assembly-orf-map"
# Set the path to the directory where you want results (dirB)
dirB="${ANCPROT_RESULTS:?}/addeam-orf-clustering"

# Create the output directory if it doesn't exist
mkdir -p "$dirB"

# Iterate over all txt files in dirA
for file in "$dirA"/*.txt; do
    # If no txt files exist, warn and exit the loop
    [ -e "$file" ] || { echo "No .txt files found in $dirA"; break; }
    
    # Get the base name without the .txt extension
    base=$(basename "$file" .txt)
    
    # Define the output directories in dirB
    profiles="${dirB}/${base}_profiles"
    clusters="${dirB}/${base}_clustersMin100"
    
    # Check conditions:
    # 1. If profiles doesn't exist OR is empty: run both commands.
    # 2. Else, if profiles exists and is non-empty but clusters doesn't exist OR is empty: run only cluster.py.
    # 3. Otherwise, skip processing.
    
    if [ ! -d "$profiles" ] || [ -z "$(ls -A "$profiles" 2>/dev/null)" ]; then
        # Case 1: profiles missing or empty → run both commands.
        mkdir -p "$profiles"
        mkdir -p "$clusters"
        
        echo "Processing file: $file"
        echo "  -> Profiles: $profiles (running bam2prof.py)"
        echo "  -> Clusters: $clusters (running cluster.py)"

        export OMP_NUM_THREADS="1";
        
        addeam-bam2prof.py \
            -meta \
            -o "$profiles" \
            "$file"
        
        addeam-cluster.py \
            -i "$profiles" \
            -o "$clusters" \
            -q 1 \
            -m 100
            
    elif [ ! -d "$clusters" ] || [ -z "$(ls -A "$clusters" 2>/dev/null)" ]; then
        # Case 2: profiles exists (and non-empty) but clusters missing or empty → run only cluster.py.
        mkdir -p "$clusters"
        
        echo "Processing file: $file"
        echo "  -> Profiles: $profiles (exists and non-empty, skipping bam2prof.py)"
        echo "  -> Clusters: $clusters (running cluster.py)"

        export OMP_NUM_THREADS="1";
        
        addeam-cluster.py \
            -i "$profiles" \
            -o "$clusters" \
            -q 1 \
            -m 100
            
    else
        # Case 3: Both profiles and clusters exist and are non-empty → skip.
        echo "Output for $file already exists (both profiles and clusters are non-empty). Skipping..."
    fi
done
