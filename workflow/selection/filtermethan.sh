#!/bin/bash
# This script creates a subdirectory "pathways" and for each *_merged.tsv file,
# it creates two filtered TSV files based on two identifier files:
# methanogen_ids_nr.csv and methanotroph_ids_nr.csv.
#
# For example, for TAF_merged.tsv, it will create:
#   pathways/TAF_methanogen.tsv
#   pathways/TAF_methanotroph.tsv
#
# Deposit note: run on 2025-03-17 in $ANCPROT_RESULTS/assembly-prokka-mmseqs-nr/merged/grouped, on the
# *_merged.tsv tables there, one per sample group (the paper uses KapK_merged.tsv), written by
# notebooks/02.AB_grouping_one_per_target.ipynb.
# Needs: ANCPROT_RESULTS (see config.example.sh).

# Create output directory if it doesn't exist
mkdir -p pathways

# Declare an associative array mapping identifier files to the corresponding output suffix
declare -A id_files=(
    ["${ANCPROT_RESULTS:?}/pathwayIDs/methanogen_ids_nr.csv"]="methanogen"
    ["${ANCPROT_RESULTS:?}/pathwayIDs/methanotroph_ids_nr.csv"]="methanotroph"
)

# Loop through each merged TSV file
for tsv_file in *_merged.tsv; do
    # Get the basename without the "_merged.tsv" suffix
    base_name="${tsv_file%_merged.tsv}"
    
    # Loop through each identifier file and its corresponding output suffix
    for id_file in "${!id_files[@]}"; do
        suffix="${id_files[$id_file]}"
        output_file="pathways/${base_name}_${suffix}.tsv"
        
        # Use AWK to filter rows:
        # - First, read the identifier file, clean it (remove null characters), and extract the first token.
        # - Then, for the TSV file, print the header and only rows where the second column is in the identifier list.
        awk 'BEGIN { FS="\t"; OFS="\t" }
            NR==FNR {
                gsub("\x00", "", $0);           # Remove any null characters
                split($0, fields, " ");         # Split line by spaces
                entries[fields[1]] = 1;         # Store the first field as key
                next
            }
            FNR==1 { print; next }              # Always print the header row
            ($2 in entries) { print }           # Print the row if the second column is found in entries
        ' "$id_file" "$tsv_file" > "$output_file"
        
        echo "Created $output_file from $tsv_file using $id_file"
    done
done

