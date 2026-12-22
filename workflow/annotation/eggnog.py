#!/usr/bin/env python3
# Deposit note: the version that ran on 2025-03-26 (job 93557). Needs ANCPROT_RESULTS and
# ANCPROT_EGGNOG_DATA (see config.example.sh).

import os
import subprocess
from pathlib import Path

# Configuration
input_fasta = os.environ["ANCPROT_RESULTS"] + "/foldseek/mergedpdbs/pool_id/foldseek_fasta/all.fasta"  # <-- Change this to your input file
output_basename = "eggnog_output"
output_dir = Path("results")
data_dir = Path(os.environ["ANCPROT_EGGNOG_DATA"])

# Ensure output directory exists
output_dir.mkdir(parents=True, exist_ok=True)

# Construct the emapper command
cmd = [
    "emapper.py",
    "-i", input_fasta,
    "--itype", "proteins",
    "-o", output_basename,
    "--cpu", "34",
    "--data_dir", str(data_dir),
    "--output_dir", str(output_dir),
    "--go_evidence", "all",
    "--target_orthologs", "all"
]

# Run the command
print("Running eggNOG-mapper...")
try:
    subprocess.run(cmd, check=True)
    print("Done.")
except subprocess.CalledProcessError as e:
    print(f"Error: eggNOG-mapper failed\n{e}")

