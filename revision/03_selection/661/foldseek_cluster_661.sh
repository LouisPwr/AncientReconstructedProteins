#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# The host name is no longer printed to the log.
# Logic unchanged.
# Foldseek 11 clustering of the 661 selected models (GBE revision session 3, 2026-12-20).
# Adapted from S2_selection_rerun/scripts/s18_foldseek_663.sh, part (1) only. What changed: input pdbs_661/ (stage_661_models.py)
# instead of pdbs_663/, output prefix cluster/new661, 2 threads on cores 122-123 (the 663 run used 6); the AFDB search
# (part 2) is not repeated. The clustering parameters are those of the Methods and of the 663 run:
#   foldseek easy-cluster <pdb dir> <prefix> <tmp> -c 0.9 -e 0.01 --min-seq-id 0.3
# Binary: ${ANCPROT_FOLDSEEK:?} (Foldseek 11, commit b853a934220a12e4a1815dbc7640b88dc9f17c75).
# Usage: foldseek_cluster_661.sh [BASE_DIR] [PDB_DIR] [PREFIX]   (defaults: S3 core/foldseek_661, pdbs_661, new661)
# Writes BASE_DIR/cluster/PREFIX_{cluster.tsv,rep_seq.fasta,all_seqs.fasta}; log on stdout/stderr.
set -euo pipefail
FS=${ANCPROT_FOLDSEEK:?}
B=${1:-${ANCPROT_WORK:?}/03_selection/661/foldseek_661}
PDBS=${2:-pdbs_661}
PFX=${3:-new661}
THREADS=${THREADS:-2}
RUN="nice -n 19 ionice -c 3"
export OMP_NUM_THREADS=$THREADS
cd "$B"
echo "[$(date)] foldseek version $($RUN $FS version) | binary $FS"
echo "[$(date)] input: $(ls "$PDBS" | wc -l) files in $B/$PDBS"
CMD="$FS easy-cluster $PDBS/ cluster/$PFX tmp_cluster -c 0.9 -e 0.01 --min-seq-id 0.3 --threads $THREADS"
echo "[$(date)] command (cwd $B): $RUN $CMD"
mkdir -p cluster
if [ -f "cluster/${PFX}_cluster.tsv" ]; then echo "cluster/${PFX}_cluster.tsv exists; not rerun"; exit 1; fi
$RUN $CMD
echo "[$(date)] clusters: $(cut -f1 cluster/${PFX}_cluster.tsv | sort -u | wc -l) for $(wc -l < cluster/${PFX}_cluster.tsv) members;" \
     "singletons: $(cut -f1 cluster/${PFX}_cluster.tsv | sort | uniq -c | awk '$1==1' | wc -l)"
echo "[$(date)] done"
