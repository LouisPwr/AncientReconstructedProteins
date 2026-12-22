#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Part (1), the clustering of the 663, is superseded by 661/foldseek_cluster_661.sh; part (2), the AlphaFold
# DB search of the 17, is used by the later steps.
# Logic unchanged.
# Session 2b: Foldseek 11 ($ANCPROT_FOLDSEEK, Foldseek 11, commit b853a934) on the new set.
# (1) re-cluster the 663 selected models with the parameters stated in the Methods (-c 0.9 -e 0.01 --min-seq-id 0.3),
#     with easy-cluster as for the original methano_merged_cluster;
# (2) search the 17 new models against the same AFDB UniProt (v4) database as the original search
#     (foldseek3.sh: easy-search, default parameters, same 18 output columns).
# The 646 other models keep their original AFDB hits (foldsearch3/<group>.tsv).
# Limits: 6 threads, pinned to 6 cores, nice -19, ionice -c 3; --split-memory-limit 100G.
set -euo pipefail
FS=${ANCPROT_FOLDSEEK:?}
B=${ANCPROT_WORK:?}/03_selection/foldseek_663
RUN="nice -n 19 ionice -c 3"
cd $B
echo "[$(date)] foldseek $($FS version)"
if [ ! -f cluster/new663_cluster.tsv ]; then
  mkdir -p cluster
  $RUN $FS easy-cluster pdbs_663/ cluster/new663 tmp_cluster -c 0.9 -e 0.01 --min-seq-id 0.3 --threads 6
fi
echo "[$(date)] clusters: $(cut -f1 cluster/new663_cluster.tsv | sort -u | wc -l) for $(wc -l < cluster/new663_cluster.tsv) members"
if [ ! -f search/new17_afdb.tsv ]; then
  mkdir -p search
  $RUN $FS easy-search pdbs_17/ ${ANCPROT_AFDB:?} search/new17_afdb.tsv tmp_search \
    --format-output query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qcov,tcov,alntmscore,qtmscore,ttmscore,prob \
    --threads 6 --split-memory-limit 100G
fi
echo "[$(date)] AFDB search: $(wc -l < search/new17_afdb.tsv) hits for $(cut -f1 search/new17_afdb.tsv | sort -u | wc -l) of 17 queries"
