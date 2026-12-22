#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Logic unchanged.
# Session 2b: MSA search and structure prediction for the 17 unmodeled sequences of the new set, with the settings of
# the original run (fold_sbatch.sh, confirmed by Louis Kraft; config.json of the existing models): localcolabfold
# ColabFold 1.5.5 environment of the original run, local ColabFold DB (UniRef30 2302 + environmental DB 2021-08,
# defaults of colabfold_search), alphafold2_ptm, no templates, --num-seeds 2 --num-models 5 --num-recycle 3.
# Changes: 6 CPU threads (pinned to 6 cores), nice -19, one GPU; the MSA search uses the environment's mmseqs
# (17.b804f), while the original MSAs were most probably made with a self-compiled MMseqs2 15-6f452 (not logged; the
# slurm job msa_arrray.sh failed). Both give byte-identical a3m files for 8 re-searched originals
# (colabfold_provenance/README.md, note added 2026-12-12; the code below is unchanged).
# Input from s16a_colabfold_input.py. Output: colabfold_17/msaOut/ and colabfold_17/MODEL_OUT/<group>/<orf_id>/.
set -euo pipefail
E=${ANCPROT_COLABFOLD_ENV:?}
B=${ANCPROT_WORK:?}/03_selection/colabfold_17
GPU=${GPU:-0}
export PATH=$E/bin:$PATH OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 MKL_NUM_THREADS=6 CUDA_VISIBLE_DEVICES=$GPU
RUN="nice -n 19 ionice -c 3"
echo "[$(date)] colabfold_search start"
if [ ! -f $B/msaOut/.search_done ]; then
  $RUN $E/bin/colabfold_search --threads 6 --mmseqs $E/bin/mmseqs $B/inputSeqs/unmodelled_17.faa ${ANCPROT_COLABFOLD_DB:?}/ $B/msaOut
  touch $B/msaOut/.search_done
fi
echo "[$(date)] colabfold_search done: $(ls $B/msaOut/*.a3m | wc -l) a3m files"
tail -n +2 $B/inputSeqs/groups.tsv | while IFS=$'\t' read -r orf grp; do
  out=$B/MODEL_OUT/$grp/$orf
  if [ -f $out/$orf.done.txt ]; then echo "[$(date)] $orf already done"; continue; fi
  mkdir -p $out
  echo "[$(date)] fold $grp/$orf"
  $RUN $E/bin/colabfold_batch $B/msaOut/$orf.a3m $out --num-seeds 2 --num-models 5 --num-recycle 3
done
echo "[$(date)] all done: $(ls $B/MODEL_OUT/*/*/*.done.txt | wc -l) of 17 folded"
