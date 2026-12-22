#!/bin/bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# LOGIC CHANGE: step 4 is the tool-based 04_kegg_completeness_tool_661.py instead of 04_kegg_completeness_661.py.
# f3_661: full run of steps 1-9 (Fig. 3, Table 3, KEGG completeness, sensitivity subset, manuscript Fig. 3) for the
# 661-sequence set. Copied from S2_selection_rerun/f3_663/scripts/run_all.sh (session 2) on 2026-12-20. What changed:
# script names (_661), cores 122,123 (2 threads), steps 08 and 09 added to the loop, figures/ created, and the cd goes
# to the folder of this script. The eggNOG annotation of the 17 exists, so every output is final (no suffix).
# Regression check (outputs to a check folder, not here): F3_SET=663 F3_OUT=<dir> bash run_all.sh
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"
PY=python3
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
OUTD=${F3_OUT:-${ANCPROT_WORK:?}/05_structure_function/f3_661}
mkdir -p "$OUTD/logs" "$OUTD/figures"
export MPLCONFIGDIR=$OUTD/logs/.mplconfig; mkdir -p "$MPLCONFIGDIR"
RUN="nice -n 19 ionice -c 3 $PY -I"
for s in 01_build_tables_661.py 02_stats_fig3AB_661.py 03_ko_lists_661.py 04_kegg_completeness_tool_661.py \
         05_supp_table_fig3C_661.py 06_table3_661.py 07_plot_fig3_661.py 08_sensitivity_subset_661.py \
         09_fig3_manuscript.py; do
    echo "== $s"; $RUN $s > /dev/null
done
grep -h "CHECK FAIL" "$OUTD"/logs/*.log && { echo "SOME CHECKS FAILED"; exit 1; } || echo "all checks passed"
