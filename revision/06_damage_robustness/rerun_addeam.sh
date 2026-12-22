#!/usr/bin/env bash
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# ENV defaults to $ANCPROT_ADDEAM_ENV (AdDeam 1.0.0 conda environment). OLD_ROOT/NEW_ROOT (rewrite of moved
# BAM paths in the lists) default to placeholders that match nothing; the original run mapped the old
# mount point of the project storage to the new one. The host name is no longer printed.
# Logic unchanged.
# rerun_addeam.sh - AdDeam damage profiles (bam2prof -meta) and clustering for every
# ORF-map BAM list, with the AdDeam install in the conda env ENV.
#
# For each <name>.txt in DIR_A (one BAM path per line) it writes
#   DIR_B/lists/<name>.txt   the list with OLD_ROOT replaced by NEW_ROOT in each BAM path
#                            (the original list in DIR_A is not changed)
#   DIR_B/<name>_profiles/   one 5p and one 3p profile per converged ORF (*.prof);
#                            with the default (-minl 30, 2 / 100): ORFs with >= 100 reads
#                            used by bam2prof
#   DIR_B/<name>_profiles_notConverged/   the same for the other ORFs (< 100 used reads)
#   DIR_B/<name>_profiles_all/   links to both, the clustering input only when CLUSTER_ALL=1
#   DIR_B/<name>_clusters/   addeam-cluster.py output (GMM/k3/cluster_report_k3.tsv, ...)
#   DIR_B/cmds/<name>.sh     the bam2prof commands, as addeam-bam2prof.py writes them
#   DIR_B/logs/<name>.log    everything the tools printed
#   DIR_B/done/<name>.*      written only when a step has finished
#   DIR_B/VERSIONS.txt       tool versions, appended at every start
#
# The bam2prof commands come from addeam-bam2prof.py itself (its -hpc dry run), so
# they carry exactly the arguments the installed AdDeam uses. Each command is then
# run once. (Run normally, the wrapper runs every bam2prof command twice and ignores
# its exit status.)
#
# A step without its done marker is redone from scratch, so an interrupted run can
# simply be started again. The settings are stored in DIR_B/done/SETTINGS; a restart
# with other settings in the same DIR_B stops (use a new DIR_B, or delete DIR_B/done).
#
# Usage (in tmux or screen; no need to activate the env):
#   bash rerun_addeam.sh [JOBS]      JOBS = how many lists run at the same time (default 4)
#   DIR_A=/path/to/test_lists DIR_B=/path/to/test_out bash rerun_addeam.sh 2

set -uo pipefail
shopt -s nullglob

ENV=${ENV:-${ANCPROT_ADDEAM_ENV:?}}
DIR_A=${DIR_A:-${ANCPROT_RESULTS:?}/assembly-orf-map}
DIR_B=${DIR_B:-${ANCPROT_RESULTS:?}/addeam-orf-clustering-rerun}
# The storage moved: BAM paths in the lists that start with OLD_ROOT are read from NEW_ROOT.
OLD_ROOT=${OLD_ROOT:-/path/to/old/storage/}
NEW_ROOT=${NEW_ROOT:-/path/to/new/storage/}
JOBS=${1:-4}

PY=$ENV/bin/python
WRAP=$ENV/bin/addeam-bam2prof.py
CLUSTER=$ENV/bin/addeam-cluster.py
# -m 100: cluster only ORFs with >= 100 mapped reads (the _n<count> in the file name);
# -q 1: fewer plots. Same as the original run.
CLUSTER_ARGS=(-q 1 -m 100)
# Options for addeam-bam2prof.py.
# -minl 30: bam2prof uses reads of >= 30 bp. All reads are >= 30 bp (vsearch --minseqlength 30
# before assembly and mapping); AdDeam's default -minl 35 would drop the 30-34 bp reads.
# bam2prof -meta checks every -stepsConverge used reads
# whether the C>T / G>A ratios of the first and last 5 positions moved by less than
# -minConverge since the last check (the first check compares with 0). Ratios are <= 1,
# so with 2 / 100 the first check, at 100 used reads, always passes: <name>_profiles gets
# exactly the ORFs with >= 100 reads that bam2prof used (mapped, not QC-failed, >= -minl bp,
# not paired),
# <name>_profiles_notConverged the rest. Both hold profiles from all reads of the ORF.
# Set WRAP_ARGS="" for the AdDeam defaults (-minl 35 -minConverge 0.01 -stepsConverge 500),
# i.e. the original setup.
WRAP_ARGS=${WRAP_ARGS--minl 30 -minConverge 2 -stepsConverge 100}
# 0 = cluster <name>_profiles only (default; with 2 / 100: >= 100 used reads).
# 1 = cluster both folders together (no convergence split, like the original run).
CLUSTER_ALL=${CLUSTER_ALL:-0}

# Each job uses one core; keep numpy/BLAS from starting extra threads.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# Plots go to files only. With ssh -X, matplotlib otherwise draws via the X connection,
# and every list that is plotting when that connection closes crashes (XIO fatal IO error).
unset DISPLAY
export MPLBACKEND=Agg
# The env's bin first, so the wrapper and its bam2prof come from the env.
export PATH=$ENV/bin:$PATH

# ---- checks before anything runs -------------------------------------------
[[ $JOBS =~ ^[1-9][0-9]*$ ]] || { echo "JOBS must be a positive number, got '$JOBS'"; exit 1; }
for f in "$PY" "$WRAP" "$CLUSTER"; do
    [ -f "$f" ] || { echo "Not found: $f"; exit 1; }
done
"$PY" -c "import numpy, pandas, sklearn, scipy, matplotlib, PyPDF2" \
    || { echo "The env lacks a package addeam-cluster.py needs"; exit 1; }
orig_lists=("$DIR_A"/*.txt)
[ ${#orig_lists[@]} -gt 0 ] || { echo "No .txt files in $DIR_A"; exit 1; }

mkdir -p "$DIR_B/lists" "$DIR_B/logs" "$DIR_B/done" "$DIR_B/cmds"

# Done markers are only valid for the settings they were made with.
settings="WRAP_ARGS=$WRAP_ARGS | CLUSTER_ARGS=${CLUSTER_ARGS[*]} | CLUSTER_ALL=$CLUSTER_ALL"
if [ -f "$DIR_B/done/SETTINGS" ]; then
    if [ "$(cat "$DIR_B/done/SETTINGS")" != "$settings" ]; then
        echo "$DIR_B was run with other settings:"
        echo "  before: $(cat "$DIR_B/done/SETTINGS")"
        echo "  now:    $settings"
        echo "Use a new DIR_B, or delete $DIR_B/done to redo every list."
        exit 1
    fi
elif compgen -G "$DIR_B/done/*.profiles" > /dev/null; then
    echo "$DIR_B/done has markers from a run before settings were recorded."
    echo "Use a new DIR_B, or delete $DIR_B/done to redo every list."
    exit 1
else
    echo "$settings" > "$DIR_B/done/SETTINGS"
fi

# Copy each list to DIR_B/lists with the new storage root, and check every BAM exists.
lists=(); missing=0; n_moved=0
for orig in "${orig_lists[@]}"; do
    list=$DIR_B/lists/$(basename "$orig")
    : > "$list"
    while IFS= read -r bam || [ -n "$bam" ]; do
        bam=${bam%$'\r'}
        [ -z "$bam" ] && continue
        if [[ $bam == "$OLD_ROOT"* ]]; then bam=$NEW_ROOT${bam#"$OLD_ROOT"}; n_moved=$((n_moved + 1)); fi
        echo "$bam" >> "$list"
        [ -f "$bam" ] || { echo "Missing BAM in $(basename "$orig"): $bam"; missing=1; }
    done < "$orig"
    lists+=("$list")
done
[ $missing -eq 0 ] || exit 1
echo "$n_moved BAM paths changed from $OLD_ROOT to $NEW_ROOT"

# The bam2prof command the wrapper builds, shown for the first list (dry run only).
probe=$(mktemp)
"$PY" "$WRAP" -meta $WRAP_ARGS -o "$DIR_B/probe_not_used" -hpc "$probe" "${lists[0]}" > /dev/null 2>&1
first_cmd=$(head -1 "$probe"); rm -f "$probe"
[ -n "$first_cmd" ] || { echo "addeam-bam2prof.py -hpc wrote no command; check the wrapper by hand"; exit 1; }

{
    echo "==== start $(date -Is), $JOBS jobs"
    echo "env:      $ENV"
    echo "packages: $(ls "$ENV/conda-meta" | grep -E '^(addeam|bam2prof|python|numpy|pandas|scikit-learn|scipy|matplotlib|pypdf2)-[0-9]' \
                       | sed 's/\.json$//' | tr '\n' ' ')"
    echo "bam2prof command (first list): $first_cmd"
    echo "settings: $settings"
} >> "$DIR_B/VERSIONS.txt"
tail -5 "$DIR_B/VERSIONS.txt"
echo "${#lists[@]} lists, $JOBS at a time"

# ---- one list: profiles, then clustering -------------------------------------
run_one() {
    local list=$1 base prof clus log cmds cmd rc
    base=$(basename "$list" .txt)
    prof=$DIR_B/${base}_profiles
    clus=$DIR_B/${base}_clusters
    log=$DIR_B/logs/$base.log
    cmds=$DIR_B/cmds/$base.sh

    # Lists whose BAMs are all 0 bytes (placeholders touched by the pipeline): nothing to do.
    if [ -e "$DIR_B/done/$base.empty" ]; then echo "EMPTY $base"; return 0; fi
    local bam nonempty=0
    while IFS= read -r bam || [ -n "$bam" ]; do
        [ -n "$bam" ] && [ -s "$bam" ] && nonempty=1
    done < "$list"
    if [ $nonempty -eq 0 ]; then
        touch "$DIR_B/done/$base.empty"
        echo "EMPTY $base (all BAMs are 0 bytes)"
        return 0
    fi

    if [ ! -e "$DIR_B/done/$base.profiles" ]; then
        rm -rf "$prof" "${prof}_notConverged" "${prof}_all" "$clus" "$cmds" "$DIR_B/done/$base.clusters"*
        mkdir -p "$prof"
        : > "$log"
        "$PY" "$WRAP" -meta $WRAP_ARGS -o "$prof" -hpc "$cmds" "$list" >> "$log" 2>&1
        [ -s "$cmds" ] || { echo "FAIL profiles  $base (wrapper wrote no command, see $log)"; return 1; }
        while IFS= read -r cmd; do
            [ -z "$cmd" ] && continue
            echo "+ $cmd" >> "$log"
            bash -c "$cmd" >> "$log" 2>&1
            rc=$?
            [ $rc -eq 0 ] || { echo "FAIL profiles  $base (bam2prof exit $rc, see $log)"; return 1; }
        done < "$cmds"
        # bam2prof -meta writes converged ORFs to $prof and the rest to ${prof}_notConverged
        compgen -G "$prof/*.prof" > /dev/null || compgen -G "${prof}_notConverged/*.prof" > /dev/null \
            || { echo "FAIL profiles  $base (no .prof written, see $log)"; return 1; }
        touch "$DIR_B/done/$base.profiles"
    fi

    if [ ! -e "$DIR_B/done/$base.clusters" ] && [ ! -e "$DIR_B/done/$base.clusters_toofew" ]; then
        rm -rf "$clus" "${prof}_all"
        echo "  $(ls "$prof" | grep -c '_5p.prof$') converged + $(ls "${prof}_notConverged" 2>/dev/null | grep -c '_5p.prof$') not converged ORFs" >> "$log"
        in=$prof
        if [ "$CLUSTER_ALL" = 1 ]; then
            # links to the profiles of both folders, in one folder for addeam-cluster.py
            in=${prof}_all
            mkdir -p "$in"
            for f in "$prof"/*.prof "${prof}_notConverged"/*.prof; do
                ln -s "$f" "$in/" || { echo "FAIL clusters  $base (could not link $f)"; return 1; }
            done
        fi
        if ! compgen -G "$in/*.prof" > /dev/null; then
            touch "$DIR_B/done/$base.clusters_toofew"
            echo "FEW  $base (no ORF left to cluster, see $log)"
            return 0
        fi
        echo "+ addeam-cluster.py -i $in -o $clus ${CLUSTER_ARGS[*]}" >> "$log"
        "$PY" "$CLUSTER" -i "$in" -o "$clus" "${CLUSTER_ARGS[@]}" >> "$log" 2>&1
        rc=$?
        if [ $rc -ne 0 ]; then
            # Fewer ORFs left than clusters: it fails the same way every time.
            if grep -q "n_samples >= n_components" "$log"; then
                touch "$DIR_B/done/$base.clusters_toofew"
                echo "FEW  $base (too few ORFs to cluster for k=2..4, see $log)"
                return 0
            fi
            echo "FAIL clusters  $base (exit $rc, see $log)"; return 1
        fi
        touch "$DIR_B/done/$base.clusters"
    fi
    if [ -e "$DIR_B/done/$base.clusters_toofew" ]; then echo "FEW  $base"; else echo "OK   $base"; fi
}

# ---- run JOBS lists at a time -------------------------------------------------
# Ctrl-C (or kill) stops the running lists too, not only this script.
trap 'echo "Stopping all lists ..."; trap - INT TERM; kill 0' INT TERM
for list in "${lists[@]}"; do
    while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done
    run_one "$list" &
done
wait

n_ok=0; n_few=0; n_empty=0
for list in "${lists[@]}"; do
    base=$(basename "$list" .txt)
    [ -e "$DIR_B/done/$base.clusters" ] && n_ok=$((n_ok + 1))
    [ -e "$DIR_B/done/$base.clusters_toofew" ] && n_few=$((n_few + 1))
    [ -e "$DIR_B/done/$base.empty" ] && n_empty=$((n_empty + 1))
done
n_fail=$(( ${#lists[@]} - n_ok - n_few - n_empty ))
echo "Done: ${#lists[@]} lists: $n_ok clustered, $n_few too few ORFs, $n_empty empty BAMs, $n_fail failed. Results in $DIR_B"
[ $n_fail -eq 0 ] || echo "Start the script again to retry the failed lists (see FAIL lines above)."
