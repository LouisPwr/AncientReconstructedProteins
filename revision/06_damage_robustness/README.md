# 06_damage_robustness: repeat of the ORF-level damage clustering, cluster threshold, membership probabilities

Paper items: Supplementary Section S3, "Robustness of the cluster assignment" (repeat with AdDeam 1.0.0, once with the
options used in the paper and once with all reads of at least 30 bp: 567,295 / 1,304 / 8.5%; 993,401 / 563,879 /
4,279 / 12,900 / 9.7%; 17,077 status changes; all 661 selected sequences remain authenticated); Supplementary
Table S6 (effect of the cluster threshold); the two repeat clusterings deposited in Zenodo.

Set the variables of `config.example.sh` first. The original clustering is
`$ANCPROT_RESULTS/addeam-orf-clustering/<list>.sorted_clustersMin100/`; the repeats were written to
`$ANCPROT_RESULTS/addeam-orf-clustering-rerun-original` (a: options of the paper) and
`$ANCPROT_RESULTS/addeam-orf-clustering-rerun` (b: reads >= 30 bp). The per-ORF damage comes from
`$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz`.

| Script | What it does | Inputs | Outputs | Paper item | Interpreter (as run) |
|---|---|---|---|---|---|
| `rerun_addeam.sh [JOBS]` | AdDeam 1.0.0 damage profiles (`addeam-bam2prof.py -meta`, each bam2prof command run once) and clustering (`addeam-cluster.py`) for every ORF-mapping BAM list; restartable. Settings through environment variables (see the script header). | `DIR_A` (default `$ANCPROT_RESULTS/assembly-orf-map`, one `<name>.txt` BAM list per BAM); AdDeam 1.0.0 in `ENV` (default `$ANCPROT_ADDEAM_ENV`) | `DIR_B` (default `$ANCPROT_RESULTS/addeam-orf-clustering-rerun`): `lists/`, `<name>_profiles*/`, `<name>_clusters/`, `cmds/`, `logs/`, `done/`, `VERSIONS.txt` | the two repeat clusterings | bash; AdDeam 1.0.0 (`envs/addeam_1.0.0.yml`, Python 3.13.5, scikit-learn 1.7.0) |
| `compare_addeam_runs.py` | Compares a repeat with the original clustering (or two repeats, `--old-rerun`): ORFs clustered, ORFs authenticated, status changes, undamaged share, the 661. Self-check: the original clustering read this way must reproduce the authentication of the per-ORF table. | clusterings above; per-ORF table; `--set661` | `--outdir`: `compare_per_list.tsv`, `compare_changed_orfs.tsv`, `compare_661.tsv` | Supplementary Section S3 (robustness numbers) | standard library only; the paper numbers were reproduced with `python3 -I` from `envs/anaconda_2025_12.yml` (3.13.9) |
| `threshold_check_rerun.py` | Authenticated ORFs, ORFs without own damage and the 661 kept, at cluster thresholds 0.05, 0.075, 0.10 and 0.15, for one clustering. | `--clusters`, `--suffix`, `--lists`; per-ORF table; `--set661` | stdout; `--out` (per-sequence TSV of the 661) | Supplementary Table S6 and the text on the threshold (6.2% / 4.3% at 0.10; 67 / 132 of the 661) | as above |
| `membership_check.py` | Do AdDeam's membership probabilities (assigned-cluster probability, distance to the cluster center) single out the authenticated ORFs that are undamaged on their own reads? | original clustering (default) or `--clusters`/`--suffix`; per-ORF table; `$ANCPROT_WORK/01_perorf_damage/membership_kapk.tsv.gz` | `--outdir`: `membership_check_{summary,cutoffs,clusters,checks}.tsv`, `membership_check.md`, `membership_check_orfs.tsv.gz` | no number of the paper (check requested during the revision; the answer "not clearly" left the text unchanged) | `python3 -I` from `envs/anaconda_2025_12.yml` (3.13.9; pandas, numpy, scipy) |

`--set661`: a TSV of the 661 selected sequences with the columns `run`, `assembler`, `orf_id`, `n_reads` and
`CT5_1`..`CT5_5`. In the analysis this was a preview table of a co-author (`damage_661.tsv`, not deposited); the
step-5 output `$ANCPROT_WORK/03_selection/661/set_661.tsv` has the same keys and identical values in these columns
and can be given instead.

## Commands (as in the reproduction of the paper numbers)

```
source config.sh
# (a) repeat with the options of the paper; (b) all reads >= 30 bp (the defaults of the script).
# The repeats were run by a co-author; the settings below are those recorded in the two output folders.
DIR_B=$ANCPROT_RESULTS/addeam-orf-clustering-rerun-original WRAP_ARGS= CLUSTER_ALL=1 bash rerun_addeam.sh 4
bash rerun_addeam.sh 4
S=$ANCPROT_WORK/03_selection/661/set_661.tsv; C=$ANCPROT_RESULTS
python3 -I threshold_check_rerun.py --clusters $C/addeam-orf-clustering --suffix _clustersMin100 --set661 $S
python3 -I threshold_check_rerun.py --set661 $S                                        # repeat (b)
python3 -I compare_addeam_runs.py --new $C/addeam-orf-clustering-rerun-original --set661 $S --outdir <dir>
python3 -I compare_addeam_runs.py --old-rerun $C/addeam-orf-clustering-rerun-original \
    --new $C/addeam-orf-clustering-rerun --set661 $S --outdir <dir>
python3 -I compare_addeam_runs.py --new $C/addeam-orf-clustering-rerun --set661 $S --outdir <dir>
python3 -I membership_check.py --outdir <dir>
```

The settings recorded in the two repeat folders (`done/SETTINGS`): (a) `WRAP_ARGS= | CLUSTER_ARGS=-q 1 -m 100 |
CLUSTER_ALL=1`; (b) `WRAP_ARGS=-minl 30 -minConverge 2 -stepsConverge 100 | CLUSTER_ARGS=-q 1 -m 100 | CLUSTER_ALL=0`.

## Changes for the deposit

- `rerun_addeam.sh`: `ENV` defaults to `$ANCPROT_ADDEAM_ENV`, `DIR_A`/`DIR_B` to folders below `$ANCPROT_RESULTS`. The
  BAM lists of the original run named the BAM files by an older mount point of the project storage; the script
  rewrites the prefix `OLD_ROOT` to `NEW_ROOT` in each path. These two now default to placeholders that match nothing
  (set both when the BAM paths in your lists need rewriting). The host name is no longer printed in the log.
- `compare_addeam_runs.py`, `threshold_check_rerun.py`, `membership_check.py`: the results folder and the per-ORF
  table are taken from the configuration. Logic unchanged.
