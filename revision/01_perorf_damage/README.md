# 01_perorf_damage: damage of individual ORFs, joined with cluster assignment and best nr hit

The per-ORF damage table (`orf_table_kapk.tsv.gz`, deposited in Zenodo) and the numbers and draft figures derived
from it. Every clustered ORF gets its own C->T / G->A profile over 25 positions from its own reads (`bam2prof`, the
binary AdDeam uses), joined with its AdDeam cluster (k = 3) and with its best hit in NCBI nr (first row of the raw
MMseqs2 output).

Set the variables of `config.example.sh` first. Work folder: `$ANCPROT_WORK/01_perorf_damage` (`OUT` below); scratch:
`$ANCPROT_TMP/a1`. First-version tables are read from `$ANCPROT_FIRST_VERSION/recon_damage/`.

| Script | What it does | Inputs | Outputs | Paper item | Interpreter (as run) |
|---|---|---|---|---|---|
| `build_membership.py` | Step 1: one row per ORF of the 115 non-empty KapK ORF-mapping BAM files, with its cluster (k = 3 cluster reports), cluster pass/fail and read count; consistency checks. | `$ANCPROT_PROJECT/data/results/` (`addeam-orf-clustering/` cluster reports, `other-evals/ancientness/ancient_orfs_min100.tsv`), `$ANCPROT_FIRST_VERSION/recon_damage/` (`kapk_orf_idxstats.tsv.gz`, `folded_2004_ids.tsv`, `folded_2004_id_collision.tsv`) | `OUT/membership_kapk.tsv.gz`, `OUT/cluster_stored_k3.tsv`, `OUT/logs/step1_checks.txt` | per-ORF table (Zenodo); Supplementary Section S3 | `python3 -I` = Python 3.8.8 (pandas 1.2.4, numpy 1.20.1) |
| `run_b2p_one.sh` | Step 2: `bam2prof -minl 35 -length 25 -minAligned 10000000 -q 1 -meta` on one BAM (the options of `addeam-bam2prof.py` except `-length 25`); calls `collapse_b2p.py`. | `<bam_base>`; `$ANCPROT_PROJECT/data/results/assembly-orf-map/<bam_base>.sorted.bam`; `$ANCPROT_ADDEAM/src/bam2prof` | `$ANCPROT_TMP/a1/prof25/<bam_base>.prof25.tsv.gz`, `OUT/logs/b2p/` | per-ORF profiles (Figure 2, Supplementary Figure S1) | bash |
| `collapse_b2p.py` | Collapses the two tiny `.prof` files per ORF written by `bam2prof -meta` into one long gzipped TSV. | bam2prof output folder | `<bam_base>.prof25.tsv.gz` | as above | `python3 -I` = Python 3.8.8, standard library |
| `run_nr_stream.sh`, `nr_tophit.awk` | Step 3: streams the raw MMseqs2 nr TSV of each BAM through `nr_tophit.awk` (query-centric best hit = first row per query, plus counts). | list of bam_base names; `$ANCPROT_PROJECT/data/results/assembly-prokka-mmseqs-nr/*.tsv` | `$ANCPROT_TMP/a1/nrtop/<bam_base>.nrtop.tsv`, `OUT/logs/nr_stream_stats.tsv` | best-hit columns of the per-ORF table (Figure 2B, 2C) | bash, mawk |
| `build_orf_table.py` | Step 4: joins membership, 25-position profiles and best hits; checks positions 1-5 against the March 2025 profiles; 25-position cluster curves. | `OUT/membership_kapk.tsv.gz`, `OUT/cluster_stored_k3.tsv`, `OUT/bam_bases_115_by_mapped.tsv`, `OUT/logs/nr_stream_stats.tsv`, profile and nr folders (arguments 1 and 2; default the scratch folders `prof25/` and `nrtop/`), stored 5-position profiles in `$ANCPROT_PROJECT/data/results/addeam-orf-clustering/`, first-version Figure 2B table `$ANCPROT_PROJECT/data/results/assembly-prokka-mmseqs-nr/merged/groupedAncientOnly/besthits/KapK_merged_besthits.tsv`, `$ANCPROT_FIRST_VERSION/recon_damage/fig2b_besthits_id_collision.tsv` | `OUT/orf_table_kapk.tsv.gz`, `OUT/cluster_profiles_25pos.tsv`, `OUT/checks/prof25_vs_march_sample.tsv`, `OUT/logs/step4_checks.txt` | per-ORF table (Zenodo); Figure 2A (cluster curves) | `python3 -I` = Python 3.8.8 |
| `check_pos1to5_large.py` | Positions 1-5 of the 25-position profiles vs the stored 5-position profiles on 20,000 random ORFs with >= 100 reads (seed 1) plus all ORFs of one BAM. | `OUT/membership_kapk.tsv.gz`, `OUT/profiles25/<bam_base>.prof25.tsv.gz` (the step-2 files, archived from the scratch folder), stored profiles in `$ANCPROT_RESULTS/addeam-orf-clustering/` | `OUT/checks/prof25_vs_march_large_sample.tsv` (summary on stdout, saved as `OUT/logs/check_pos1to5_large.log`) | Supplementary Section S3 ("in a sample of 20,061 ORFs, 17 differed") | `python3 -I` = Python 3.8.8 |
| `test_len5_vs_len25.sh` | For ORFs whose positions 1-5 differ: reruns `bam2prof` with `-length 5` and `-length 25` on that ORF to see whether the BAM or the option causes the difference. | TSV `bam_base orf_id n`; BAMs and stored profiles below `$ANCPROT_PROJECT/data/results/` | stdout (saved as `OUT/logs/step2_length_test.txt`) | Supplementary Section S3 (explanation of the 17 differences) | bash |
| `summarize.py` | Step 5: summaries of per-ORF damage, read support, nr identity and coverage (pass vs fail, identity bins, 100% identity cohorts, per-cluster heterogeneity). | `OUT/orf_table_kapk.tsv.gz`, `OUT/cluster_profiles_25pos.tsv` | `OUT/summary_tables/*.tsv`, `OUT/summary_tables/summary_autogen.md`, `OUT/logs/step5_checks.txt` | Supplementary Section S3 (medians, fractions, 47,684 undamaged authenticated ORFs (8.4%), per-ORF criterion 94.2% / 39,087 / 18,682, 100% identity cohort) | `python3 -I` = Python 3.8.8 (scipy 1.6.2) |
| `extra_numbers.py` | Further numbers quoted in the summary (per-ORF rule vs authentication, gray zone, accession classes of the 100% cohorts). | `OUT/orf_table_kapk.tsv.gz` | `OUT/summary_tables/extra_numbers.tsv` | Supplementary Section S3 | `python3 -I` = Python 3.8.8 |
| `figures.py` | Step 6: draft figures and the data behind them (per-position violins and cluster curves, identity vs damage, damage by identity bin). The data files of the cluster curves are read by `figures/make_figure2.py`. | `OUT/orf_table_kapk.tsv.gz`, `OUT/cluster_profiles_25pos.tsv` | `$ANCPROT_WORK/figures/drafts/<stem>.{png,pdf}` and `<stem>_data*.tsv` | input of Figure 2A and Supplementary Figure S2 (drafts) | `python3 -I` = Python 3.8.8 (matplotlib 3.3.4) |

"Python 3.8.8" is the `python3` on the `PATH` of the analysis account when these commands ran (Anaconda 2021.05
base installation, started with `-I`: pandas 1.2.4, numpy 1.20.1, scipy 1.6.2, matplotlib 3.3.4): `envs/py38_anaconda2021_05.yml`.

## Order (as run; 1 thread per Python process)

```
source config.sh
D=<this folder>; OUT=$ANCPROT_WORK/01_perorf_damage
# 0. BAM list: the 115 non-empty KapK ORF-mapping BAMs ordered by mapped reads -> $OUT/bam_bases_115_by_mapped.tsv
# 1. membership and checks
python3 -I $D/build_membership.py
# 2. bam2prof -length 25 on the 115 BAMs (up to 3 + 1 runners; the lock folders let them share the list)
cut -f1 $OUT/bam_bases_115_by_mapped.tsv | xargs -P 3 -I{} bash $D/run_b2p_one.sh {}
# 3. best nr hit per ORF, two streams over size-balanced lists of bam_base names
bash $D/run_nr_stream.sh $OUT/logs/nr_list_A.txt
bash $D/run_nr_stream.sh $OUT/logs/nr_list_B.txt
# 4. join, checks
python3 -I $D/build_orf_table.py            # or: build_orf_table.py <profile dir> <nrtop dir>
#    (the per-BAM files were then moved from the scratch folder to $OUT/profiles25/ and $OUT/nr_tophits/, gzipped)
python3 -I $D/check_pos1to5_large.py
bash $D/test_len5_vs_len25.sh <tsv: bam_base orf_id n>
# 5. summaries
python3 -I $D/summarize.py
python3 -I $D/extra_numbers.py
# 6. draft figures
python3 -I $D/figures.py
```

Ties: the lines "5 most frequent top targets" of `extra_numbers.tsv` list targets with equal counts in an order that
depends on the string hash seed of the Python process, so it can change from run to run (the counts do not).

## Changes for the deposit

Paths and interpreter lines (see the header of each script).
