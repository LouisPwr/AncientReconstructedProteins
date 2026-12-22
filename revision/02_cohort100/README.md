# 02_cohort100: taxonomy of the best hits of the 100% identity cohort

Clustered ORFs (>= 100 mapped reads, in the k = 3 cluster reports) whose best nr hit (first MMseqs2 row) is identical
to a database sequence, split by authentication:

- P100: authenticated in their own assembler configuration, best-hit identity >= 0.9995 (24,543 ORFs)
- F100: not authenticated, best-hit identity >= 0.9995 (13,598)
- Pbase: random 20,000 authenticated ORFs with best-hit identity < 0.99 (`random.Random(1)`)

Paper items: main text, paragraph on ORFs whose best hit is identical to a database sequence (plants 41.9%, PFL68
39.9%, bacteria 99.7%); Supplementary Section S3, "The 100% identity cohort"; the cohort tables in Zenodo.

Set the variables of `config.example.sh` first. `OUT` = output folder (the tables), `SCRATCH` = scratch folder for
the nr lookups (for example `$ANCPROT_WORK/02_cohort100` and `$ANCPROT_TMP/a1b`). Input: the per-ORF table of
`01_perorf_damage` (`$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz`).

| Script | What it does | Inputs | Outputs | Interpreter (as run) |
|---|---|---|---|---|
| `01_select_groups.py OUT SCRATCH` | Defines the three groups. | `$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz` | `OUT/orf_groups.tsv.gz`, `SCRATCH/accessions.txt` | `/usr/bin/python3 -I`, Python 3.12.3 (`envs/py312_system.yml`); standard library only |
| `02_nr_lookup.sh SCRATCH` | Accession -> nr ID, header offset (`nr_h.index`) and taxon (`nr_mapping`) of the nr release used for the search; same method as `04_filter_provenance/03_nr_lookup.sh`. | `SCRATCH/accessions.txt`; `$ANCPROT_NR_DB/{nr.lookup,nr_h.index,nr_mapping}` | `SCRATCH/nr_lookup_hits.tsv`, `nr_acc2id.tsv`, `nr_ids.txt`, `nr_h_index_hits.tsv`, `nr_mapping_hits.tsv` | bash, grep, mawk |
| `03_annotate_summarize.py OUT SCRATCH` | Taxon of each best hit (protein-to-taxon mapping, else the organism name in the header through `names.dmp`, else the domain from "archaeon"/"bacterium"); organelle proteins; summary tables. | `OUT/orf_groups.tsv.gz`, the `SCRATCH` files of step 2, `$ANCPROT_NR_DB/nr_h`, `$ANCPROT_NR_TAXDUMP/{names,nodes,merged,delnodes}.dmp` | `OUT/accession_annotation.tsv`, `group_by_domain.tsv`, `group_by_kingdom.tsv`, `group_by_phylum_class.tsv`, `top_genera.tsv`, `organelle_fraction.tsv`, `group_qcov_len.tsv`, `top_targets.tsv` | `/usr/bin/python3 -I`, Python 3.12.3 (`envs/py312_system.yml`); standard library only |
| `04_block_wgs.py OUT SCRATCH` | WGS project of the MCJ763xxxx-MCJ764xxxx accessions (Polar Fox Lagoon submission, PRJNA821074) from their GenPept records (NCBI E-utilities `efetch`, network access); PFL68 = WGS project JALHVE. | `OUT/orf_groups.tsv.gz` | `OUT/block_accession_wgs.tsv`, `SCRATCH/gp_*.txt` | not recorded; needs pandas (`envs/py312_system.yml` or `envs/anaconda_2025_12.yml`) |
| `05_subgroup_damage.py OUT orf_table_kapk.tsv.gz` | Per-ORF C->T at 5' position 1 by group and subgroup (plants, PFL68, other Archaea, Bacteria, other) and organelle fraction of plant hits. | `OUT/orf_groups.tsv.gz`, `OUT/accession_annotation.tsv`, `OUT/block_accession_wgs.tsv`, the per-ORF table | `OUT/subgroup_damage.tsv` (also printed) | not recorded; needs pandas |
| `06_group_pfl68_plant_bacteria.py OUT` | Per group: best hits from PFL68, plants, Bacteria and other Archaea, with percentages and the number of distinct PFL68 proteins (categories as in step 5). Written for the deposit (see below). | `OUT/orf_groups.tsv.gz`, `OUT/accession_annotation.tsv`, `OUT/block_accession_wgs.tsv` | `OUT/group_PFL68_plant_bacteria.tsv` (also printed) | written for the deposit; `python3 -I`, standard library only (tested with Python 3.12.3 and 3.13.9) |
| `check_42_numbers.py OUTDIR` | Numbers of Supplementary Section S3 that no other table holds: the five BAM files with most undamaged authenticated ORFs and their share of the 1,518 undamaged cohort ORFs with a bacterial best hit (1,341, 88.3%); read support and query coverage of the cohort (median 241 reads, coverage 0.99); best-hit coverage >= 90% (78.5%); 110,180 distinct identifiers without a hit. | `$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz`, `OUT/orf_groups.tsv.gz`, `OUT/accession_annotation.tsv` | `OUTDIR/check_42_numbers.log`, `top5_bam_files_undamaged.tsv`, `undamaged_bacterial_P100_by_bam.tsv`, `cohort_reads_qcov.tsv` | recorded as `python3 -I` (path not recorded); all four outputs are reproduced byte for byte with Python 3.12.3 (`envs/py312_system.yml`) and 3.13.9 (`envs/anaconda_2025_12.yml`). With Python 3.8.8 `-I` (scipy 1.6.2) the two Mann-Whitney lines of the log (not used in the paper) and the order of tied rows in `undamaged_bacterial_P100_by_bam.tsv` differ |

The table `group_PFL68_plant_bacteria.tsv` of the Zenodo deposit was made by hand in the analysis;
`06_group_pfl68_plant_bacteria.py` was written for the deposit and reproduces it byte for byte from the outputs of
steps 1, 3 and 4.

## Order

```
source config.sh
OUT=$ANCPROT_WORK/02_cohort100; S=$ANCPROT_TMP/a1b; mkdir -p "$OUT" "$S"
python3 -I 01_select_groups.py "$OUT" "$S"
bash 02_nr_lookup.sh "$S"
python3 -I 03_annotate_summarize.py "$OUT" "$S"
python3 -I 04_block_wgs.py "$OUT" "$S"
python3 -I 05_subgroup_damage.py "$OUT" "$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz"
python3 -I 06_group_pfl68_plant_bacteria.py "$OUT"
python3 -I check_42_numbers.py "$OUT/check_42"   # Python 3.12 or later (envs/py312_system.yml), see the table
```

## Changes for the deposit

Paths and interpreter lines only (see the header of each script); `check_42_numbers.py` (from the check of the Results text in the revision) reads its inputs from the work folders of `01_perorf_damage` and of this folder. `06_group_pfl68_plant_bacteria.py` is new. In `03_annotate_summarize.py` the taxonomy dump,
which in the original run was read from the download folder inside the nr database directory, is now
`$ANCPROT_NR_TAXDUMP`.
