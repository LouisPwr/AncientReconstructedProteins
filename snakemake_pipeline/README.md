# snakemake_pipeline/: assembly, nr search and read mapping (Snakemake 7.32.4)

This is the part of the original Snakemake pipeline that the paper uses: read merging and
preparation, assembly with MEGAHIT and CarpeDeam, the contig-level nr search, mapping of the reads
to the contigs, ORF prediction with Prodigal and the nr search of the ORFs, and mapping of the reads
to the ORFs. The rules for read extension, digital normalization, metaDMG, QUAST and the other
evaluations of the original pipeline are not included.

## How this folder was put together

- `Snakefile`: the Snakefile of the first public version of this repository, plus two `include`
  lines taken from the Snakefile of the original run: the ORF-mapping rules
  (`assembly-orf-mapping-*.smk`). The public `rule all` already requested the ORF-mapping BAM files,
  but the rules that make them were not included.
- `rules/`: 16 rule files.
  - 10 are unchanged and identical in the public repository and the original pipeline:
    `merge-reads`, `stats-initial`, `read-rename`, `reads-sana`, `assembly-input-1`,
    `assembly-input-2`, `assembly-megahit`, `assembly-carpedeam` and the two
    `assembly-contig-map-*` rules (without one commented-out line).
  - `assembly-mmseqs-*.smk`: the public files. The absolute path of the list of contigs that passed
    the contig-level damage screen is now `{rdir}/ancient_headers_all.csv`.
  - `assembly-prokka-mmseqs-*.smk`: the nr version, taken from the git history of the original
    pipeline (commit of 1 March 2025). The nr search of the ORFs ran with it between 28 February and
    3 March 2025. The absolute path of Prodigal is now `{config[prodigal_bin]}`.
  - `assembly-orf-mapping-*.smk`: from the original pipeline. These were not in the public
    repository.
- `config/config.example.yaml` and `config/cluster.example.yaml`: the configuration of the original
  run, reduced to the keys of these rules. Tool paths are now command names (versions in comments),
  and data paths are now `${ANCPROT_...}` placeholders. `db_name` is `nr`.
- There is no `envs/` folder: none of these rules uses a conda environment. The tools must be on
  `PATH` or set in the config (see Versions).

No rule was otherwise changed: commands, options, thread counts and wildcards are as in the run.

## Order of the steps

Some steps read the output of an earlier step through `params`, not `input`, so Snakemake does not
know about these dependencies. The steps depend on each other in this order:

1. Reads to contigs and contig mapping: `merge_reads`, `initial_stats`, `rename_reads`,
   `sanitize_and_pair_reads`, `assm_input_1`, `assm_input_2`, `assembly_megahit`,
   `assembly_carpedeam`, `contig_mapping_*`.
2. Contig-level damage screen outside Snakemake (`../workflow/authentication/addeamParallel.sh`).
   Its result is the list `$ANCPROT_RESULTS/ancient_headers_all.csv` of contigs that passed. How the lists
   of BAM paths for this step were written, and which script made the list of contigs from the cluster
   reports, was not recorded.
3. `assembly_mmseqs_evaluation_*`: extracts these contigs (`*.ancient.fasta`) and searches them
   against nr.
4. `assembly_prokka_mmseqs_evaluation_*`: Prodigal (`-c`) on the `*.ancient.fasta` of step 3, then
   an MMseqs2 search of the predicted proteins against nr.
5. `orf_mapping_*`: maps the reads to the ORF nucleotide sequences of step 4 (`bwa aln`), the input
   of the ORF-level damage clustering (`../workflow/authentication/addeam.sh`).

## Configuration

```
source ../config.sh                     # the ANCPROT_ variables (see ../config.example.sh)
export ANCPROT_PIPELINE_DIR="$PWD"      # working directory of Snakemake (absolute path)
envsubst < config/config.example.yaml > config/config.yaml
snakemake -n                            # dry run
```

`wdir` must be an absolute path, because the rules return to it with `cd`. `sample_file_read`
(`../sample_id_greenland.txt`, the 67 KapK runs) is read after Snakemake has changed to `wdir`, so
it is relative to `wdir`. In that file, the `damage` column (the damage profiles given to CarpeDeam
with `--ancient-damage`, a prefix of `<prefix>3p.prof` and `<prefix>5p.prof`) is `dam_`, relative to
`wdir`. The two profiles, `dam_3p.prof` and `dam_5p.prof`, are on Zenodo
(`carpedeam_damage_profiles.zip`); put them into `wdir` before running the CarpeDeam rule.
`config/cluster.example.yaml` gives the SLURM resources per rule (Snakemake 7 `--cluster-config`).

## Versions

Snakemake 7.32.4; MEGAHIT v1.2.9; CarpeDeam commit fb24433 (a development version after release v1.0.0;
`git describe`: v1.0.0-29-gfb24433; it adds `--min-cov-safe`); MMseqs2 commit 3bcbdbab (nr searches);
Prodigal v2.6.3; bwa 0.7.17; samtools 1.13; seqkit 2.9.0; leeHom 1.2.17; BBTools 38.31 (`tadpole.sh`,
`loglog.sh` and `bbnorm.sh`: only in the read-extension and normalization options of the pipeline, which
were not used here). The version of vsearch was not recorded.

## Dry run

A dry run (`snakemake -n`, Snakemake 7.32.4) of this folder against the data of the original run
passes. It lists 481 jobs, all for missing outputs, and none for reads, assemblies or ORF mapping,
whose outputs are all present and up to date:
- 201 contig-mapping jobs: the contig-mapping BAM files were not kept.
- 201 contig-level searches: 139 outputs were compressed after the run (`.tsv.gz`); 62 were never
  written because the assembly had no contig that passed the contig screen.
- 78 ORF searches: Prodigal (single-genome mode, `-c`) stopped in the original run because the
  assembly had no contig that passed the screen (62) or less than 20,000 bp of such contigs (16).
  The ORF-level nr search therefore has results for 123 of the 201 assemblies of the 67 runs.

The `Snakefile` names a report template (`report: "report/workflow.rst"`) that is not included; it is used only
by `snakemake --report`, which therefore fails. Dry runs and normal runs are not affected.
