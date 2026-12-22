# figures: Figure 2, Supplementary Figures S1-S3, the numbers around Figure 2, and (optional) Figure 1

Set the variables of `config.example.sh` first. Inputs come from `01_perorf_damage`
(`$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz`, `cluster_profiles_25pos.tsv`) and from its draft figures
(`$ANCPROT_WORK/figures/drafts/`, written by `01_perorf_damage/figures.py`). Outputs go to
`$ANCPROT_WORK/figures/fig2/` (PDFs and data tables) and `$ANCPROT_WORK/figures/paper/` (PNGs as placed in the
manuscript: `Figs_revised/`, `SuppFigs_revised/`).

| Script | What it does | Inputs | Outputs | Paper item | Interpreter (as run) |
|---|---|---|---|---|---|
| `make_figure2.py` | Figure 2: (A) cluster damage curves over 25 positions (227 passing, 118 failing clusters), (B) E-value, query coverage and identity of the best hit of the 456,797 authenticated ORFs with a hit, (C) per-ORF C->T at position 1 by identity bin. Also Supplementary Figure S1 (per-ORF split violins at 25 positions). | per-ORF table; `drafts/fig2A_redraw_data_cluster_curves.tsv`; `drafts/fig2_identity_vs_damage.*` (copied, see below) | `paper/Figs_revised/Figure_2.png`, `paper/SuppFigs_revised/FigS_perorf_violins.png`; `fig2/Figure_2.pdf`, `fig2/FigS_perorf_violins.pdf`, `fig2/fig2*_data_*.tsv`, `fig2/FigS_perorf_violins_data_*.tsv` | Figure 2; Supplementary Figure S1 | `/usr/bin/python3 -I`, Python 3.12.3 (`envs/py312_system.yml`; matplotlib 3.6.3, also in the PNG metadata) |
| `fig2_numbers.py` | Numbers quoted in the text around Figure 2 (authenticated ORFs with a hit, E-value, coverage and identity distributions, identity bins). | per-ORF table | `fig2/fig2_numbers.tsv` (also on stdout) | main text, Results on Figure 2 | `/usr/bin/python3 -I`, Python 3.12.3 (`envs/py312_system.yml`) |
| `figS10_identity_vs_damage.py` | Copy of `01_perorf_damage/figures.py` with reworded labels; only its panel `fig2_identity_vs_damage` (2D histograms of best-hit identity vs per-ORF C->T at position 1, authenticated vs not authenticated) is used. | per-ORF table, `cluster_profiles_25pos.tsv` | `fig2/figS10/fig2_identity_vs_damage.{png,pdf}` and `fig2_identity_vs_damage_data.tsv` (plus the unused panels); folder overridable with `FIGS10_OUT` | Supplementary Figure S2 (`fig2_identity_vs_damage.png` copied as `FigS_identity_vs_damage_2d.png`) | Python 3.12.3 with matplotlib 3.6.3 (PNG metadata of the figure in the paper; `envs/py312_system.yml`) |
| `figS3_damage_661.py` | Damage of the 661 selected sequences on their own reads: mean and quantile bands of C->T (5') and G->A (3') over 25 positions, per-sequence heat map, C->T at position 1 vs mapped reads; numbers quoted in the text. | `--selection` = `$ANCPROT_WORK/03_selection/out/task3_perorf_damage.tsv` (rows with `perorf_pass` true are the 661), `--orf-table` = per-ORF table, optional `--louis-tsv` (a preview table, comparison only) | `--outdir`: `FigS3_damage_661.{png,pdf}`, `FigS3_damage_661_summary.tsv`, `FigS3_damage_661_sequences.tsv`, `FigS3_damage_661_numbers.tsv` | Supplementary Figure S3 (`FigS3_damage_661.png` placed as `FigS_damage_661.png`); Supplementary Section S4 (median 0.324, IQR 0.259-0.394; G->A 0.328; interior positions about 0.02) | `python3 -I`; matplotlib 3.10.6 in the PNG metadata, i.e. `envs/anaconda_2025_12.yml` (Python 3.13.9) |
| `fig1/make_fig1.py`, `fig1/fig1_config.json` | **Optional.** Figure 1 (workflow overview) is the artwork of the first version with the revised counts written over it; every string, number, color and coordinate is in the JSON file. | `Figure_1.png` of the first version (5152 x 3410 px) in the working folder; Open Sans fonts (paths in the JSON) | `Figure_1_661.png`, `Figure_1_661_preview.png` | Figure 1 | `python3 -I` from `envs/anaconda_2025_12.yml` (Pillow 12.0.0) |

## Order

```
source config.sh; D=<this folder>
# after 01_perorf_damage (orf_table_kapk.tsv.gz, cluster_profiles_25pos.tsv, figures.py -> drafts/)
/usr/bin/python3 -I $D/make_figure2.py
/usr/bin/python3 -I $D/fig2_numbers.py
/usr/bin/python3 -I $D/figS10_identity_vs_damage.py
# copied by hand in the analysis (over the copies of the draft that make_figure2.py made):
F=$ANCPROT_WORK/figures/fig2
for e in png pdf; do cp "$F/figS10/fig2_identity_vs_damage.$e" "$F/FigS_identity_vs_damage_2d.$e"; done
cp "$F/figS10/fig2_identity_vs_damage_data.tsv" "$F/FigS_identity_vs_damage_2d_data.tsv"
cp "$F/figS10/fig2_identity_vs_damage.png" "$ANCPROT_WORK/figures/paper/SuppFigs_revised/FigS_identity_vs_damage_2d.png"
# after 03_selection (task3_perorf_damage.tsv)
python3 -I $D/figS3_damage_661.py --selection "$ANCPROT_WORK/03_selection/out/task3_perorf_damage.tsv" \
    --orf-table "$ANCPROT_WORK/01_perorf_damage/orf_table_kapk.tsv.gz" --outdir "$ANCPROT_WORK/figures/figS3_damage"
# optional: Figure 1 (in a folder holding the first-version Figure_1.png)
python3 -I $D/fig1/make_fig1.py $D/fig1/fig1_config.json
```

`make_figure2.py` also copies the draft `drafts/fig2_identity_vs_damage.*` (old labels) to
`fig2/FigS_identity_vs_damage_2d.*` and `paper/SuppFigs_revised/FigS_identity_vs_damage_2d.png`; the version in the
paper is the one of `figS10_identity_vs_damage.py` (reworded labels), copied over them afterwards as shown above.

Figure 3 is written by `05_structure_function/f3_661/09_fig3_manuscript.py`.

## Changes for the deposit

- Paths and interpreter lines (see the header of each script); `fig1_config.json`: the input is `Figure_1.png` in the
  working folder.
- `figS10_identity_vs_damage.py` and `01_perorf_damage/figures.py` no longer add the style module of another project
  to `sys.path`; the built-in fallback has the same constants.
