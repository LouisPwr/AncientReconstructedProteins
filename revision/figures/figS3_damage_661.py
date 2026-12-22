#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Supplementary Figure S3: damage of the 661 selected sequences, each from its own reads.

Adapted from damage_661.py (preview of 2026-12-19); the content is unchanged:
  A  C->T at the first 25 positions from the 5' end: line = mean over sequences,
     bands = 25-75% and 5-95% of sequences, dashed line at 0.05
  B  the same for G->A at the 3' end, mirrored (position 1 on the right)
  C  C->T at the 5' end of each sequence (one row per sequence, sorted by position 1)
  D  C->T at position 1 against the number of mapped reads (log scale), dashed line at 0.05
The style (fonts, sizes, colors, panel letters, line widths) follows Figure 2 and
Supplementary Figure S1 (make_figure2.py).

Inputs
  --selection  task3_perorf_damage.tsv   (the 663 sequences; rows with perorf_pass == True are the 661)
  --orf-table  orf_table_kapk.tsv.gz     (per-ORF profiles: CT5_1..25, GA3_1..25, n_idx)
  --louis-tsv  damage_661.tsv            (optional; the preview data, compared with the new extraction)
Outputs (in --outdir)
  FigS3_damage_661.png (300 dpi), FigS3_damage_661.pdf
  FigS3_damage_661_summary.tsv      mean and quantiles per position (panels A and B)
  FigS3_damage_661_sequences.tsv    one row per sequence in the order of panel C (data of panels C and D)
  FigS3_damage_661_numbers.tsv      numbers quoted in the text (also printed)

Run (single thread):
  OMP_NUM_THREADS=1 python3 -I figS3_damage_661.py --selection ... --orf-table ... --outdir ...
"""
import argparse
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

L = 25
THR = 0.05
DPI = 300

# ---- style: identical to make_figure2.py (Figure 2, Supplementary Figure S1)
BLUE = "#2a78d6"
INK, INK_2, GRID = "#0b0b0b", "#52514e", "#dcdbd4"
BAND_IQR = "#8fb8ea"   # BLUE mixed with white, 50%
BAND_90 = "#d4e4f7"    # BLUE mixed with white, 20%
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
    "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 7, "axes.linewidth": 0.7,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 2.8, "ytick.major.size": 2.8, "grid.color": GRID, "grid.linewidth": 0.5,
    "legend.frameon": False, "lines.linewidth": 1.0, "patch.linewidth": 0.5,
    "savefig.dpi": DPI, "savefig.facecolor": "white", "figure.facecolor": "white",
})
CT_COLS = ["CT5_%d" % i for i in range(1, L + 1)]
GA_COLS = ["GA3_%d" % i for i in range(1, L + 1)]


def despine(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def panel_label(fig, ax, letter, dx_in, dy_in=0.16):
    tr = ax.transAxes + mtransforms.ScaledTranslation(dx_in, dy_in, fig.dpi_scale_trans)
    ax.text(0, 1, letter + ")", transform=tr, fontsize=13, va="bottom", ha="left", color=INK)


def load(selection, orf_table):
    sel = pd.read_csv(selection, sep="\t")
    n_all = len(sel)
    sel = sel[sel.perorf_pass.astype(str) == "True"].copy()
    key = ["run", "assembler", "orf_id"]
    assert not sel.duplicated(key).any(), "duplicate keys in the selection"
    cols = key + ["n_idx", "CT5_1to5_max"] + CT_COLS + GA_COLS
    orf = pd.read_csv(orf_table, sep="\t", usecols=cols)
    m = sel[key + ["list", "ct_max_1to5"]].merge(orf, on=key, how="left", validate="one_to_one",
                                                indicator=True)
    assert (m["_merge"] == "both").all(), "sequences missing from the ORF table"
    return m.drop(columns="_merge"), n_all


def profile_stats(mat, label):
    rows = []
    for i in range(L):
        v = mat[:, i]
        q05, q25, q50, q75, q95 = np.nanpercentile(v, [5, 25, 50, 75, 95])
        rows.append({"profile": label, "pos": i + 1, "n": int(np.isfinite(v).sum()),
                     "mean": np.nanmean(v), "q05": q05, "q25": q25, "median": q50,
                     "q75": q75, "q95": q95})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selection", default="task3_perorf_damage.tsv")
    ap.add_argument("--orf-table", default="orf_table_kapk.tsv.gz")
    ap.add_argument("--louis-tsv", default=None, help="preview data for a comparison (optional)")
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    d, n_all = load(a.selection, a.orf_table)
    n = len(d)
    assert n == 661, "expected 661 sequences, got %d" % n
    ct = d[CT_COLS].to_numpy(float)
    ga = d[GA_COLS].to_numpy(float)
    reads = d["n_idx"].to_numpy(float)
    p1 = ct[:, 0]
    nums = {}   # name -> value (written to the numbers table)

    # ------------------------------------------------------------------ checks and numbers
    nums["selection_rows_total"] = n_all
    nums["selection_rows_perorf_pass"] = n
    nums["max_abs_diff_ct_max_1to5_vs_selection_table"] = float(np.nanmax(np.abs(d.CT5_1to5_max - d.ct_max_1to5)))
    mx5 = np.nanmax(ct[:, :5], axis=1)
    nums["n_exceeding_0.05_at_pos_1to5_own_profile"] = int((mx5 > THR).sum())
    nums["min_of_max_ct_pos_1to5"] = float(mx5.min())
    nums["n_with_missing_values_ct_or_ga"] = int((np.isnan(ct).any(axis=1) | np.isnan(ga).any(axis=1)).sum())
    q = lambda v, p: float(np.nanpercentile(v, p))
    nums["ct_pos1_median"] = float(np.nanmedian(p1))
    nums["ct_pos1_q25"], nums["ct_pos1_q75"] = q(p1, 25), q(p1, 75)
    nums["ct_pos1_min"] = float(np.nanmin(p1))
    nums["ct_pos1_max"] = float(np.nanmax(p1))
    nums["ct_pos1_mean"] = float(np.nanmean(p1))
    nums["ga_pos1_median"] = float(np.nanmedian(ga[:, 0]))
    nums["ga_pos1_q25"], nums["ga_pos1_q75"] = q(ga[:, 0], 25), q(ga[:, 0], 75)
    nums["ga_pos1_mean"] = float(np.nanmean(ga[:, 0]))
    nums["interior_pos6to25_mean_ct"] = float(np.nanmean(ct[:, 5:]))
    nums["interior_pos6to25_mean_ga"] = float(np.nanmean(ga[:, 5:]))
    nums["reads_median"] = float(np.nanmedian(reads))
    nums["reads_min"], nums["reads_max"] = float(reads.min()), float(reads.max())
    for asm in ("megahit", "configSafe", "configUnsafe"):
        m = (d.assembler == asm).to_numpy()
        nums["n_" + asm] = int(m.sum())
        if m.any():
            nums["ct_pos1_median_" + asm] = float(np.nanmedian(p1[m]))
    for k in (1, 2, 3, 4, 5):
        nums["n_ct_pos%d_gt_0.05" % k] = int((ct[:, k - 1] > THR).sum())

    if a.louis_tsv:
        lv = pd.read_csv(a.louis_tsv, sep="\t")
        lv["assembler"] = lv["assembler"].map({"safe": "configSafe", "unsafe": "configUnsafe",
                                               "megahit": "megahit"})
        lk = set(zip(lv.run, lv.assembler, lv.orf_id))
        dk = set(zip(d.run, d.assembler, d.orf_id))
        nums["louis_tsv_rows"] = len(lv)
        nums["louis_only_keys"] = len(lk - dk)
        nums["new_only_keys"] = len(dk - lk)
        mm = d.merge(lv, on=["run", "assembler", "orf_id"], suffixes=("", "_l"))
        diff = max(float(np.nanmax(np.abs(mm[c] - mm[c + "_l"]))) for c in CT_COLS + GA_COLS)
        nums["louis_tsv_max_abs_diff_profiles"] = diff
        nums["louis_tsv_max_abs_diff_n_reads"] = float(np.abs(mm.n_idx - mm.n_reads).max())

    # ------------------------------------------------------------------ summary tables
    summ = pd.concat([profile_stats(ct, "CT5"), profile_stats(ga, "GA3")], ignore_index=True)
    summ.to_csv(os.path.join(a.outdir, "FigS3_damage_661_summary.tsv"), sep="\t", index=False,
                float_format="%.6g")
    order = np.argsort(-np.nan_to_num(p1, nan=-1), kind="stable")
    seq = d.iloc[order][["run", "assembler", "orf_id", "list", "n_idx"] + CT_COLS + GA_COLS].copy()
    seq.insert(0, "row_in_panel_C", np.arange(1, n + 1))
    seq = seq.rename(columns={"n_idx": "n_mapped_reads"})
    seq.to_csv(os.path.join(a.outdir, "FigS3_damage_661_sequences.tsv"), sep="\t", index=False,
               float_format="%.6g")

    # ------------------------------------------------------------------ figure
    FW, FH = 7.2, 6.6
    fig = plt.figure(figsize=(FW, FH))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.2], hspace=0.44, wspace=0.50,
                          left=0.095, right=0.985, top=0.935, bottom=0.075)
    pos = np.arange(1, L + 1)
    ymax = 0.60
    ticks = [1, 5, 10, 15, 20, 25]

    def profile(ax, mat, ttl, xlabel, mirrored):
        s = summ[summ.profile == ("GA3" if mirrored else "CT5")]
        x = (L + 1 - pos) if mirrored else pos
        ax.fill_between(x, s.q05, s.q95, color=BAND_90, lw=0, zorder=2)
        ax.fill_between(x, s.q25, s.q75, color=BAND_IQR, lw=0, zorder=3)
        ax.plot(x, s["mean"], color=BLUE, lw=1.8, zorder=5)
        ax.axhline(THR, color=INK_2, lw=0.7, ls=(0, (3, 2)), zorder=4)
        ax.set_xlim(0.3, L + 0.7)
        ax.set_ylim(0, ymax)
        ax.set_xticks([L + 1 - v for v in ticks] if mirrored else ticks)
        ax.set_xticklabels([str(v) for v in ticks])
        ax.set_xlabel(xlabel)
        ax.set_title(ttl, color=INK)
        ax.grid(axis="y", lw=0.5)
        ax.set_axisbelow(True)
        despine(ax)

    axA = fig.add_subplot(gs[0, 0])
    profile(axA, ct, "5′ C→T substitutions", "Position from the 5′ end of the read", False)
    axA.set_ylabel("Substitution frequency")
    axB = fig.add_subplot(gs[0, 1], sharey=axA)
    profile(axB, ga, "3′ G→A substitutions", "Position from the 3′ end of the read", True)
    axB.tick_params(labelleft=False)
    hA = [Line2D([], [], color=BLUE, lw=1.8, label="Mean"),
          Patch(color=BAND_IQR, label="25–75% of sequences"),
          Patch(color=BAND_90, label="5–95% of sequences"),
          Line2D([], [], color=INK_2, lw=0.7, ls=(0, (3, 2)), label="0.05 threshold")]
    leg = axA.legend(handles=hA, loc="upper right", handlelength=1.8, borderaxespad=0.1, labelspacing=0.35,
                     frameon=True, facecolor="white", edgecolor="none", framealpha=1.0)
    leg.set_zorder(10)

    # C: heat map, one row per sequence sorted by C->T at position 1
    axC = fig.add_subplot(gs[1, 0])
    cmap = LinearSegmentedColormap.from_list("blue_seq", ["#ffffff", "#d4e4f7", BLUE, "#0e3d7e"])
    vmax = float(np.nanpercentile(ct, 99))
    im = axC.imshow(ct[order], aspect="auto", cmap=cmap, vmin=0, vmax=vmax, interpolation="nearest",
                    extent=(0.5, L + 0.5, n + 0.5, 0.5))
    axC.set_xticks(ticks)
    axC.set_yticks([1, 100, 200, 300, 400, 500, 661])
    axC.set_yticklabels(["1", "100", "200", "300", "400", "500", "661"])
    axC.set_xlabel("Position from the 5′ end of the read")
    axC.set_ylabel("Sequences, sorted by C→T at position 1")
    axC.set_title("C→T of each sequence (n = %d)" % n, color=INK)
    for sp in axC.spines.values():
        sp.set_linewidth(0.7)
    cb = fig.colorbar(im, ax=axC, fraction=0.045, pad=0.025, extend="max")
    cb.set_label("C→T substitution frequency", color=INK)
    cb.outline.set_linewidth(0.7)
    cb.ax.tick_params(width=0.7, length=2.8, labelsize=7)

    # D: first-position C->T against mapped reads
    axD = fig.add_subplot(gs[1, 1])
    axD.scatter(reads, p1, s=7, color=BLUE, alpha=0.55, lw=0, zorder=3)
    axD.axhline(THR, color=INK_2, lw=0.7, ls=(0, (3, 2)), zorder=2)
    axD.set_xscale("log")
    axD.set_ylim(0, 0.8)
    axD.set_xlabel("Reads mapped to the ORF (log scale)")
    axD.set_ylabel("C→T at position 1")
    axD.set_title("C→T at position 1 and read support", color=INK)
    axD.grid(lw=0.5)
    axD.set_axisbelow(True)
    despine(axD)
    axD.text(0.985, THR + 0.012, "0.05 threshold", transform=axD.get_yaxis_transform(), ha="right",
             va="bottom", fontsize=6.6, color=INK_2)

    panel_label(fig, axA, "A", dx_in=-0.62)
    panel_label(fig, axB, "B", dx_in=-0.30)
    panel_label(fig, axC, "C", dx_in=-0.62)
    panel_label(fig, axD, "D", dx_in=-0.62)

    fig.savefig(os.path.join(a.outdir, "FigS3_damage_661.png"), dpi=DPI)
    fig.savefig(os.path.join(a.outdir, "FigS3_damage_661.pdf"))
    plt.close(fig)

    nums["panel_C_colorbar_vmax_p99_of_all_ct"] = vmax
    nums["panel_C_n_values_above_vmax"] = int((ct > vmax).sum())
    pd.DataFrame({"name": list(nums), "value": list(nums.values())}).to_csv(
        os.path.join(a.outdir, "FigS3_damage_661_numbers.tsv"), sep="\t", index=False)
    for k, v in nums.items():
        print("%-48s %s" % (k, ("%.4f" % v) if isinstance(v, float) else v))
    print("wrote figure and tables to", a.outdir)


if __name__ == "__main__":
    main()
