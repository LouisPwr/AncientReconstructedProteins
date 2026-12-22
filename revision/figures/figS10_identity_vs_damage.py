#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Supplementary Figure S2. The output folder (environment variable FIGS10_OUT, scratch by default) now
# defaults to $ANCPROT_WORK/figures/fig2/figS10. The sys.path entry for the style module of another project is
# removed; the built-in fallback has the same constants.
"""Supplementary Figure S10 (GBE revision): copy of A1 scripts/figures.py with reworded labels for panel (b)
(authenticated / not authenticated, best hit). Writes to a scratch dir; only fig2_identity_vs_damage is used.
Original docstring: Step 6: draft figures (PNG + PDF) and the data behind each figure (TSV).

(a) fig2A_redraw                 per-position per-ORF damage distributions (split violins, passed vs failed,
                                 N >= 100) for 25 positions from the 5' (C>T) and 3' (G>A) ends, and the
                                 345 cluster-level curves (227 passing, 118 failing).
(b) fig2_identity_vs_damage      2D histograms of query-centric top-hit identity vs per-ORF C>T 5' pos 1.
(c) fig2_damage_by_identity_bin  split violins of per-ORF C>T 5' pos 1 by identity bin, passed vs failed,
                                 plus fraction above 0.05 / 0.10.
Input : OUT/orf_table_kapk.tsv.gz, OUT/cluster_profiles_25pos.tsv
Output: FIG/<stem>.{png,pdf} and FIG/<stem>_data*.tsv
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.ticker

OUT = paths.WORK + "/01_perorf_damage"
FIG = os.environ.get("FIGS10_OUT", paths.WORK + "/figures/fig2/figS10")
os.makedirs(FIG, exist_ok=True)

# palette and style from the paper's figure module (constants only; its apply_style() uses
# rcParams that matplotlib 3.3 lacks, so the style is replicated below without those keys)
try:
    import _common as C
    BLUE, ORANGE, AQUA = C.BLUE, C.ORANGE, C.AQUA
    INK, INK_2, MUTED, GRID, AXIS, WASH, SURFACE = C.INK, C.INK_2, C.MUTED, C.GRID, C.AXIS, C.WASH, C.SURFACE
    COL2 = C.COL2
except Exception:  # replicate
    BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
    INK, INK_2, MUTED, GRID, AXIS, WASH, SURFACE = ("#0b0b0b", "#52514e", "#898781", "#e1e0d9",
                                                    "#c3c2b7", "#f0efec", "#ffffff")
    COL2 = 183 / 25.4
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Nimbus Sans", "DejaVu Sans"],
    "font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7, "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "figure.titlesize": 9, "axes.linewidth": 0.6,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK, "axes.facecolor": SURFACE,
    "figure.facecolor": SURFACE, "savefig.facecolor": SURFACE, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "grid.color": GRID, "grid.linewidth": 0.5,
    "legend.frameon": False, "lines.linewidth": 1.0, "patch.linewidth": 0.5,
    "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
# single-hue sequential ramp (reference palette blue 100 -> 700) for counts
SEQ = LinearSegmentedColormap.from_list("seqblue", ["#cce3fd", "#84b9f3", "#338ced", "#2370cd",
                                                    "#1757ac", "#0e3d7e"])
SEQ.set_under(SURFACE)
COL_P, COL_F = BLUE, ORANGE
THR = 0.05
L = 25


SQRT_TICKS = [0, 0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0]


def sqrt_y(ax, ymax, ymin=-0.0004):
    """Signed square-root y axis (expands the 0-0.05 region where undamaged ORFs sit); the small
    negative lower limit leaves room for the exact-zero bars at y = 0."""
    ax.set_yscale("function", functions=(lambda v: np.sign(v) * np.sqrt(np.abs(v)),
                                         lambda u: np.sign(u) * np.square(u)))
    ax.set_ylim(ymin, ymax)
    tk = [v for v in SQRT_TICKS if v <= ymax + 1e-9]
    ax.set_yticks(tk)
    ax.set_yticklabels(["0" if v == 0 else ("%.2f" % v if v < 0.1 else "%.1f" % v) for v in tk])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def sqrt_edges(ymax, nbins):
    return np.linspace(0, np.sqrt(ymax), nbins + 1) ** 2


def despine(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def label(ax, letter, dx=-0.07, dy=1.0):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom",
            ha="right", color=INK)


def save(fig, stem):
    fig.savefig(os.path.join(FIG, stem + ".pdf"))
    fig.savefig(os.path.join(FIG, stem + ".png"), dpi=600)
    plt.close(fig)
    print("wrote", stem)


def half_violin(ax, x, values, edges, side, color, width=0.42):
    """One half of a split violin (side=-1 left, +1 right). The shape is the smoothed histogram of the
    non-zero values on square-root-spaced bins, scaled to its own maximum; values that are exactly 0
    (common for per-ORF frequencies from a few hundred reads) are drawn as a bar at y = 0 whose length
    is the zero fraction times the half-width. Returns (histogram of non-zero values, zero fraction)."""
    values = np.asarray(values)
    if len(values) == 0:
        return np.zeros(len(edges) - 1, int), np.nan
    zf = float((values == 0).mean())
    nz = values[values > 0]
    h, _ = np.histogram(np.clip(nz, 0, edges[-1] - 1e-12), bins=edges)
    if h.sum() > 0:
        k = np.exp(-0.5 * (np.arange(-3, 4) / 1.0) ** 2)
        dens = np.convolve(h.astype(float), k / k.sum(), mode="same")
        dens = dens / dens.max() * width
        yc = ((np.sqrt(edges[:-1]) + np.sqrt(edges[1:])) / 2) ** 2  # bin centers in sqrt space
        ax.fill_betweenx(yc, x, x + side * dens, color=color, lw=0, alpha=0.9, zorder=2)
    if zf > 0:
        ax.plot([x, x + side * width * zf], [0, 0], color=color, lw=2.0, solid_capstyle="butt", zorder=2)
    return h, zf


def tick(ax, x, y, side, width, color=INK, lw=0.8):
    ax.plot([x, x + side * width], [y, y], color=color, lw=lw, solid_capstyle="butt", zorder=3)


usecols = (["bam_base", "orf_id", "assembler", "in_k3_report", "ancient_own_config", "n_idx",
            "top_fident", "top_qcov", "fig2b_fident", "has_profile25"]
           + ["CT5_%d" % i for i in range(1, L + 1)] + ["GA3_%d" % i for i in range(1, L + 1)])
t = pd.read_csv(OUT + "/orf_table_kapk.tsv.gz", sep="\t", usecols=usecols)
pop = t[t.in_k3_report].copy()
assert pop.CT5_1.notna().all()
pop["status"] = np.where(pop.ancient_own_config, "passed", "failed")
nP = int((pop.status == "passed").sum()); nF = int((pop.status == "failed").sum())
clu = pd.read_csv(OUT + "/cluster_profiles_25pos.tsv", sep="\t")

# ============================================================ (a) fig2A_redraw
YMAX_A = 1.0
edges = sqrt_edges(YMAX_A, 100)
qrows, hrows = [], []
fig, axs = plt.subplots(2, 2, figsize=(COL2, 5.0), sharex="col",
                        gridspec_kw=dict(height_ratios=[1.3, 1.0], hspace=0.22, wspace=0.08))
for col, (pref, endlab, sub_lab) in enumerate([("CT5", "5′", "C→T"), ("GA3", "3′", "G→A")]):
    ax = axs[0, col]
    for pos in range(1, L + 1):
        x = pos if col == 0 else (L + 1 - pos)  # 3' panel: terminal base at the right
        for st, side, colr in [("passed", -1, COL_P), ("failed", 1, COL_F)]:
            v = pop.loc[pop.status == st, "%s_%d" % (pref, pos)].dropna().values
            h, zf = half_violin(ax, x, v, edges, side, colr)
            q = np.quantile(v, [0.05, 0.25, 0.5, 0.75, 0.95])
            tick(ax, x, q[2], side, 0.42, INK, 0.7)
            ax.plot([x + side * 0.06] * 2, [q[1], q[3]], color=INK_2, lw=0.6, zorder=3)
            qrows.append({"profile": pref, "pos": pos, "status": st, "n": len(v), "mean": v.mean(),
                          "q05": q[0], "q25": q[1], "median": q[2], "q75": q[3], "q95": q[4],
                          "frac_gt_0.05": (v > THR).mean(), "frac_exact_zero": zf,
                          "frac_ge_ymax_clipped": (v >= YMAX_A).mean()})
            for lo, hi, c in zip(edges[:-1], edges[1:], h):
                hrows.append({"profile": pref, "pos": pos, "status": st, "bin_lo": lo, "bin_hi": hi,
                              "count_nonzero_values": int(c)})
    ax.axhline(THR, color=INK_2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    sqrt_y(ax, YMAX_A)
    ax.set_xlim(0.3, L + 0.7)
    despine(ax)
    ax.set_title("Individual ORFs: %s, %s end" % (sub_lab, endlab), loc="left", color=INK)
    if col == 0:
        ax.set_ylabel("Frequency per ORF (sqrt scale)")
    else:
        ax.set_yticklabels([])
    ax.tick_params(axis="x", length=0)
    # cluster curves
    ax2 = axs[1, col]
    xs = np.arange(1, L + 1) if col == 0 else (L + 1 - np.arange(1, L + 1))
    for ps, colr in [(False, COL_F), (True, COL_P)]:
        sc = clu[clu.pass_stored == ps]
        Y = sc[["%s_%d" % (pref, i) for i in range(1, L + 1)]].values
        for yv in Y:
            ax2.plot(xs, yv, color=colr, lw=0.3, alpha=0.3, zorder=2)
        med = np.nanmedian(Y, axis=0)
        ax2.plot(xs, med, color=colr, lw=1.6, marker="o", ms=2.6, mfc=colr, mec=SURFACE, mew=0.4, zorder=5)
    ax2.axhline(THR, color=INK_2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    sqrt_y(ax2, YMAX_A)
    despine(ax2)
    ax2.set_title("Cluster-level curves: %s, %s end" % (sub_lab, endlab), loc="left", color=INK)
    ticks = [1, 5, 10, 15, 20, 25]
    if col == 0:
        ax2.set_xticks(ticks); ax2.set_xticklabels([str(v) for v in ticks])
        ax2.set_xlabel("Position from the 5′ end of the read")
        ax2.set_ylabel("Cluster frequency (sqrt scale)")
    else:
        ax2.set_xticks([L + 1 - v for v in ticks]); ax2.set_xticklabels([str(v) for v in ticks])
        ax2.set_xlabel("Position from the 3′ end of the read")
        ax2.set_yticklabels([])
label(axs[0, 0], "a", dx=-0.12, dy=1.01); label(axs[1, 0], "b", dx=-0.12, dy=1.01)
nclP = int(clu.pass_stored.sum()); nclF = int((~clu.pass_stored).sum())
h1 = [Patch(color=COL_P, label="Passed ORF-level filter (n = {:,})".format(nP)),
      Patch(color=COL_F, label="Failed (n = {:,})".format(nF)),
      Line2D([], [], color=INK, lw=0.7, label="median"), Line2D([], [], color=INK_2, lw=0.6, label="IQR"),
      Line2D([], [], color=INK_2, lw=0.6, ls=(0, (3, 2)), label="0.05 threshold"),
      Line2D([], [], color=INK_2, lw=2.0, label="bar at 0: fraction exactly 0")]
lg = axs[0, 1].legend(handles=h1, loc="upper left", ncol=1, handlelength=1.3, borderaxespad=0.2, frameon=True,
                      facecolor=SURFACE, edgecolor="none", framealpha=0.9)
lg.set_zorder(10)
h2 = [Line2D([], [], color=COL_P, lw=1.6, label="Passing clusters (n = %d)" % nclP),
      Line2D([], [], color=COL_F, lw=1.6, label="Failing clusters (n = %d)" % nclF),
      Line2D([], [], color=INK_2, lw=0.35, label="one cluster (thin); median (bold)")]
axs[1, 1].legend(handles=h2, loc="upper left", handlelength=1.6, borderaxespad=0.2)
clipped = [r for r in qrows if r["profile"] == "CT5" and r["pos"] == 1 and r["status"] == "passed"][0]
fig.text(0.0, axs[1, 0].get_position().y0 - 0.085, ("KapK ORFs with ≥ 100 mapped reads (clustersMin100 k = 3 reports); 115 sample × assembler "
                      "BAMs from 40 runs; March-2025 bam2prof, -length 25.\nCluster curves: posterior-weighted means of "
                      "member ORFs (%d passing, %d failing clusters). The y axis spans the full 0–1 range (no values clipped)."
                      % (nclP, nclF)),
         fontsize=6, color=INK_2, ha="left", va="top")
save(fig, "fig2A_redraw")
pd.DataFrame(qrows).to_csv(FIG + "/fig2A_redraw_data_quantiles.tsv", sep="\t", index=False,
                           float_format="%.6g")
pd.DataFrame(hrows).to_csv(FIG + "/fig2A_redraw_data_violin_hist.tsv", sep="\t", index=False,
                           float_format="%.6g")
clu[["bam_base", "cluster", "pass_stored", "n_members_argmax"] + ["CT5_%d" % i for i in range(1, L + 1)]
    + ["GA3_%d" % i for i in range(1, L + 1)]].to_csv(FIG + "/fig2A_redraw_data_cluster_curves.tsv",
                                                       sep="\t", index=False, float_format="%.6g")

# ============================================================ (b) identity vs damage
YMAX_B = 1.0
xe = np.r_[np.round(np.arange(0.10, 0.99, 0.01), 2), 0.99, 1.0005]
ye = sqrt_edges(YMAX_B, 60)
cells, H = [], {}
for st in ["passed", "failed"]:
    sb = pop[(pop.status == st) & pop.top_fident.notna()]
    h, _, _ = np.histogram2d(sb.top_fident.values, np.clip(sb.CT5_1.values, 0, YMAX_B - 1e-9), bins=[xe, ye])
    H[st] = h
    for i in range(len(xe) - 1):
        for j in range(len(ye) - 1):
            if h[i, j] > 0:
                cells.append({"kind": "hist2d_cell", "status": st, "fident_lo": xe[i], "fident_hi": xe[i + 1],
                              "CT5_1_lo": ye[j], "CT5_1_hi": ye[j + 1], "count": int(h[i, j])})
vmax = max(H["passed"].max(), H["failed"].max())
fig, axs = plt.subplots(1, 2, figsize=(COL2, 3.0), sharey=True, gridspec_kw=dict(wspace=0.06))
for k, (st, ttl, n) in enumerate([("passed", "Authenticated ORFs", nP),
                                  ("failed", "Clustered ORFs not authenticated", nF)]):
    ax = axs[k]
    m = ax.pcolormesh(xe, ye, H[st].T, cmap=SEQ, norm=LogNorm(vmin=1, vmax=vmax), shading="flat",
                      rasterized=True)
    ax.axhline(THR, color=INK, lw=0.7, ls=(0, (3, 2)))
    sb = pop[pop.status == st]
    nh = int(sb.top_fident.isna().sum())
    c1 = sb[sb.top_fident >= 0.9995]
    ax.set_title("{} (n = {:,})\nnot shown: {:,} without an nr hit\nbest hit with 100% identity: n = {:,}\n"
                 "    median C→T at position 1 = {:.3f}; {:.1%} > 0.05".format(ttl, n, nh, len(c1), c1.CT5_1.median(),
                                                                   (c1.CT5_1 > THR).mean()),
                 loc="left", fontsize=6.3, color=INK)
    sqrt_y(ax, YMAX_B)
    ax.set_xlim(0.10, 1.0005)
    ax.set_xlabel("Identity of the best nr hit")
    despine(ax)
    if k == 0:
        ax.set_ylabel("C→T at 5′ position 1, per ORF (sqrt scale)")
    label(ax, "ab"[k], dx=-0.03 if k else -0.12, dy=1.22)
cb = fig.colorbar(m, ax=axs, fraction=0.025, pad=0.015)
cb.set_label("ORFs per cell (log scale)")
cb.outline.set_visible(False)
fig.text(0.0, -0.05, ("Cells: 0.01 identity × 1/60 of the square-root C→T range. The last identity column is "
                      "0.99–1.000. Bottom row: C→T at position 1 exactly 0; values ≥ %.1f are drawn in the top row. Dashed line: 0.05." % YMAX_B),
         fontsize=6, color=INK_2, va="top")
save(fig, "fig2_identity_vs_damage")
pd.DataFrame(cells).to_csv(FIG + "/fig2_identity_vs_damage_data.tsv", sep="\t", index=False,
                           float_format="%.6g")

# ============================================================ (c) damage by identity bin
BIN_ORDER = ["no hit", "<0.50", "0.50-0.70", "0.70-0.90", "0.90-0.99", "0.99-<1.00", "1.000"]
edges_c = [-np.inf, 0.5, 0.7, 0.9, 0.99, 0.9995, np.inf]
pop["bin"] = pd.cut(pop.top_fident, edges_c, right=False, labels=BIN_ORDER[1:]).astype(object)
pop.loc[pop.top_fident.isna(), "bin"] = "no hit"
YMAX_C = 1.0
ec = sqrt_edges(YMAX_C, 120)
rows_s, rows_h, ticklabs = [], [], []
fig, (ax, axb) = plt.subplots(2, 1, figsize=(COL2 * 0.8, 4.0), sharex=True,
                              gridspec_kw=dict(height_ratios=[2.2, 1.0], hspace=0.10))
hi = BIN_ORDER.index("1.000")
for a in (ax, axb):
    a.axvspan(hi - 0.5, hi + 0.5, color=WASH, zorder=0, lw=0)
for i, b in enumerate(BIN_ORDER):
    nn = {}
    for st, side, colr in [("passed", -1, COL_P), ("failed", 1, COL_F)]:
        v = pop.loc[(pop.bin == b) & (pop.status == st), "CT5_1"].values
        nn[st] = len(v)
        h, zf = half_violin(ax, i, v, ec, side, colr, width=0.4)
        if len(v):
            q = np.quantile(v, [0.25, 0.5, 0.75])
            tick(ax, i, q[1], side, 0.4, INK, 0.8)
            ax.plot([i + side * 0.05] * 2, [q[0], q[2]], color=INK_2, lw=0.7, zorder=3)
        f05 = (v > 0.05).mean() if len(v) else np.nan
        f10 = (v > 0.10).mean() if len(v) else np.nan
        rows_s.append({"identity_bin": b, "status": st, "n": len(v),
                       "median": np.median(v) if len(v) else np.nan,
                       "q25": np.quantile(v, .25) if len(v) else np.nan,
                       "q75": np.quantile(v, .75) if len(v) else np.nan,
                       "frac_gt_0.05": f05, "frac_gt_0.10": f10, "frac_exact_zero": zf})
        for lo, hi_, c in zip(ec[:-1], ec[1:], h):
            rows_h.append({"identity_bin": b, "status": st, "bin_lo": lo, "bin_hi": hi_,
                           "count_nonzero_values": int(c)})
        axb.plot([i + side * 0.22], [f05], marker="o", ms=4.2, color=colr, mec=SURFACE, mew=0.4, zorder=4)
        axb.plot([i + side * 0.08], [f10], marker="o", ms=4.2, mfc=SURFACE, mec=colr, mew=0.9, zorder=4)
    ticklabs.append("{}\n{:,}\n{:,}".format(b, nn["passed"], nn["failed"]))
ax.axhline(THR, color=INK, lw=0.6, ls=(0, (3, 2)), zorder=1)
sqrt_y(ax, YMAX_C)
ax.set_ylabel("C→T at 5′ position 1, per ORF\n(square-root scale)")
despine(ax)
ax.tick_params(axis="x", length=0)
axb.set_ylim(-0.02, 1.02)
axb.set_ylabel("Fraction of ORFs")
axb.grid(axis="y", lw=0.4)
axb.set_axisbelow(True)
despine(axb)
h2 = [Patch(color=COL_P, label="Passed ORF-level filter"), Patch(color=COL_F, label="Failed"),
      Line2D([], [], ls="none", marker="o", ms=4.2, color=INK_2, label="C→T1 > 0.05"),
      Line2D([], [], ls="none", marker="o", ms=4.2, mfc=SURFACE, mec=INK_2, mew=0.9, label="C→T1 > 0.10"),
      Line2D([], [], color=INK, lw=0.8, label="median"), Line2D([], [], color=INK_2, lw=0.7, label="IQR"),
      Line2D([], [], color=INK_2, lw=2.0, label="bar at 0: fraction exactly 0")]
axb.legend(handles=h2, loc="center left", bbox_to_anchor=(0.0, 0.45), ncol=4, handlelength=1.2,
           columnspacing=1.0, fontsize=6)
axb.set_xticks(range(len(BIN_ORDER)))
axb.set_xticklabels(ticklabs, fontsize=6)
axb.text(-0.62, -0.215, "n passed\nn failed", transform=axb.get_xaxis_transform(), ha="right", va="top",
         fontsize=6, color=INK_2)
axb.set_xlabel("Identity of the top nr hit (fident bin)")
label(ax, "a", dx=-0.1); label(axb, "b", dx=-0.1)
save(fig, "fig2_damage_by_identity_bin")
pd.DataFrame(rows_s).to_csv(FIG + "/fig2_damage_by_identity_bin_data_summary.tsv", sep="\t", index=False,
                            float_format="%.6g")
pd.DataFrame(rows_h).to_csv(FIG + "/fig2_damage_by_identity_bin_data_violin_hist.tsv", sep="\t",
                            index=False, float_format="%.6g")
print("done")
