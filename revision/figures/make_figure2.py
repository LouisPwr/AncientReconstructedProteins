#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# The PNGs that went into the manuscript folder are written to $ANCPROT_WORK/figures/paper/ instead.
"""Revised Figure 2 (GBE revision) and two supplementary figures.

Figure 2
  A) cluster-level damage curves over 25 positions (C->T from the 5' end, G->A from the 3' end),
     227 passing (blue) and 118 failing (orange) AdDeam k = 3 clusters; thin = one cluster, bold = median.
     Data: drafts/fig2A_redraw_data_cluster_curves.tsv (written by scripts/figures.py from cluster_profiles_25pos.tsv).
  B) best-hit E-value (-log10), query coverage and sequence identity of the 568,158 authenticated ORFs that have
     an nr hit (query-centric best hit = first raw MMseqs2 row = top_* columns of orf_table_kapk.tsv.gz),
     histograms + Gaussian KDE line (Scott bandwidth, binned), both scaled so that the highest bar = 1
     (the style of the original Fig. 2B). E = 0 (underflow; 1.4%) is drawn as a separate bar.
  C) per-ORF C->T at 5' position 1 by top-hit identity bin, split violins passed vs failed (N >= 100 ORFs),
     n and % > 0.05 printed per bin.
Supplementary
  FigS_perorf_violins           per-ORF split violins at 25 positions (= panel a of drafts/fig2A_redraw.png)
  FigS_identity_vs_damage_2d    copied from drafts/fig2_identity_vs_damage.png (unchanged)

Outputs
  PNG   : <paper>/Figs_revised/Figure_2.png, <paper>/SuppFigs_revised/FigS_perorf_violins.png,
          <paper>/SuppFigs_revised/FigS_identity_vs_damage_2d.png
  PDF + data TSVs: revision/figures/fig2_revised/
Run   : OMP_NUM_THREADS=1 nice -n 19 python3 -I make_figure2.py
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import shutil

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.ticker
import matplotlib.transforms as mtransforms

A1 = paths.WORK + "/01_perorf_damage"
DRAFTS = paths.WORK + "/figures/drafts"
OUTD = paths.WORK + "/figures/fig2"
PAPER = paths.WORK + "/figures/paper"   # PNGs as installed in the manuscript (Figs_revised/, SuppFigs_revised/)
PNG_MAIN = PAPER + "/Figs_revised/Figure_2.png"
SUPP = PAPER + "/SuppFigs_revised"
DPI = 500
os.makedirs(OUTD, exist_ok=True)
os.makedirs(PAPER + "/Figs_revised", exist_ok=True); os.makedirs(SUPP, exist_ok=True)

# ------------------------------------------------------------------ style
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"   # passed / failed / third draft color
INK, INK_2, MUTED, GRID, WASH = "#0b0b0b", "#52514e", "#6b6a65", "#dcdbd4", "#efeeea"
# panel B keeps the original figure's colors (one metric per panel; color does not encode a group)
B_COLS = {"evalue": "#1f3fd6", "qcov": "#1e8a2e", "fident": "#d62020"}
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
THR = 0.05
L = 25
SQRT_TICKS = [0, 0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0]


def sqrt_y(ax, ymax=1.0, ymin=-0.0004, labels=True):
    ax.set_yscale("function", functions=(lambda v: np.sign(v) * np.sqrt(np.abs(v)),
                                         lambda u: np.sign(u) * np.square(u)))
    ax.set_ylim(ymin, ymax)
    tk = [v for v in SQRT_TICKS if v <= ymax + 1e-9]
    ax.set_yticks(tk)
    if labels:
        ax.set_yticklabels(["0" if v == 0 else ("%.2f" % v if v < 0.1 else "%.1f" % v) for v in tk])
    else:
        ax.set_yticklabels([])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def sqrt_edges(ymax, nbins):
    return np.linspace(0, np.sqrt(ymax), nbins + 1) ** 2


def despine(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def panel_label(fig, ax, letter, dx_in=-0.42, dy_in=0.10):
    """Original-figure style label ("A)") placed at a fixed offset (inches) from the axes' top-left corner."""
    tr = ax.transAxes + mtransforms.ScaledTranslation(dx_in, dy_in, fig.dpi_scale_trans)
    ax.text(0, 1, letter + ")", transform=tr, fontsize=13, va="bottom", ha="left", color=INK)


def half_violin(ax, x, values, edges, side, color, width=0.42):
    """Half of a split violin (side -1 left, +1 right): smoothed histogram of the non-zero values on
    square-root-spaced bins scaled to its own maximum; exact zeros as a bar at y = 0 whose length is
    the zero fraction x half-width (same drawing as scripts/figures.py)."""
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
        yc = ((np.sqrt(edges[:-1]) + np.sqrt(edges[1:])) / 2) ** 2
        ax.fill_betweenx(yc, x, x + side * dens, color=color, lw=0, alpha=0.9, zorder=2)
    if zf > 0:
        ax.plot([x, x + side * width * zf], [0, 0], color=color, lw=2.2, solid_capstyle="butt", zorder=2)
    return h, zf


def tick(ax, x, y, side, width, color=INK, lw=0.8):
    ax.plot([x, x + side * width], [y, y], color=color, lw=lw, solid_capstyle="butt", zorder=3)


def binned_kde(values, lo, hi, scale_to_count_width, ngrid=2000):
    """Gaussian KDE (Scott's rule bandwidth, as scipy/seaborn) evaluated on [data min, data max]
    (seaborn cut = 0) by convolving a fine histogram; returned in histogram-count units
    (density x n x bin width) so it can share the scaling of the bars."""
    v = np.asarray(values, float)
    n = len(v)
    bw = v.std(ddof=1) * n ** (-1 / 5)
    g = np.linspace(lo, hi, ngrid + 1)
    dx = g[1] - g[0]
    h, _ = np.histogram(v, bins=g)
    centres = (g[:-1] + g[1:]) / 2
    m = int(np.ceil(4 * bw / dx))
    kx = np.arange(-m, m + 1) * dx
    ker = np.exp(-0.5 * (kx / bw) ** 2) / (bw * np.sqrt(2 * np.pi))
    dens = np.convolve(h.astype(float), ker, mode="same") / n   # integrates to ~1 (mass outside [lo,hi] lost)
    keep = (centres >= v.min()) & (centres <= v.max())
    return centres[keep], dens[keep] * n * scale_to_count_width, bw


# ------------------------------------------------------------------ data
usecols = (["bam_base", "orf_id", "in_k3_report", "ancient_own_config", "nr_any_hit",
            "top_fident", "top_evalue", "top_qcov"]
           + ["CT5_%d" % i for i in range(1, L + 1)] + ["GA3_%d" % i for i in range(1, L + 1)])
t = pd.read_csv(A1 + "/orf_table_kapk.tsv.gz", sep="\t", usecols=usecols)
assert len(t) == 1931752
auth = t[t.ancient_own_config]
assert len(auth) == 568158
ah = auth[auth.nr_any_hit]
n_auth, n_ah, n_anh = len(auth), len(ah), int((~auth.nr_any_hit).sum())
pop = t[t.in_k3_report].copy()
assert pop.CT5_1.notna().all()
pop["status"] = np.where(pop.ancient_own_config, "passed", "failed")
nP = int((pop.status == "passed").sum()); nF = int((pop.status == "failed").sum())
clu = pd.read_csv(DRAFTS + "/fig2A_redraw_data_cluster_curves.tsv", sep="\t")
assert len(clu) == 345 and clu.pass_stored.sum() == 227

# ================================================================== FIGURE 2
FW, FH = 7.0, 9.0
fig = plt.figure(figsize=(FW, FH))
gs = GridSpec(3, 1, figure=fig, height_ratios=[1.0, 0.78, 1.32], hspace=0.47,
              left=0.085, right=0.985, top=0.952, bottom=0.108)
gA = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0], wspace=0.07)
gB = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[1], wspace=0.28)
axA = [fig.add_subplot(gA[0, 0]), fig.add_subplot(gA[0, 1])]
axB = [fig.add_subplot(gB[0, k]) for k in range(3)]
axC = fig.add_subplot(gs[2])

# ------------------------------------------------------------------ A
medrows = []
for col, (pref, ttl) in enumerate([("CT5", "5′ C→T substitutions"), ("GA3", "3′ G→A substitutions")]):
    ax = axA[col]
    xs = np.arange(1, L + 1) if col == 0 else (L + 1 - np.arange(1, L + 1))
    for ps, colr in [(False, ORANGE), (True, BLUE)]:
        sc = clu[clu.pass_stored == ps]
        Y = sc[["%s_%d" % (pref, i) for i in range(1, L + 1)]].values
        for yv in Y:
            ax.plot(xs, yv, color=colr, lw=0.3, alpha=0.35, zorder=2)
        med = np.nanmedian(Y, axis=0)
        ax.plot(xs, med, color=colr, lw=1.8, marker="o", ms=2.6, mfc=colr, mec="white", mew=0.4, zorder=5)
        for i in range(L):
            medrows.append({"profile": pref, "pos": i + 1, "cluster_pass": ps, "n_clusters": len(Y),
                            "median": med[i], "min": np.nanmin(Y[:, i]), "max": np.nanmax(Y[:, i])})
    ax.axhline(THR, color=INK_2, lw=0.7, ls=(0, (3, 2)), zorder=1)
    sqrt_y(ax, 1.0, labels=(col == 0))
    ax.set_xlim(0.3, L + 0.7)
    despine(ax)
    ax.set_title(ttl, color=INK)
    ticks = [1, 5, 10, 15, 20, 25]
    if col == 0:
        ax.set_xticks(ticks); ax.set_xticklabels([str(v) for v in ticks])
        ax.set_xlabel("Position from the 5′ end of the read")
        ax.set_ylabel("Substitution frequency\n(square-root scale)")
    else:
        ax.set_xticks([L + 1 - v for v in ticks]); ax.set_xticklabels([str(v) for v in ticks])
        ax.set_xlabel("Position from the 3′ end of the read")
nclP = int(clu.pass_stored.sum()); nclF = int((~clu.pass_stored).sum())
hA = [Line2D([], [], color=BLUE, lw=1.8, marker="o", ms=2.6, mec="white", mew=0.4,
             label="Passing clusters (n = %d)" % nclP),
      Line2D([], [], color=ORANGE, lw=1.8, marker="o", ms=2.6, mec="white", mew=0.4,
             label="Failing clusters (n = %d)" % nclF),
      Line2D([], [], color=INK_2, lw=0.4, label="thin: one cluster; bold: median"),
      Line2D([], [], color=INK_2, lw=0.7, ls=(0, (3, 2)), label="0.05 threshold")]
axA[1].legend(handles=hA, loc="upper left", handlelength=1.8, borderaxespad=0.1, labelspacing=0.35)
panel_label(fig, axA[0], "A", dx_in=-0.58, dy_in=0.16)

# ------------------------------------------------------------------ B
brows, krows = [], []
# E-value: -log10(E) for E > 0 on 5-unit bins; E = 0 (underflow, bit score >= 996) as a separate bar
e = ah.top_evalue.values
pos = e > 0
le = -np.log10(e[pos])
n_e0 = int((~pos).sum())
EW = 5.0
eb = np.arange(0, 330 + EW, EW)
he, _ = np.histogram(le, bins=eb)
E0X = 352.0           # position of the separate E = 0 bar
# identity / coverage: values are printed with 3 decimals; bin k = [k/100, (k+1)/100) on the integer
# value round(1000 x) so that 0.990 etc. fall in the correct bin; fident 1.000 is its own bin [1.00, 1.01)
fi_k = (np.round(ah.top_fident.values * 1000).astype(int)) // 10
qc_k = np.minimum((np.round(ah.top_qcov.values * 1000).astype(int)) // 10, 99)   # [0.99, 1.00] closed
hf = np.bincount(fi_k, minlength=101)
hq = np.bincount(qc_k, minlength=100)
assert hf.sum() == n_ah and hq.sum() == n_ah
specs = [
    ("evalue", axB[0], eb[:-1], np.diff(eb), he, le, (0, 330), "E-value (−log$_{10}$)"),
    ("qcov", axB[1], np.arange(100) / 100, np.full(100, 0.01), hq, ah.top_qcov.values, (0, 1.0), "Query coverage"),
    ("fident", axB[2], np.arange(101) / 100, np.full(101, 0.01), hf, ah.top_fident.values, (0, 1.0),
     "Sequence identity"),
]
for key, ax, lo, w, h, vals, rng, xlab in specs:
    colr = B_COLS[key]
    hmax = max(h.max(), n_e0 if key == "evalue" else 0)
    ax.bar(lo, h / hmax, width=w, align="edge", color=colr, alpha=0.5, lw=0, zorder=2)
    for a_, b_, c_ in zip(lo, lo + w, h):
        brows.append({"metric": key, "bin_lo": a_, "bin_hi": b_, "count": int(c_), "height_scaled": c_ / hmax})
    kv = vals if key != "fident" else vals
    gx, gy, bw = binned_kde(kv, rng[0], rng[1] if key != "evalue" else 330, w[0])
    ax.plot(gx, gy / hmax, color=colr, lw=1.1, zorder=3)
    for x_, y_ in zip(gx[::4], gy[::4] / hmax):
        krows.append({"metric": key, "x": x_, "kde_scaled": y_, "bandwidth": bw})
    ax.set_ylim(0, 1.04)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.grid(True, lw=0.45, zorder=0)
    ax.set_axisbelow(True)
    ax.set_xlabel(xlab)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
axB[0].set_ylabel("Density (max = 1)")
# E = 0 bar
axB[0].bar([E0X - 6], [n_e0 / max(he.max(), n_e0)], width=12, align="edge", color=B_COLS["evalue"],
           alpha=0.85, lw=0.4, edgecolor=B_COLS["evalue"], zorder=2)
brows.append({"metric": "evalue", "bin_lo": "E=0", "bin_hi": "E=0", "count": n_e0,
              "height_scaled": n_e0 / max(he.max(), n_e0)})
axB[0].axvline(337, color=INK_2, lw=0.6, ls=(0, (1, 1.5)), zorder=1)
axB[0].set_xlim(-8, 366)
axB[0].set_xticks([0, 100, 200, 300, E0X])
axB[0].set_xticklabels(["0", "100", "200", "300", "E=0"])
axB[0].text(333, n_e0 / max(he.max(), n_e0) + 0.06, "E = 0:\n{:,}\n({:.1%})".format(n_e0, n_e0 / n_ah),
            ha="right", va="bottom", fontsize=6.6, color=INK_2, linespacing=1.15)
# coverage annotation
fq = (ah.top_qcov.values >= 0.9).mean()
axB[1].set_xlim(0, 1.03)
axB[1].text(0.04, 0.95, "≥ 0.9: {:.1%}".format(fq), transform=axB[1].transAxes, ha="left", va="top",
            fontsize=6.6, color=INK_2)
# identity: highlight the exact-identity bar
n1 = int(hf[100])
axB[2].bar([1.0], [n1 / hf.max()], width=0.01, align="edge", color=B_COLS["fident"], alpha=0.85, lw=0.5,
           edgecolor=B_COLS["fident"], zorder=2)
axB[2].set_xlim(0.1, 1.035)
axB[2].set_xticks([0.2, 0.4, 0.6, 0.8, 1.0])
axB[2].text(0.04, 0.95, "dark bar = 1.000:\n{:,} ({:.1%})".format(n1, n1 / n_ah), transform=axB[2].transAxes,
            ha="left", va="top", fontsize=6.6, color=INK_2, linespacing=1.15)
fi = ah.top_fident.values
axB[2].text(0.04, 0.72, "< 0.5: {:.1%}".format((fi < 0.5).mean()), transform=axB[2].transAxes,
            ha="left", va="top", fontsize=6.6, color=INK_2)
panel_label(fig, axB[0], "B", dx_in=-0.58, dy_in=0.16)
axB[0].text(0, 1, ("Best nr hit of each authenticated ORF with a hit (n = {:,} of {:,}; "
                   "{:,} without a hit not shown)").format(n_ah, n_auth, n_anh),
            transform=axB[0].transAxes + mtransforms.ScaledTranslation(0.0, 0.10, fig.dpi_scale_trans),
            ha="left", va="bottom", fontsize=7.5, color=INK)

# ------------------------------------------------------------------ C
BIN_ORDER = ["no hit", "<0.50", "0.50–0.70", "0.70–0.90", "0.90–0.99", "0.99–<1.00", "1.000"]
edges_c = [-np.inf, 0.5, 0.7, 0.9, 0.99, 0.9995, np.inf]
pop["bin"] = pd.cut(pop.top_fident, edges_c, right=False, labels=BIN_ORDER[1:]).astype(object)
pop.loc[pop.top_fident.isna(), "bin"] = "no hit"
ec = sqrt_edges(1.0, 120)
rows_s, rows_h, ticklabs = [], [], []
ax = axC
hi = BIN_ORDER.index("1.000")
ax.axvspan(hi - 0.5, hi + 0.5, color=WASH, zorder=0, lw=0)
trC = mtransforms.blended_transform_factory(ax.transData, ax.transAxes)
for i, b in enumerate(BIN_ORDER):
    nn = {}
    for st, side, colr in [("passed", -1, BLUE), ("failed", 1, ORANGE)]:
        v = pop.loc[(pop.bin == b) & (pop.status == st), "CT5_1"].values
        nn[st] = len(v)
        h, zf = half_violin(ax, i, v, ec, side, colr, width=0.42)
        q = np.quantile(v, [0.25, 0.5, 0.75])
        tick(ax, i, q[1], side, 0.42, INK, 0.9)
        ax.plot([i + side * 0.05] * 2, [q[0], q[2]], color=INK_2, lw=0.8, zorder=3)
        f05 = (v > THR).mean()
        ax.text(i + side * 0.21, 1.015, "{:.1f}%".format(100 * f05), transform=trC, ha="center", va="bottom",
                fontsize=6.6, color=colr, fontweight="bold")
        rows_s.append({"identity_bin": b, "status": st, "n": len(v), "median": q[1], "q25": q[0], "q75": q[2],
                       "frac_gt_0.05": f05, "frac_gt_0.10": (v > 0.10).mean(), "frac_exact_zero": zf})
        for lo_, hi_, c_ in zip(ec[:-1], ec[1:], h):
            rows_h.append({"identity_bin": b, "status": st, "bin_lo": lo_, "bin_hi": hi_,
                           "count_nonzero_values": int(c_)})
    ticklabs.append("{}\n{:,}\n{:,}".format(b, nn["passed"], nn["failed"]))
ax.text(-0.5, 1.015, "% > 0.05:", transform=trC, ha="right", va="bottom", fontsize=6.6, color=INK_2)
ax.axhline(THR, color=INK_2, lw=0.7, ls=(0, (3, 2)), zorder=1)
icb = BIN_ORDER.index("0.70–0.90")
sqrt_y(ax, 1.0)
ax.set_xlim(-0.55, len(BIN_ORDER) - 0.45)
ax.set_ylabel("C→T at 5′ position 1, per ORF\n(square-root scale)")
despine(ax)
ax.set_xticks(range(len(BIN_ORDER)))
ax.set_xticklabels(ticklabs, fontsize=7)
ax.tick_params(axis="x", length=0, pad=3)
ax.text(-0.5, -0.058, "n passed\nn failed", transform=trC, ha="right", va="top", fontsize=7,
        color=INK_2, linespacing=1.2)
ax.set_xlabel("Identity of the best nr hit (bin)")
hC = [Patch(color=BLUE, label="Authenticated (passed; n = {:,})".format(nP)),
      Patch(color=ORANGE, label="Not authenticated (failed; n = {:,})".format(nF)),
      Line2D([], [], color=INK, lw=0.9, label="median"), Line2D([], [], color=INK_2, lw=0.8, label="IQR"),
      Line2D([], [], color=INK_2, lw=2.2, label="bar at 0: share with C→T = 0"),
      Line2D([], [], color=INK_2, lw=0.7, ls=(0, (3, 2)), label="0.05")]
fig.legend(handles=hC, loc="lower center", bbox_to_anchor=(0.53, 0.004), ncol=3, handlelength=1.6,
           columnspacing=1.6, labelspacing=0.35, borderaxespad=0.0)
panel_label(fig, axC, "C", dx_in=-0.58, dy_in=0.16)

fig.savefig(PNG_MAIN, dpi=DPI)
fig.savefig(OUTD + "/Figure_2.pdf")
fig.savefig(OUTD + "/Figure_2.png", dpi=DPI)
plt.close(fig)
print("wrote", PNG_MAIN)

clu.to_csv(OUTD + "/fig2A_data_cluster_curves.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(medrows).to_csv(OUTD + "/fig2A_data_medians.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(brows).to_csv(OUTD + "/fig2B_data_histograms.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(krows).to_csv(OUTD + "/fig2B_data_kde.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(rows_s).to_csv(OUTD + "/fig2C_data_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(rows_h).to_csv(OUTD + "/fig2C_data_violin_hist.tsv", sep="\t", index=False, float_format="%.6g")

if os.environ.get("FIG2_MAIN_ONLY"):   # development switch: skip the supplementary figures
    raise SystemExit(0)

# ================================================================== FigS: per-ORF violins
edges = sqrt_edges(1.0, 100)
qrows, hrows = [], []
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw=dict(wspace=0.06))
for col, (pref, ttl) in enumerate([("CT5", "5′ C→T substitutions"), ("GA3", "3′ G→A substitutions")]):
    ax = axs[col]
    for p in range(1, L + 1):
        x = p if col == 0 else (L + 1 - p)
        for st, side, colr in [("passed", -1, BLUE), ("failed", 1, ORANGE)]:
            v = pop.loc[pop.status == st, "%s_%d" % (pref, p)].dropna().values
            h, zf = half_violin(ax, x, v, edges, side, colr)
            q = np.quantile(v, [0.05, 0.25, 0.5, 0.75, 0.95])
            tick(ax, x, q[2], side, 0.42, INK, 0.7)
            ax.plot([x + side * 0.06] * 2, [q[1], q[3]], color=INK_2, lw=0.6, zorder=3)
            qrows.append({"profile": pref, "pos": p, "status": st, "n": len(v), "mean": v.mean(),
                          "q05": q[0], "q25": q[1], "median": q[2], "q75": q[3], "q95": q[4],
                          "frac_gt_0.05": (v > THR).mean(), "frac_exact_zero": zf})
            for lo_, hi_, c_ in zip(edges[:-1], edges[1:], h):
                hrows.append({"profile": pref, "pos": p, "status": st, "bin_lo": lo_, "bin_hi": hi_,
                              "count_nonzero_values": int(c_)})
    ax.axhline(THR, color=INK_2, lw=0.7, ls=(0, (3, 2)), zorder=1)
    sqrt_y(ax, 1.0, labels=(col == 0))
    ax.set_xlim(0.3, L + 0.7)
    despine(ax)
    ax.set_title(ttl)
    ax.tick_params(axis="x", length=2)
    ticks = [1, 5, 10, 15, 20, 25]
    if col == 0:
        ax.set_xticks(ticks); ax.set_xticklabels([str(v) for v in ticks])
        ax.set_xlabel("Position from the 5′ end of the read")
        ax.set_ylabel("Substitution frequency per ORF\n(square-root scale)")
    else:
        ax.set_xticks([L + 1 - v for v in ticks]); ax.set_xticklabels([str(v) for v in ticks])
        ax.set_xlabel("Position from the 3′ end of the read")
hS = [Patch(color=BLUE, label="Authenticated ORFs (passed; n = {:,})".format(nP)),
      Patch(color=ORANGE, label="Not authenticated (failed; n = {:,})".format(nF)),
      Line2D([], [], color=INK, lw=0.7, label="median"), Line2D([], [], color=INK_2, lw=0.6, label="IQR"),
      Line2D([], [], color=INK_2, lw=2.2, label="bar at 0: fraction of ORFs with frequency exactly 0"),
      Line2D([], [], color=INK_2, lw=0.7, ls=(0, (3, 2)), label="0.05 threshold")]
fig.legend(handles=hS, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, handlelength=1.6,
           columnspacing=1.4)
fig.savefig(SUPP + "/FigS_perorf_violins.png", dpi=DPI, bbox_inches="tight", pad_inches=0.04)
fig.savefig(OUTD + "/FigS_perorf_violins.pdf", bbox_inches="tight", pad_inches=0.04)
fig.savefig(OUTD + "/FigS_perorf_violins.png", dpi=DPI, bbox_inches="tight", pad_inches=0.04)
plt.close(fig)
pd.DataFrame(qrows).to_csv(OUTD + "/FigS_perorf_violins_data_quantiles.tsv", sep="\t", index=False,
                           float_format="%.6g")
pd.DataFrame(hrows).to_csv(OUTD + "/FigS_perorf_violins_data_violin_hist.tsv", sep="\t", index=False,
                           float_format="%.6g")
print("wrote FigS_perorf_violins")

# ================================================================== FigS: identity vs damage (copied)
for ext in ("png", "pdf"):
    shutil.copyfile(DRAFTS + "/fig2_identity_vs_damage." + ext, OUTD + "/FigS_identity_vs_damage_2d." + ext)
shutil.copyfile(DRAFTS + "/fig2_identity_vs_damage.png", SUPP + "/FigS_identity_vs_damage_2d.png")
shutil.copyfile(DRAFTS + "/fig2_identity_vs_damage_data.tsv", OUTD + "/FigS_identity_vs_damage_2d_data.tsv")
print("done")
