# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""Verbatim copy of the style constants and panel functions of F3_recompute/scripts/04_plot_fig3.py
(lines 13-20 imports, 24-30 constants, 39-106 joint / hexpanel / barpanel). Extracted with sed, not edited."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
import numpy as np
import pandas as pd
import seaborn as sns
RED, BLUE = '#d62728', '#1f4fd6'                       # validated pair (dataviz validator: all checks pass)
HI, LO = 'TM ≥ 0.8', 'TM < 0.8'
CLASS_COL = {'Methane metabolism': '#4878d0', 'ATP synthesis': '#d9771f', 'Carbon fixation': '#2a9d8f',
             'Nitrogen metabolism': '#c44e52', 'Sulfur metabolism': '#7f67c2'}   # validated, all checks pass
CLASS_ORDER = list(CLASS_COL)
FS = 12
plt.rcParams.update({'font.size': FS, 'axes.linewidth': 0.8, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})
def joint(fig, spec, df, x, y, xlabel, ylabel, xlim, ylim, xticks, yticks, hline, vline, legend_loc, note):
    gs = GridSpecFromSubplotSpec(2, 2, subplot_spec=spec, width_ratios=[5, 1], height_ratios=[1, 5],
                                 wspace=0.04, hspace=0.04)
    ax = fig.add_subplot(gs[1, 0]); mx = fig.add_subplot(gs[0, 0], sharex=ax); my = fig.add_subplot(gs[1, 1], sharey=ax)
    for lab, col in ((HI, RED), (LO, BLUE)):          # minority class drawn last so it stays visible
        s = df[df.tm_label == lab]
        ax.scatter(s[x], s[y], s=4, c=col, lw=0, label=f'{lab} (n = {len(s):,})', rasterized=True)
    pal = {HI: RED, LO: BLUE}
    sns.kdeplot(data=df, x=x, hue='tm_label', hue_order=[HI, LO], palette=pal, fill=True, common_norm=True,
                legend=False, ax=mx, linewidth=1, alpha=0.25, cut=0)
    sns.kdeplot(data=df, y=y, hue='tm_label', hue_order=[HI, LO], palette=pal, fill=True, common_norm=True,
                legend=False, ax=my, linewidth=1, alpha=0.25, cut=0)
    for a in (mx, my):
        a.set_axis_off()
    ax.axhline(hline, color='grey', ls='--', lw=1.2, alpha=0.6)
    ax.axvline(vline, color='grey', ls='--', lw=1.2, alpha=0.6)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_xticks(xticks); ax.set_yticks(yticks)
    ax.set_xlabel(xlabel, fontsize=FS + 1); ax.set_ylabel(ylabel, fontsize=FS + 1)
    leg = ax.legend(title='TM score alignment', loc=legend_loc, markerscale=3, fontsize=FS - 1, title_fontsize=FS - 1,
                    frameon=True)
    # counts go into the empty left part of the top marginal, so they never cover data
    mx.text(0.0, 0.95, note, transform=mx.transAxes, fontsize=FS - 2, va='top', ha='left', color='#333333')
    ax.text(vline + 1, ylim[0] + 0.01 * (ylim[1] - ylim[0]), str(vline), fontsize=FS - 3, color='#555555',
            ha='left', va='bottom')
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    return ax


def hexpanel(ax, cax, df):
    cmap = mcolors.LinearSegmentedColormap.from_list('b', plt.cm.Blues(np.linspace(0.3, 1.0, 256)))
    hb = ax.hexbin(df.fident, df.qtmscore, gridsize=30, cmap=cmap, mincnt=1, edgecolors='none')
    cb = plt.colorbar(hb, cax=cax); cb.set_label('Counts', fontsize=FS + 1)
    ax.axhline(0.8, color='grey', ls='--', lw=1.2, alpha=0.8)
    ax.set_xlabel('Sequence identity (Foldseek, amino acid)', fontsize=FS + 1)
    ax.set_ylabel('TM score (query-normalized)', fontsize=FS + 1)
    ax.grid(axis='y', ls=':', lw=0.6, alpha=0.6)
    n = len(df); hi = int((df.qtmscore >= 0.8).sum()); low = int(((df.fident < 0.4) & (df.qtmscore >= 0.8)).sum())
    ax.text(0.98, 0.03, f'n = {n:,}\nTM ≥ 0.8: {hi:,} ({100 * hi / n:.1f}%)\nidentity < 0.4 and TM ≥ 0.8: {low}',
            transform=ax.transAxes, ha='right', va='bottom', fontsize=FS - 2, color='#333333')


def barpanel(ax, k, compare=None):
    k = k.copy()
    k['cls_rank'] = k.pathway_class.map({c: i for i, c in enumerate(CLASS_ORDER)})
    k = k.sort_values(['cls_rank', 'completeness'], ascending=[True, False]).reset_index(drop=True)
    y = np.arange(len(k))
    ax.barh(y, k.completeness, height=0.8, color=k.pathway_class.map(CLASS_COL), edgecolor='white', linewidth=1)
    if compare is not None:
        cm = compare.set_index('module').completeness
        for yi, r in zip(y, k.itertuples()):
            ov = cm.get(r.module, np.nan)
            if not np.isnan(ov) and abs(ov - r.completeness) > 0.005:
                ax.barh(yi, ov, height=0.8, fill=False, edgecolor='#333333', linewidth=1, ls='--')
                ax.text(max(ov, r.completeness) + 1, yi, f'{ov:.1f} → {r.completeness:.1f}', va='center',
                        fontsize=FS - 3, color='#333333')
    ax.set_yticks(y); ax.set_yticklabels(k.pathwayShort, fontsize=FS - 1)
    ax.set_xlim(0, 100); ax.set_xlabel('Completeness (%)', fontsize=FS)
    ax.tick_params(axis='x', labelsize=FS - 1)
    prev = None
    for yi, c in zip(y, k.pathway_class):
        if prev is not None and c != prev:
            ax.axhline(yi - 0.5, color='#999999', lw=0.6)
        prev = c
    handles = [plt.Rectangle((0, 0), 1, 1, color=CLASS_COL[c]) for c in CLASS_ORDER]
    ax.legend(handles, CLASS_ORDER, title='Energy Metabolism', bbox_to_anchor=(1.02, 1), loc='upper left',
              fontsize=FS - 1, title_fontsize=FS - 1)
    ax.set_ylim(-0.6, len(k) - 0.4)
