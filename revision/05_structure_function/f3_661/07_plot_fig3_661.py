#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""f3_661, step 7: draft Fig. 3 for the 661-sequence set.

Copied from S2_selection_rerun/f3_663/scripts/07_plot_fig3_663.py (session 2) on 2026-12-20; file, version and log
names carry TAG (= 661) instead of 663, and the DRAFT note gives the set and the number of representatives from the
data instead of the literals 663 / 440; nothing else changed.
Session-2 header: draft Fig. 3 for the 663-sequence set, layout and style of F3_recompute/scripts/04_plot_fig3.py
(panel functions joint / hexpanel / barpanel imported verbatim from fig3_panels_core.py).

Differences to 04's build(): panel A right (reference vs ancient pLDDT) plots only points with a reference pLDDT
(2 of the 440 have none: best-hit target no longer in AFDB) and says so; panel C carries a PROVISIONAL note while
the eggNOG annotation of the 17 newly folded sequences is pending.
Outputs (figures/): fig3_661<SUF>.png/.pdf, fig3_661_annotated<SUF>.png/.pdf (dashed = original Fig. 3C values).
Run: nice -n 19 ionice -c 3 python3 -I 07_plot_fig3_661.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f3common import *
from fig3_panels_core import *          # plt, np, pd, sns, GridSpec..., RED, BLUE, HI, LO, CLASS_*, FS, joint, hexpanel, barpanel

say = Logger(f'07_plot_fig3_{TAG}.log')
say(EGG_STATE)
C = pd.read_csv(OUT + f'fig3AB_points_{TAG}.tsv', sep='\t')
K = pd.read_csv(OUT + f'fig3C_data_{TAG}{SUF}.tsv', sep='\t')
C['tm_label'] = np.where(C.qtmscore >= 0.8, HI, LO)
PROV = '' if EGG17_PRESENT else (f'PROVISIONAL: KOs from {EXPECT["n_first"]} of {TAG} sequences (eggNOG of the 17 newly folded '
                                 'sequences pending)')


def build(df, kdata, title_note, fn, compare=None):
    fig = plt.figure(figsize=(11, 15.5))
    outer = GridSpec(3, 1, height_ratios=[1.05, 1.0, 1.0], hspace=0.28, left=0.07, right=0.97, top=0.97, bottom=0.05)
    rowA = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.3)
    n = len(df)
    both = int(((df.qplddt >= 90) & (df.qptm >= 0.8)).sum())
    joint(fig, rowA[0], df, 'qplddt', 'qptm', 'assembled protein model av. pLDDT',
          'assembled protein model pTM score', (0, 105), (0, 1.02), np.arange(0, 101, 20),
          np.linspace(0, 1, 11), 0.8, 90, 'upper left',
          f'n = {n:,}\npLDDT ≥ 90 and pTM ≥ 0.8:\n{both:,} ({100 * both / n:.1f}%)')
    dt = df[df.tplddt.notna()]
    both2 = int(((df.qplddt >= 90) & (df.qtmscore >= 0.8)).sum())
    joint(fig, rowA[1], dt, 'tplddt', 'qplddt', 'AlphaFold DB reference model av. pLDDT',
          'assembled protein model av. pLDDT', (0, 105), (0, 105),
          np.arange(0, 101, 20), [0, 20, 40, 60, 80, 90, 100], 90, 90, 'lower left',
          f'n = {len(dt):,} with reference pLDDT (of {n:,})\npLDDT ≥ 90 and TM ≥ 0.8:\n'
          f'{both2:,} of {n:,} ({100 * both2 / n:.1f}%)')
    rowB = GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], width_ratios=[1, 0.035, 1.05], wspace=0.08)
    axb = fig.add_subplot(rowB[0]); caxb = fig.add_subplot(rowB[1])
    hexpanel(axb, caxb, df)
    rowC = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], width_ratios=[1, 0.6], wspace=0.0)
    axc = fig.add_subplot(rowC[0])
    barpanel(axc, kdata, compare)
    axc.set_position([0.45, axc.get_position().y0, 0.33, axc.get_position().height])
    for lab, yy in (('A)', 0.985), ('B)', 0.655), ('C)', 0.33)):
        fig.text(0.01, yy, lab, fontsize=FS + 10, va='top')
    if PROV:
        fig.text(0.07, 0.325, PROV, ha='left', va='top', fontsize=FS - 2, color='#b2182b', fontweight='bold')
    if title_note:
        fig.text(0.99, 0.995, title_note, ha='right', va='top', fontsize=FS - 3, color='#555555')
    for ext in ('png', 'pdf'):
        fig.savefig(fn + '.' + ext, dpi=300 if ext == 'png' else None)
    plt.close(fig)
    say('wrote', fn + '.png/.pdf')


Kn = K[K.version == f'new{TAG}']
Ko = K[K.version == 'original']
say('panel A/B points', len(C), '| with tplddt', int(C.tplddt.notna().sum()), '| panel C bars', len(Kn))
build(C, Kn, f'DRAFT: {TAG}-sequence set ({len(C)} methanogen-list representatives with an AFDB hit)', FIGD + f'fig3_{TAG}{SUF}')
build(C, Kn, f'DRAFT: {TAG}-sequence set; dashed outlines in C = original values (2,004 sequences); bars of the '
             'original figure that fell to 0 are not shown', FIGD + f'fig3_{TAG}_annotated{SUF}', compare=Ko)
say('done')
