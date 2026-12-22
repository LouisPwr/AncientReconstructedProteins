#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
"""f3_661, step 9: the manuscript version of Fig. 3 (decision D4).

Copied from S2_selection_rerun/f3_663/scripts/09_fig3_manuscript.py (session 2) on 2026-12-20; input and log names
carry TAG (= 661) instead of 663; nothing else changed. The figure is written to OUT/figures/ only (not installed).
Session-2 header:
Same panels and data as 07_plot_fig3_663.py (plain version, no dashed original-value outlines), with two changes:
no DRAFT title note, and panel B's x-range fixed to that of the original figure (0.07-1.0; the 440 identities
range 0.115-0.957, so no point is cut). Requires the final eggNOG state (refuses to run on provisional data).
Output: figures/Figure_3_manuscript.png (300 dpi) and .pdf
Run: nice -n 19 ionice -c 3 python3 -I 09_fig3_manuscript.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f3common import *
from fig3_panels_core import *

say = Logger(f'09_fig3_manuscript_{TAG}.log')
say(EGG_STATE)
if not EGG17_PRESENT:
    sys.exit('eggNOG annotation of the 17 not present: refusing to draw the manuscript figure from provisional data')
C = pd.read_csv(OUT + f'fig3AB_points_{TAG}.tsv', sep='\t')
K = pd.read_csv(OUT + f'fig3C_data_{TAG}.tsv', sep='\t')
C['tm_label'] = np.where(C.qtmscore >= 0.8, HI, LO)
assert C.fident.min() > 0.07 and C.fident.max() <= 1.0, 'identity outside the fixed panel-B range'

fig = plt.figure(figsize=(11, 15.5))
outer = GridSpec(3, 1, height_ratios=[1.05, 1.0, 1.0], hspace=0.28, left=0.07, right=0.97, top=0.97, bottom=0.05)
rowA = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], wspace=0.3)
df = C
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
axb.set_xlim(0.07, 1.0)
rowC = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], width_ratios=[1, 0.6], wspace=0.0)
axc = fig.add_subplot(rowC[0])
Kn = K[K.version == f'new{TAG}']
barpanel(axc, Kn, None)
axc.set_position([0.45, axc.get_position().y0, 0.33, axc.get_position().height])
for lab, yy in (('A)', 0.985), ('B)', 0.655), ('C)', 0.33)):
    fig.text(0.01, yy, lab, fontsize=FS + 10, va='top')
fn = FIGD + 'Figure_3_manuscript'
for ext in ('png', 'pdf'):
    fig.savefig(fn + '.' + ext, dpi=300 if ext == 'png' else None)
plt.close(fig)
say('panel A/B points', n, '| with tplddt', len(dt), '| panel C bars', len(Kn), '| both(pLDDT,pTM)', both,
    '| both(pLDDT,TM)', both2)
say('wrote', fn + '.png/.pdf')
