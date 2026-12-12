import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
import json, os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
W0 = OUT_DIR
R = json.load(open(os.path.join(W0, 'res', 'R01_burden.json')))['3_curves']
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.linewidth': 0.8})
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.4), dpi=600, facecolor='white')
for ax, y, lab, yl in zip(axs, ['bnp_hi', 'any_hi'], ['A', 'B'], ['Elevated NT-proBNP detected (%)', 'Either elevated marker detected (%)']):
    C = R[y]
    ax.plot(C['thr_tested']['est'], C['thr_det']['est'], color='#1f4e79', lw=1.6, label='Lower PREVENT-HF threshold (1.0% to 10.0%)')
    ax.plot(C['age_tested']['est'], C['age_det']['est'], color='#c55a11', lw=1.6, ls='--', label='5% threshold plus age cut-off (30 to 80 y)')
    ax.plot(C['f4_tested']['est'], C['f4_det']['est'], color='#548235', lw=1.4, ls=':', label='5% threshold plus FIB-4 cut-off (0.5 to 6.0)')
    p = C['points']['est']
    ax.scatter([p[0]], [p[1]], marker='s', s=26, color='black', zorder=5, label='5% threshold alone')
    ax.scatter([p[2]], [p[3]], marker='*', s=90, color='#c00000', zorder=6, label='5% threshold plus FIB-4 (1.3; 2.0 at 65 y+)')
    ax.scatter([p[4]], [p[5]], marker='D', s=24, color='#7030a0', zorder=5, label='5% threshold plus FIB-4 2.67 or more')
    ax.set_xlim(15, 75); ax.set_ylim(30, 100)
    ax.set_xlabel('Adults tested (%)'); ax.set_ylabel(yl)
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
    ax.text(-0.16, 1.04, lab, transform=ax.transAxes, fontsize=11, fontweight='bold')
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=2, frameon=False, fontsize=7)
fig.tight_layout(rect=[0, 0.15, 1, 1])
out = os.path.join(W0, 'res')
fig.savefig(os.path.join(out, 'FigR1_burden_curve.png'), dpi=600, facecolor='white')
fig.savefig(os.path.join(out, 'FigR1_burden_curve.tiff'), dpi=600, facecolor='white', pil_kwargs={'compression': 'tiff_lzw'})
