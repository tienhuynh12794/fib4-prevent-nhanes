import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import json, sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
RES = sys.argv[1] if len(sys.argv) > 1 else OUT_DIR; OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(OUT_DIR, 'figures'); os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.family': 'Liberation Sans', 'font.size': 9, 'axes.linewidth': 0.8, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#111111',
    'xtick.color': '#111111', 'ytick.color': '#111111', 'text.color': '#111111', 'pdf.fonttype': 42, 'svg.fonttype': 'none'})
NEG, POS, REF, MUTE = '#1F3B5A', '#8E1F2F', '#5E5A55', '#3D3D3D'
C = json.load(open(f'{RES}/fig2_curves.json'))
MM = 1 / 25.4
fig = plt.figure(figsize=(180 * MM, 98 * MM))
panels = [('initiation', 'Statin initiation', 'PREVENT-ASCVD 3% to <5%', '5% to <10%', 3, [0, 1, 2, 3]),
          ('intensification', 'Statin intensification', 'PREVENT-ASCVD 5% to <10%', '≥10%', 18, [0, 5, 10, 15])]
for k, (key, title, low, high, ymax, yt) in enumerate(panels):
    x0 = 0.11 + k * 0.50
    ax = fig.add_axes([x0, 0.40, 0.30, 0.48])
    d = C[key]; g = np.array(d['grid'])
    grp = [('neg', NEG, '-', 'FIB-4 −'), ('pos', POS, '-', 'FIB-4 +'), ('ref', REF, (0, (4, 2)), 'Next tier')]
    for gk, col, ls, lab in grp:
        e, lo, hi = map(np.array, (d[gk]['est'], d[gk]['lo'], d[gk]['hi']))
        ax.step(g, e, where='post', color=col, lw=2.0 if gk != 'ref' else 1.8, ls=ls)
    ax.set_xlim(0, 10); ax.set_ylim(0, ymax)
    ax.xaxis.set_major_locator(FixedLocator([0, 2, 4, 6, 8, 10])); ax.yaxis.set_major_locator(FixedLocator(yt))
    ax.set_xlabel('Years since examination'); 
    if k == 0: ax.set_ylabel('Cardiovascular death (%)')
    ax.text(-0.02, 1.10, 'AB'[k], transform=ax.transAxes, fontsize=10, fontweight='bold', ha='right', va='bottom')
    ax.text(0.0, 1.10, title, transform=ax.transAxes, fontsize=9.5, fontweight='bold', va='bottom')
    ax.text(0.0, 1.02, f'{low} vs {high}', transform=ax.transAxes, fontsize=8.5, color=MUTE, va='bottom')
    # direct labels at 10 years, spread to avoid overlap
    ends = sorted([(d[gk]['est'][-1], gk, col, lab) for gk, col, _, lab in grp])
    ypos = []; gap = ymax * 0.075
    for v, *_ in ends:
        y = v if not ypos else max(v, ypos[-1] + gap); ypos.append(y)
    if ypos[-1] > ymax * 0.97:
        shift = ypos[-1] - ymax * 0.97; ypos = [y - shift for y in ypos]
        for i in range(1, len(ypos)): ypos[i] = max(ypos[i], ypos[i-1] + gap)
    for (v, gk, col, lab), y in zip(ends, ypos):
        ax.annotate(f'{v:.1f}%  {lab}', xy=(10, v), xytext=(10.25, y), fontsize=8.5, color=col, va='center', ha='left',
                    fontweight='bold', annotation_clip=False,
                    arrowprops=dict(arrowstyle='-', color=col, lw=0.5, shrinkA=0, shrinkB=0) if abs(y - v) > gap * 0.3 else None)
    # number at risk
    yy = 0.235; fig.text(x0 - 0.025, yy + 0.05, 'No. at risk', fontsize=8.5, fontweight='bold', ha='right')
    for r, (gk, col, _, lab) in enumerate(grp):
        y = yy - r * 0.05
        fig.text(x0 - 0.025, y, {'neg': 'FIB-4 −', 'pos': 'FIB-4 +', 'ref': 'Next tier'}[gk], fontsize=8.5, color=col, ha='right', va='center', fontweight='bold')
        for j, t in enumerate([0, 2, 4, 6, 8, 10]):
            fig.text(x0 + 0.30 * t / 10, y, f"{d[gk]['risk'][j]}", fontsize=8.5, ha='center', va='center')
for ext in ('pdf', 'png', 'tiff'):
    kw = {} if ext == 'pdf' else {'dpi': 600}
    if ext == 'tiff': kw['pil_kwargs'] = {'compression': 'tiff_lzw'}
    fig.savefig(f'{OUT}/Figure2_statin_decisions.{ext}', bbox_inches='tight', **kw)
