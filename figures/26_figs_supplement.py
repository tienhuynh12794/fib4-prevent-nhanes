import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import json, re, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FixedFormatter
plt.rcParams.update({'font.family': 'Liberation Sans', 'font.size': 8, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6,
                     'axes.edgecolor': '#3D3D3D', 'xtick.color': '#3D3D3D', 'pdf.fonttype': 42, 'svg.fonttype': 'none'})
NEG, POS, REF, INK, MUTE = '#1F3B5A', '#8E1F2F', '#5E5A55', '#111111', '#3D3D3D'
OUT = os.path.join(OUT_DIR, 'figsS') + os.sep; os.makedirs(OUT, exist_ok=True)
def p(s):
    m = re.match(r'\s*([\d.]+) \(([\d.]+)[–to ]+([\d.]+)\)', s); return tuple(float(x) for x in m.groups())
def logax(ax, lo, hi, ticks):
    ax.set_xscale('log'); ax.set_xlim(lo, hi)
    ax.xaxis.set_major_locator(FixedLocator(ticks)); ax.xaxis.set_major_formatter(FixedFormatter([f'{t:g}' for t in ticks]))
    ax.xaxis.set_minor_locator(NullLocator()); ax.axvline(1, color='#9A9A9A', lw=0.6, ls='--', zorder=0)
    for s in ['top', 'right', 'left']: ax.spines[s].set_visible(False)
    ax.tick_params(axis='y', length=0)
def draw(ax, y, e, l, h, col, mk='s', ms=4.2, lo=None, hi=None):
    l2, h2 = max(l, lo * 1.02), min(h, hi / 1.02)
    ax.plot([l2, h2], [y, y], color=col, lw=1.1, solid_capstyle='butt')
    ax.plot(e, y, mk, color=col, ms=ms, mec='white', mew=0.5, zorder=3)
    if l < lo: ax.annotate('', xy=(lo * 1.01, y), xytext=(lo * 1.25, y), arrowprops=dict(arrowstyle='->', color=col, lw=0.9))
    if h > hi: ax.annotate('', xy=(hi / 1.01, y), xytext=(hi / 1.25, y), arrowprops=dict(arrowstyle='->', color=col, lw=0.9))
def save(fig, name):
    for ext in ['pdf', 'png', 'tiff']:
        kw = {'dpi': 600} if ext != 'pdf' else {}
        if ext == 'tiff': kw['pil_kwargs'] = {'compression': 'tiff_lzw'}
        fig.savefig(OUT + name + '.' + ext, bbox_inches='tight', facecolor='white', **kw)

EM = {
 'Guideline-indicated adults': [
  ('Elevated NT-proBNP', [('Obesity', '2.48 (1.27 to 4.41)', '1.87 (0.74 to 3.91)', '0.53'), ('Women vs men', '4.05 (2.07 to 7.75)', '1.51 (0.73 to 2.97)', '0.028')]),
  ('Elevated hs-cTnT', [('Women vs men', '18.88 (2.71 to 103.37)', '4.13 (1.69 to 10.06)', '0.12')]),
  ('Either biomarker elevated', [('Obesity', '3.47 (1.89 to 5.98)', '2.12 (1.00 to 4.00)', '0.24'), ('Women vs men', '5.59 (2.75 to 10.60)', '1.69 (0.88 to 3.02)', '0.016')])],
 'All adults': [
  ('Elevated NT-proBNP', [('Obesity', '1.78 (1.18 to 2.68)', '2.08 (0.83 to 4.60)', '0.70'), ('Women vs men', '3.62 (2.20 to 5.40)', '1.44 (0.86 to 2.32)', '0.004')]),
  ('Elevated hs-cTnT', [('Obesity', '2.77 (1.23 to 6.27)', '2.67 (0.00 to 7.80)', '0.97'), ('Women vs men', '4.72 (1.66 to 17.78)', '1.83 (0.85 to 3.54)', '0.080')]),
  ('Either biomarker elevated', [('Obesity', '1.95 (1.30 to 2.94)', '2.32 (1.03 to 4.81)', '0.68'), ('Women vs men', '4.18 (2.55 to 6.50)', '1.44 (0.85 to 2.22)', '<0.001'), ('eGFR <60 mL/min/1.73 m²', '2.01 (1.35 to 2.98)', '2.38 (0.17 to 18.79)', '0.84')])]}
labs = ['Main analysis', 'Excluding heavy alcohol use', 'Excluding HBsAg or anti-HCV positive', 'Excluding AST or ALT >120 U/L',
        'Excluding platelets <150 × 10⁹/L', 'Excluding eGFR <60 mL/min/1.73 m²', 'Excluding all of the above']
SE = {'Guideline-indicated adults': {
 'Elevated NT-proBNP': ['2.17 (1.27 to 3.55)', '2.10 (1.18 to 3.58)', '2.27 (1.34 to 3.85)', '2.12 (1.28 to 3.36)', '2.23 (1.30 to 3.74)', '2.20 (1.27 to 3.54)', '2.43 (1.30 to 4.57)'],
 'Elevated hs-cTnT': ['6.89 (2.59 to 16.04)', '7.99 (3.05 to 20.92)', '6.78 (2.55 to 16.90)', '5.60 (2.41 to 12.70)', '6.56 (2.59 to 15.70)', '5.10 (2.17 to 10.68)', '5.04 (1.78 to 14.40)'],
 'Either biomarker elevated': ['2.75 (1.68 to 4.32)', '2.75 (1.74 to 4.22)', '2.81 (1.71 to 4.43)', '2.54 (1.59 to 3.93)', '2.88 (1.79 to 4.75)', '2.56 (1.51 to 4.13)', '2.88 (1.61 to 5.40)']},
 'All adults': {
 'Elevated NT-proBNP': ['1.88 (1.24 to 2.80)', '1.76 (1.14 to 2.62)', '1.80 (1.16 to 2.69)', '1.86 (1.28 to 2.73)', '1.91 (1.31 to 2.86)', '1.89 (1.22 to 2.79)', '1.80 (1.12 to 2.84)'],
 'Elevated hs-cTnT': ['2.77 (1.29 to 5.70)', '3.02 (1.33 to 7.18)', '2.50 (1.13 to 5.97)', '2.24 (1.17 to 4.06)', '2.64 (1.26 to 5.43)', '2.29 (1.10 to 4.46)', '1.80 (0.79 to 3.64)'],
 'Either biomarker elevated': ['2.06 (1.43 to 2.95)', '1.97 (1.32 to 2.92)', '1.97 (1.32 to 2.99)', '1.95 (1.31 to 2.77)', '2.10 (1.44 to 3.02)', '1.98 (1.34 to 2.95)', '1.88 (1.23 to 3.00)']}}

from matplotlib.patches import Rectangle
# ---------- Figure S1: grouped point-range by modifier ----------
MODS = [('Women vs men', 'Sex', ('Men', 'Women')), ('Obesity', 'Obesity', ('No', 'Yes')), ('eGFR <60 mL/min/1.73 m²', 'eGFR', ('≥60', '<60'))]
OUTS = ['Elevated NT-proBNP', 'Elevated hs-cTnT', 'Either biomarker elevated']
fig, axs = plt.subplots(2, 3, figsize=(7.2, 5.0))
for r, pop in enumerate(EM):
    d = {out: dict((m, (a, b, pi)) for m, a, b, pi in rows) for out, rows in EM[pop]}
    for c, out in enumerate(OUTS):
        ax = axs[r, c]; lo, hi = (0.25, 200) if c == 1 else (0.25, 25)
        ax.set_yscale('log'); ax.set_ylim(lo, hi)
        yt = [0.5, 1, 2, 5, 10, 20, 50, 100] if c == 1 else [0.5, 1, 2, 5, 10, 20]
        ax.yaxis.set_major_locator(FixedLocator(yt)); ax.yaxis.set_major_formatter(FixedFormatter([f'{t:g}' for t in yt])); ax.yaxis.set_minor_locator(NullLocator())
        ax.axhline(1, color='#9A9A9A', lw=0.6, ls='--', zorder=0)
        for g, (mk, glab, (l0, l1)) in enumerate(MODS):
            if mk in d.get(out, {}):
                a_, b_, pint = d[out][mk]
                for k, (v, col, m, fc) in enumerate([(a_, '#111111', 'o', '#111111'), (b_, '#111111', 'o', 'white')]):
                    e, l, h = p(v); x = g + (-0.15 if k == 0 else 0.15)
                    ax.plot([x, x], [max(l, lo * 1.05), min(h, hi / 1.05)], color=col, lw=0.9, zorder=2)
                    if l < lo: ax.plot(x, lo * 1.12, marker='v', color=col, ms=3.2, zorder=3)
                    if h > hi: ax.plot(x, hi / 1.12, marker='^', color=col, ms=3.2, zorder=3)
                    ax.plot(x, e, m, ms=4.6, mfc=fc, mec=col, mew=0.9, zorder=4)
                ax.text(g, 1.01, f'P = {pint}' if not pint.startswith('<') else f'P {pint}', ha='center', va='bottom', fontsize=6.6, transform=ax.get_xaxis_transform(),
                        fontweight='bold' if (pint.startswith('<') or float(pint) < 0.05) else 'normal', color=INK)
            else:
                ax.text(g, 1.0, 'n.e.', ha='center', va='center', fontsize=6.6, color='#8A8A8A',
                        bbox=dict(boxstyle='square,pad=0.15', fc='white', ec='none'))
        ax.set_xticks(range(3)); ax.set_xlim(-0.6, 2.6)
        ax.set_xticklabels([f'{gl}\n{a0} / {a1}' for _, gl, (a0, a1) in MODS], fontsize=6.6)
        ax.tick_params(axis='x', length=0)
        for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
        if r == 0: ax.set_title(out, fontsize=8, pad=15)
        if c == 0: ax.set_ylabel('Odds ratio for a positive FIB-4', fontsize=7)
    axs[r, 0].text(-0.36, 1.30 if r == 0 else 1.14, f'{"AB"[r]}  {pop}', transform=axs[r, 0].transAxes, fontsize=8.5, fontweight='bold', ha='left')
h1 = plt.Line2D([], [], color='#111111', marker='o', ms=4.6, lw=0.9, mfc='#111111', label='Men, no obesity or eGFR ≥60')
h2 = plt.Line2D([], [], color='#111111', marker='o', ms=4.6, lw=0.9, mfc='white', label='Women, obesity or eGFR <60')
fig.legend(handles=[h1, h2], loc='lower center', ncol=2, frameon=False, fontsize=7, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(h_pad=3.2, w_pad=1.0, rect=(0, 0.04, 1, 0.97))
save(fig, 'FigureS1_effect_modification'); plt.close(fig)

# ---------- Figure S2: forest (restored) ----------
def fmt(e, l, h): return f'{e:.2f} ({l:.2f}–{h:.2f})'
fig, axs = plt.subplots(1, 3, figsize=(8.6, 5.2), gridspec_kw={'width_ratios': [1.05, 1.2, 1.2], 'wspace': 0.62})
axl = axs[0]; axl.axis('off'); LO2, HI2 = 0.5, 30
rows = []; y = 0
for out in SE['All adults']:
    rows.append((y, out, 'h')); y -= 1
    for k, lb in enumerate(labs): rows.append((y, lb, k)); y -= 1
    y -= 0.6
for yy, t, k in rows:
    axl.text(1.0, yy, t, ha='right', va='center', fontsize=8 if k == 'h' else 7.2, fontweight='bold' if k == 'h' else 'normal', color=INK)
axl.set_ylim(y + 0.4, 0.8); axl.set_xlim(0, 1)
for c, (ax, pop) in enumerate(zip(axs[1:], SE)):
    yi = iter([r for r in rows if r[2] != 'h'])
    for out, vals in SE[pop].items():
        for k, v in enumerate(vals):
            yy = next(yi)[0]; e, l, h = p(v)
            draw(ax, yy, e, l, h, NEG if k == 0 else REF, mk='o' if k == 0 else 's', ms=5 if k == 0 else 3.6, lo=LO2, hi=HI2)
            ax.text(HI2 * 1.4, yy, fmt(e, l, h), va='center', ha='left', fontsize=6.8, color=INK, clip_on=False)
    ax.set_ylim(y + 0.4, 0.8); ax.set_yticks([])
    logax(ax, LO2, HI2, [0.5, 1, 2, 5, 10, 30])
    ax.set_xlabel('Odds ratio for a positive FIB-4 (95% CI)', fontsize=7.2)
    ax.set_title(f'{"AB"[c]}  {pop}', fontsize=8.5, fontweight='bold', loc='left', pad=6)
fig.subplots_adjust(left=0.02, right=0.88)
save(fig, 'FigureS2_sensitivity_exclusions'); plt.close(fig)

# ---------- Figure S4: forest (restored) ----------
C = json.load(open('components.json'))   # written by comp_fib4.py
pops = [('guideline', 'Guideline-indicated'), ('all', 'All adults'), ('hsi', 'MASLD')]
comps = [('AST', 'AST', POS), ('ALT', 'ALT', NEG), ('PLT', 'Platelet count', REF)]
fig, axs = plt.subplots(1, 3, figsize=(8.4, 3.4), gridspec_kw={'width_ratios': [0.55, 1.2, 1.2], 'wspace': 0.6})
axl = axs[0]; axl.axis('off')
rows = []; y = 0
for pk, pl in pops:
    rows.append((y, pl, 'h')); y -= 1
    for ck, cl, col in comps: rows.append((y, cl, (pk, ck, col))); y -= 1
    y -= 0.5
for yy, t, k in rows:
    axl.text(1.0 if k != 'h' else 0.0, yy, t, ha='right' if k != 'h' else 'left', va='center', fontsize=8 if k == 'h' else 7.5,
             fontweight='bold' if k == 'h' else 'normal', color=INK)
axl.set_ylim(y + 0.3, 0.7); axl.set_xlim(0, 1)
for c, (ax, (yk, ttl, lo, hi, tk)) in enumerate(zip(axs[1:], [('bnp_hi', 'Elevated NT-proBNP', 0.25, 4, [0.25, 0.5, 1, 2, 4]),
                                                            ('tnt_hi', 'Elevated hs-cTnT', 0.1, 10, [0.1, 0.25, 0.5, 1, 2, 5, 10])])):
    for yy, t, k in rows:
        if k == 'h': continue
        pk, ck, col = k; e, l, h = p(C[f'{pk}_{yk}']['components'][ck])
        draw(ax, yy, e, l, h, col, mk='s', ms=4.4, lo=lo, hi=hi)
        ax.text(hi * 1.3, yy, fmt(e, l, h), va='center', ha='left', fontsize=6.8, color=INK, clip_on=False)
    ax.set_ylim(y + 0.3, 0.7); ax.set_yticks([])
    logax(ax, lo, hi, tk)
    ax.set_xlabel('Odds ratio per 1 SD (95% CI)', fontsize=7.2)
    ax.set_title(f'{"AB"[c]}  {ttl}', fontsize=8.5, fontweight='bold', loc='left', pad=6)
    ax.text(0.03, -0.24, '← lower odds', transform=ax.transAxes, fontsize=6.5, color=MUTE, ha='left')
    ax.text(0.97, -0.24, 'higher odds →', transform=ax.transAxes, fontsize=6.5, color=MUTE, ha='right')
fig.subplots_adjust(left=0.02, right=0.88)
save(fig, 'FigureS4_FIB4_components'); plt.close(fig)
print('ok')
