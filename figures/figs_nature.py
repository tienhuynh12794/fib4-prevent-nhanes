import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
# Nature-style figures (muted palette) for the FIB-4 / PREVENT manuscript.
# Usage: python3 figs_nature.py [<results_dir> [<out_dir>]]  (absolute paths; default: OUT_DIR and OUT_DIR/figures)
import json, re, sys, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
import matplotlib.transforms as mt

RES = sys.argv[1] if len(sys.argv) > 1 else OUT_DIR; OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(OUT_DIR, 'figures'); os.makedirs(OUT, exist_ok=True); os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({
    'font.family': 'Liberation Sans', 'font.size': 8, 'axes.labelsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'xtick.direction': 'out', 'ytick.direction': 'out', 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.edgecolor': '#111111', 'xtick.color': '#111111', 'ytick.color': '#111111', 'text.color': '#111111',
    'axes.labelcolor': '#1F1F1F', 'pdf.fonttype': 42, 'svg.fonttype': 'none', 'legend.frameon': False})
# muted palette: slate blue = PREVENT only / FIB-4 negative; burgundy = FIB-4 positive / FIB-4 used; warm grey = reference tier
NEG, POS, REF, INK, MUTE, OCHRE = '#1F3B5A', '#8E1F2F', '#5E5A55', '#111111', '#3D3D3D', '#9C7A3C'
POPS = [('guideline', 'Guideline-indicated', 's', INK, INK), ('all', 'All adults', 's', '#7A7A7A', '#7A7A7A'),
        ('hsi', 'MASLD', 's', 'white', INK)]
MM = 1 / 25.4; W2 = 180 * MM; W1 = 89 * MM

R = json.load(open(f'{RES}/v2_results.json')); F = json.load(open(f'{RES}/firth_results.json'))
G = json.load(open(f'{RES}/gradient.json'))

def pr(s):
    m = re.match(r'\s*(-?[\d.]+) \((-?[\d.]+)–(-?[\d.]+)\)', s); return tuple(float(x) for x in m.groups())
def num(v, dg=2): return f'{v:.{dg}f}'.replace('-', '−')
def save(fig, name):
    for ext in ('pdf', 'png', 'tiff'):
        kw = {'dpi': 600} if ext != 'pdf' else {}
        if ext == 'tiff': kw['pil_kwargs'] = {'compression': 'tiff_lzw'}
        fig.savefig(f'{OUT}/{name}.{ext}', bbox_inches='tight', **kw)
    plt.close(fig)
def letter(ax, s, x=-0.02, y=1.02, fig=None):
    (fig or ax.figure).text(x, y, s, transform=ax.transAxes if fig is None else fig.transFigure,
                            fontsize=10, fontweight='bold', va='bottom', ha='right')

def forest(ax, rows, xlim, xticks, xlabel, ref=1.0, cols=('', ''), c1=0.70, c2=0.82, log=True, dg=2, labx=-0.03):
    """rows: (label, est, lo, hi, text, is_header, pop_key)"""
    T = mt.blended_transform_factory(ax.figure.transFigure, ax.transData)
    n = len(rows); y = np.arange(n)[::-1]
    if log: ax.set_xscale('log')
    ax.set_xlim(*xlim); ax.set_ylim(-0.8, n - 0.2)
    ax.axvline(ref, color='#9A9A9A', lw=0.6, ls=(0, (3, 2)), zorder=0)
    sty = {k: (m, fc, ec) for k, _, m, fc, ec in POPS}
    for yi, r in zip(y, rows):
        lab, est, lo, hi, txt, hdr, pk = r
        ax.text(labx, yi, lab, transform=ax.get_yaxis_transform(), ha='right', va='center',
                fontweight='bold' if hdr else 'normal')
        if hdr or est is None: continue
        m, fc, ec = sty.get(pk, ('s', INK, INK))
        lo_, hi_ = max(lo, xlim[0]), min(hi, xlim[1])
        ax.plot([lo_, hi_], [yi, yi], color=ec if fc != 'white' else INK, lw=0.9, solid_capstyle='butt')
        if hi > xlim[1]:
            ax.annotate('', xy=(xlim[1], yi), xytext=(xlim[1] * 0.75 if log else xlim[1] - 1, yi),
                        arrowprops=dict(arrowstyle='-|>', color=ec, lw=0.9, mutation_scale=6))
        if lo < xlim[0]:
            ax.annotate('', xy=(xlim[0], yi), xytext=(xlim[0] / 0.75 if log else xlim[0] + 1, yi),
                        arrowprops=dict(arrowstyle='-|>', color=ec, lw=0.9, mutation_scale=6))
        ax.plot(est, yi, m, ms=4.6, mfc=fc, mec=ec, mew=0.9, zorder=3)
        ax.text(c1, yi, txt, transform=T, ha='left', va='center', color=INK)
        ax.text(c2, yi, f'{num(est, dg)} ({num(lo, dg)} to {num(hi, dg)})', transform=T, ha='left', va='center')
    ax.text(c1, n - 0.2, cols[0], transform=T, ha='left', va='bottom', fontweight='bold')
    ax.text(c2, n - 0.2, cols[1], transform=T, ha='left', va='bottom', fontweight='bold')
    ax.set_yticks([]); ax.spines['left'].set_visible(False)
    ax.xaxis.set_major_locator(FixedLocator(xticks)); ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: f'{v:g}'.replace('-', '−'))); ax.set_xlabel(xlabel)

def pop_key(fig, x, y, gaps=(0.0, 0.17, 0.30)):
    for g, (_, lab, m, fc, ec) in zip(gaps, POPS):
        fig.add_artist(plt.Line2D([x + g], [y], marker=m, ms=4.6, mfc=fc, mec=ec, mew=0.9, ls='', transform=fig.transFigure))
        fig.text(x + g + 0.012, y, lab, va='center', fontsize=8)

# ---------------- Figure 2: statin decisions (10-year CVD death) ----------------
dec = [('initiation', 'Statin initiation', '3% to <5%', '5% to <10%'), ('intensification', 'Statin intensification', '5% to <10%', '≥10%')]
fig, axs = plt.subplots(1, 2, figsize=(W2, 3.0 * 1.0), sharey=True, gridspec_kw={'wspace': 0.12})
fig.subplots_adjust(left=0.08, right=0.99, bottom=0.30, top=0.86)
for ax, (k, title, lo, hi), L in zip(axs, dec, 'AB'):
    d = R['dp1'][f'guideline_{k}']; c = [pr(s) for s in d['cif']]
    dth = d.get('deaths10', d['deaths'])
    grp = [(f'FIB-4 negative', NEG, c[0], d['n'][0], dth[0]), (f'FIB-4 positive', POS, c[1], d['n'][1], dth[1]),
           (f'All', REF, c[2], d['n'][2], dth[2])]
    xs = [0, 1, 2.35]
    ax.plot([-0.5, 2.0], [c[2][0], c[2][0]], color=REF, lw=0.6, ls=(0, (3, 2)), zorder=0)
    ax.text(-0.45, c[2][0] + 0.25, f'Next tier {c[2][0]:.1f}%', color=MUTE, fontsize=7.5, va='bottom')
    for x, (lab, col, (e, l, h), nn, dd) in zip(xs, grp):
        ax.plot([x, x], [l, h], color=col, lw=1.4, solid_capstyle='butt')
        ax.plot(x, e, 's', ms=6.5, mfc=col, mec='white', mew=0.8, zorder=3)
        ax.text(x + 0.13, e, f'{e:.1f}', color=col, fontweight='bold', va='center', ha='left', fontsize=8) if x < 2 else ax.text(x + 0.13, h, f'{e:.1f}', color=col, fontweight='bold', va='top', ha='left', fontsize=8)
        ax.text(x, -1.4, lab, ha='center', va='top', fontsize=8, clip_on=False, color=INK)
        ax.text(x, -3.0, f'{dd} / {nn:,}'.replace(',', ' '), ha='center', va='top', fontsize=7.5, clip_on=False, color=MUTE)
    ax.text(0.5, -4.7, f'PREVENT-ASCVD {lo}', ha='center', va='top', fontsize=8, color=INK, clip_on=False, fontweight='bold')
    ax.text(2.35, -4.7, f'{hi}', ha='center', va='top', fontsize=8, color=INK, clip_on=False, fontweight='bold')
    ax.plot([-0.3, 1.3], [-4.45, -4.45], color='#BBBBBB', lw=0.6, clip_on=False)
    ax.set_xlim(-0.55, 2.85); ax.set_xticks([]); ax.spines['bottom'].set_visible(False)
    ax.set_title(title, loc='left', fontsize=8.5, fontweight='bold', pad=6)
    letter(ax, L, x=-0.04, y=1.03)
axs[0].set_ylim(0, 17); axs[0].yaxis.set_major_locator(FixedLocator([0, 5, 10, 15]))
axs[0].set_ylabel('10-year cardiovascular death (%)')
axs[0].text(-0.62, -3.0, 'Deaths ≤10 y / n', ha='right', va='top', fontsize=7.5, color=MUTE, clip_on=False)
save(fig, 'Figure2_statin_decisions')

# ---------------- Figure 3: biomarkers below the gate ----------------
outs = [('bnp_hi', 'Elevated NT-proBNP'), ('tnt_hi', 'Elevated hs-cTnT'), ('any_hi', 'Either biomarker elevated')]
fig = plt.figure(figsize=(W2, 5.9))
ax = fig.add_axes([0.37, 0.43, 0.24, 0.50]); rows = []
for y, lab in outs:
    rows.append((lab, None, None, None, '', True, None))
    for pk, pl, *_ in POPS:
        d = R['dp2'][f'{pk}_{y}']; e, l, h = pr(d['or_hf'])
        rows.append(('   ' + pl, e, l, h, f"{d['below_n_pos']} / {d['below_y_pos']}", False, pk))
forest(ax, rows, (0.3, 30), [0.3, 1, 3, 10, 30], 'Odds ratio, FIB-4 positive vs negative',
       cols=('FIB-4 positive,\nn / elevated', 'Odds ratio (95% CI)'), c1=0.66, c2=0.80)
fig.text(0.02, 0.955, 'A', fontsize=10, fontweight='bold')
ax = fig.add_axes([0.37, 0.07, 0.40, 0.26])
for y, col, lab, dy in [('bnp_hi', NEG, 'NT-proBNP', 0), ('tnt_hi', POS, 'hs-cTnT', 0)]:
    s = R['spline'][f'guideline_{y}']; x = np.array(s['fib4'])
    ax.fill_between(x, s['lo'], s['hi'], color=col, alpha=0.12, lw=0)
    ax.plot(x, s['or'], color=col, lw=1.4)
    pv = '< 0.001' if s['p_overall'] < 0.001 else f"= {s['p_overall']:.3f}"
    ax.text(x[-1] + 0.05, s['or'][-1], f"{lab}\nP {pv}", color=col, fontsize=7.5, va='center', ha='left', fontweight='bold')
ax.set_yscale('log'); ax.axhline(1, color='#9A9A9A', lw=0.6, ls=(0, (3, 2)))
ax.axvline(1.3, color='#BBBBBB', lw=0.6, ls=':'); ax.text(1.32, 0.36, 'FIB-4 1.3', fontsize=7, color=MUTE)
ax.set_xlim(0.5, 3.25); ax.set_ylim(0.3, 50)
ax.yaxis.set_major_locator(FixedLocator([0.5, 1, 2, 5, 10, 20, 50])); ax.yaxis.set_minor_locator(NullLocator())
ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: f'{v:g}'))
ax.set_xlabel('FIB-4'); ax.set_ylabel('Odds ratio (reference FIB-4 1.0)')
ax.set_title('Guideline-indicated adults below the gate', loc='left', fontsize=8, pad=4, color=MUTE)
fig.text(0.02, 0.355, 'B', fontsize=10, fontweight='bold', va='bottom')
pop_key(fig, 0.12, 0.985)
save(fig, 'Figure3_biomarker_association')

# ---------------- Figure 4: equal testing burden ----------------
fig = plt.figure(figsize=(W2, 6.2))
ax = fig.add_axes([0.08, 0.60, 0.90, 0.33])
strat = [('PREVENT-HF ≥5%', '#B9B4AC'), ('PREVENT-HF ≥5% or FIB-4 positive', POS), ('Lower PREVENT-HF threshold', NEG)]
for i, (y, lab) in enumerate(outs):
    e = [pr(s) for s in R['dp2'][f'guideline_{y}']['eff']]
    vals = [e[1], e[3], e[4]]
    for j, (v, (sl, c)) in enumerate(zip(vals, strat)):
        x = i * 3.7 + j * 1.0
        ax.bar(x, v[0], 0.78, color=c, edgecolor='white', lw=0.8)
        ax.plot([x, x], [v[1], v[2]], color=INK, lw=0.8)
        ax.text(x, v[2] + 1.5, f'{v[0]:.1f}', ha='center', fontsize=7.5, color=INK)
    ax.text(i * 3.7 + 1.0, 103, lab, ha='center', fontweight='bold', fontsize=8)
    ax.text(i * 3.7 + 1.0, -4, f"Tested: {e[0][0]:.1f}% → {e[2][0]:.1f}%\nthreshold {e[6][0]:.1f}%",
            ha='center', va='top', fontsize=7.5, color=MUTE)
ax.set_xticks([]); ax.set_ylim(0, 108); ax.set_xlim(-0.7, 10.1); ax.spines['bottom'].set_visible(False)
ax.yaxis.set_major_locator(FixedLocator([0, 25, 50, 75, 100])); ax.set_ylabel('Elevated values detected (%)')
for j, (sl, c) in enumerate(strat):
    xx = [0.10, 0.30, 0.62][j]
    fig.add_artist(plt.Rectangle((xx, 0.497), 0.012, 0.012, color=c, transform=fig.transFigure))
    fig.text(xx + 0.017, 0.503, sl, va='center', fontsize=8)
fig.text(0.02, 0.945, 'A', fontsize=10, fontweight='bold')
ax4 = fig.add_axes([0.37, 0.05, 0.24, 0.37]); rows = []
for y, lab in outs:
    rows.append((lab, None, None, None, '', True, None))
    for pk, pl, *_ in POPS:
        e = [pr(s) for s in R['dp2'][f'{pk}_{y}']['eff']]
        rows.append(('   ' + pl, e[5][0], e[5][1], e[5][2], f"{e[2][0]:.1f}", False, pk))
forest(ax4, rows, (-12, 12), [-10, -5, 0, 5, 10], 'Difference in detection (percentage points)', ref=0,
       cols=('Tested (%)', 'Difference (95% CI)'), c1=0.66, c2=0.77, log=False, dg=1)
ax4.text(0.46, -0.20, '← Favours lower threshold', transform=ax4.transAxes, fontsize=7, color=MUTE, ha='right')
ax4.text(0.54, -0.20, 'Favours FIB-4 →', transform=ax4.transAxes, fontsize=7, color=MUTE, ha='left')
fig.text(0.02, 0.44, 'B', fontsize=10, fontweight='bold')
save(fig, 'Figure4_equal_burden')

# ---------------- Supplementary Figure S1: hazard ratios ----------------
fig = plt.figure(figsize=(W2, 3.3)); ax = fig.add_axes([0.37, 0.15, 0.24, 0.72]); rows = []
for k, title, lo, hi in dec:
    rows.append((f'{title} ({lo} vs {hi})', None, None, None, '', True, None))
    for pk, pl, *_ in POPS:
        f = F['dp1'][f'{pk}_{k}']; e, l, h = pr(f['hr_firth']); d = R['dp1'][f'{pk}_{k}']
        rows.append(('   ' + pl, e, l, h, f"{d['n'][1]} / {f['deaths_pos']}", False, pk))
forest(ax, rows, (0.1, 30), [0.1, 0.3, 1, 3, 10, 30], 'Hazard ratio, FIB-4 positive vs negative',
       cols=('FIB-4 positive, n /\ndeaths (full follow-up)', 'Hazard ratio (95% CI)'), c1=0.66, c2=0.79)
save(fig, 'FigureS1_statin_hazard_ratios')

# ---------------- Supplementary Figure S2: prevalence below the gate ----------------
fig, ax = plt.subplots(figsize=(W1 * 1.15, 2.8)); fig.subplots_adjust(left=0.16, right=0.98, bottom=0.2, top=0.86)
short = [('bnp_hi', 'NT-proBNP'), ('tnt_hi', 'hs-cTnT'), ('any_hi', 'Either')]
for i, (y, lab) in enumerate(short):
    p = R['dp2'][f'guideline_{y}']['prev_pos_neg']
    for dx, v, c in [(-0.2, p[1], NEG), (0.2, p[0], POS)]:
        ax.bar(i + dx, v, 0.38, color=c, edgecolor='white', lw=0.6)
        ax.text(i + dx, v + 0.5, f'{v:.1f}', ha='center', fontsize=7.5)
ax.text(0 - 0.2, R['dp2']['guideline_bnp_hi']['prev_pos_neg'][1] + 3.2, 'FIB-4\nnegative', color=NEG, ha='center', fontsize=7.5, fontweight='bold')
ax.text(0 + 0.2, R['dp2']['guideline_bnp_hi']['prev_pos_neg'][0] + 3.2, 'FIB-4\npositive', color=POS, ha='center', fontsize=7.5, fontweight='bold')
ax.set_xticks(range(3)); ax.set_xticklabels([s[1] for s in short]); ax.tick_params(axis='x', length=0)
ax.set_ylabel('Elevated below the gate (%)'); ax.set_ylim(0, 30)
ax.set_title('Guideline-indicated adults, PREVENT-HF <5%', loc='left', fontsize=8, color=MUTE)
save(fig, 'FigureS2_prevalence_below_gate')

# ---------------- Supplementary Figure S3: gradient across FIB-4 categories ----------------
ramp = ['#D9B8BE', '#B56B78', '#7A2638']  # one hue, light to dark
cats = ['<1.3', '1.3 to <2.67', '≥2.67']
fig, axs = plt.subplots(1, 2, figsize=(W2, 2.9), gridspec_kw={'wspace': 0.28}); fig.subplots_adjust(left=0.08, right=0.99, bottom=0.16, top=0.80)
for ax, pk, ttl, L in zip(axs, ['guideline', 'all'], ['Guideline-indicated adults', 'All adults'], 'AB'):
    for i, (y, lab) in enumerate(short):
        g = G[f'{pk}_{y}']
        for j in range(3):
            x = i * 3.6 + j * 1.0
            ax.bar(x, g['prev'][j], 0.8, color=ramp[j], edgecolor='white', lw=0.6)
            ax.plot([x, x], [g['lo'][j], g['hi'][j]], color=INK, lw=0.7)
        pt = g['p_trend']; ps = '<0.001' if pt < 0.001 else f'{pt:.3f}'
        ax.text(i * 3.6 + 1.0, 62, f'{lab}\nP trend {ps}', ha='center', fontsize=7.5, fontweight='bold', va='bottom')
    ax.set_xticks([]); ax.set_ylim(0, 60); ax.set_xlim(-0.7, 9.9)
    ax.set_ylabel('Elevated below the gate (%)')
    ax.text(0.0, 1.20, f'{L}', transform=ax.transAxes, fontsize=10, fontweight='bold', ha='right')
    ax.text(0.02, 1.20, ttl, transform=ax.transAxes, fontsize=8, color=MUTE, ha='left')
for j, c in enumerate(ramp):
    fig.add_artist(plt.Rectangle(([0.26,0.41,0.63][j], 0.03), 0.012, 0.035, color=c, transform=fig.transFigure))
    fig.text([0.26,0.41,0.63][j] + 0.017, 0.047, f'FIB-4 {cats[j]}', va='center', fontsize=8)
save(fig, 'FigureS3_gradient_FIB4_categories')

# ---------------- Supplementary Figure S4: six fibrosis scores ----------------
S = pd.read_csv(f'{RES}/Step3_six_score_comparison.csv')
fig = plt.figure(figsize=(W2, 2.6)); ax = fig.add_axes([0.25, 0.20, 0.30, 0.68]); rows = []
for _, r in S.iterrows():
    e, l, h = pr(r['DP2 OR elevated NT-proBNP below gate (adj age, sex)'])
    rows.append(('   ' + r['Score'].replace('AST/ALT (AAR)', 'AST/ALT ratio').replace('NFS', 'NAFLD fibrosis score'), e, l, h,
                 r['DP2 % tested: alone -> +score'].replace('->', '→'), False, 'guideline'))
forest(ax, rows, (0.5, 8), [0.5, 1, 2, 4, 8], 'Odds ratio for elevated NT-proBNP below the gate',
       cols=('Tested (%),\ngate → gate or score', 'Odds ratio (95% CI)'), c1=0.62, c2=0.82)
save(fig, 'FigureS4_all_scores')
print('figures written to', OUT)
