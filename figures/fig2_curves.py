import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
# Weighted Aalen-Johansen cumulative incidence of CVD death over 10 years, guideline-indicated statin decision cohort
import os, json, numpy as np, pandas as pd, sys
s = open(os.path.join(SRC_DIR, '16_v2.py')).read(); exec(s[:s.index('pops1={')])
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
rng = np.random.default_rng(20261013)
grid = np.round(np.arange(0, 10.0001, 1/12), 4)
def curve(g):
    t = g.t.values; e = g.ev.values; w = g.w.values; o = np.argsort(t); t, e, w = t[o], e[o], w[o]
    R = w[::-1].cumsum()[::-1]; S = 1.0; F = 0.0; out = []; k = 0
    ut = np.unique(t[t <= 10]); idx = np.searchsorted(t, ut, 'left'); Fs = []
    for u, i in zip(ut, idx):
        m = t == u; d1 = w[m & (e == 1)].sum(); d2 = w[m & (e == 2)].sum(); n = R[i]
        F += S * d1 / n; S *= 1 - (d1 + d2) / n; Fs.append(F)
    Fs = np.array(Fs)
    pos = np.searchsorted(ut, grid, 'right') - 1
    return 100 * np.where(pos >= 0, Fs[np.clip(pos, 0, None)] if len(Fs) else 0, 0)
G = dc[dc.ckm_fib4]
OUT = {}
for dec, (lo, hi, rlo, rhi) in {'initiation': (3, 5, 5, 10), 'intensification': (5, 10, 10, 101)}.items():
    band = G[(G.prev_ascvd >= lo) & (G.prev_ascvd < hi)]; ref = G[(G.prev_ascvd >= rlo) & (G.prev_ascvd < rhi)]
    allg = pd.concat([band.assign(grp=np.where(band.fib4_pos == 1, 'pos', 'neg')), ref.assign(grp='ref')])
    fn = lambda g: np.concatenate([curve(g[g.grp == k]) for k in ['neg', 'pos', 'ref']])
    e, l, h = boot(allg, fn)
    L = len(grid); res = {'grid': grid.tolist()}
    for j, k in enumerate(['neg', 'pos', 'ref']):
        gg = allg[allg.grp == k]
        res[k] = {'est': e[j*L:(j+1)*L].tolist(), 'lo': l[j*L:(j+1)*L].tolist(), 'hi': h[j*L:(j+1)*L].tolist(),
                  'risk': [int((gg.t >= y).sum()) for y in [0, 2, 4, 6, 8, 10]], 'n': len(gg), 'd10': int(gg.cvd10n.sum())}
    OUT[dec] = res; print(dec, 'done', round(res['pos']['est'][-1], 2), round(res['ref']['est'][-1], 2), flush=True)
json.dump(OUT, open('fig2_curves.json', 'w'))
