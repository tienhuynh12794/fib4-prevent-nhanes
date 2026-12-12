import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
# Analysis 4: FIB-4 2.67 cut-off and three-category FIB-4 in guideline-indicated adults
import sys, os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Rcommon.py')).read())
f18 = open(os.path.join(SRC_DIR, '18_firth.py')).read(); exec(f18[f18.index('from scipy.optimize'):f18.index("F={'dp1'")])
exec(open(os.path.join(REV_DIR, 'R_burden_fn.py')).read())
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
OUTS = {'bnp_hi': 'NT-proBNP', 'tnt_hi': 'hs-cTnT', 'any_hi': 'either'}
def firth_vec(X, y, w):
    mu = X.mean(0); sd = X.std(0); sd[sd == 0] = 1; Z = np.column_stack([np.ones(len(y)), (X - mu) / sd]); w = w / w.mean()
    def f(b):
        eta = Z @ b; p = np.clip(1 / (1 + np.exp(-eta)), 1e-12, 1 - 1e-12)
        ll = np.sum(w * (y * np.log(p) + (1 - y) * np.log(1 - p))); I = (Z * (w * p * (1 - p))[:, None]).T @ Z; sg, ld = np.linalg.slogdet(I)
        return -(ll + 0.5 * ld) if sg > 0 else 1e10
    return minimize(f, np.zeros(Z.shape[1]), method='BFGS').x[1:] / sd
def cat3(df): return np.select([df.fib4 < 1.3, df.fib4 < 2.67], [0, 1], 2)
OUT = {'tiers': {}, 'biomarker': {}, 'equal_burden': {}}
G = dc[dc.ckm_fib4].copy(); G['cat'] = cat3(G); G['c1'] = (G.cat == 1).astype(float); G['c2'] = (G.cat == 2).astype(float); G['f267'] = (G.fib4 >= 2.67).astype(float)
OUT['tiers_n_all'] = {'n': len(G), 'cat_n': [int((G.cat == k).sum()) for k in range(3)]}
for dec, (lo, hi, rlo, rhi) in {'initiation': (3, 5, 5, 10), 'intensification': (5, 10, 10, 101)}.items():
    band = G[(G.prev_ascvd >= lo) & (G.prev_ascvd < hi)]; ref = G[(G.prev_ascvd >= rlo) & (G.prev_ascvd < rhi)]
    r = {'n_cat': [int((band.cat == k).sum()) for k in range(3)], 'deaths_all_cat': [int(band[band.cat == k].cvd_death.sum()) for k in range(3)], 'deaths10_cat': [int(band[band.cat == k].cvd10n.sum()) for k in range(3)],
         'pct_w_cat': [round(100 * band.w[band.cat == k].sum() / band.w.sum(), 1) for k in range(3)], 'n_ref': len(ref), 'deaths_ref_all': int(ref.cvd_death.sum())}
    allg = pd.concat([band.assign(grp=band.cat.astype(str)), ref.assign(grp='ref')])
    def fcif(g):
        out = []
        for k in ['0', '1', '2', 'ref']:
            s = g[g.grp == k]; out.append(cif(s, 10) if len(s) > 0 and s.w.sum() > 0 else np.nan)
        return np.array(out)
    e, l, h = boot(allg, fcif); r['cif10_cat0_cat1_cat2_ref'] = fmt(e, l, h)
    d = band.cvd_death.groupby(band.cat).sum()
    # three-category Firth Cox (cat1, cat2 vs cat0), adjusted for PREVENT-ASCVD logit
    def f3(g): return np.exp(firth_cox(g[['c1', 'c2', 'lp']].values.astype(float), g.t.values, (g.ev == 1).values.astype(float), g.w.values)[:2])
    e, l, h = boot(band, f3); hr3 = fmt(e, l, h, dg=2)
    r['hr_firth_cat1_vs_cat0'] = hr3[0] if band[band.cat == 1].cvd_death.sum() >= 3 else 'NE (' + str(int(band[band.cat == 1].cvd_death.sum())) + ' deaths)'
    r['hr_firth_cat2_vs_cat0'] = hr3[1] if band[band.cat == 2].cvd_death.sum() >= 3 else 'NE (' + str(int(band[band.cat == 2].cvd_death.sum())) + ' deaths)'
    r['hr_firth_cat1_raw_if_estimable'] = hr3[0]; r['hr_firth_cat2_raw'] = hr3[1]
    e, l, h = boot(band, lambda g: firth_cox(g[['f267', 'lp']].values.astype(float), g.t.values, (g.ev == 1).values.astype(float), g.w.values)[0]); raw = fmt(e, l, h, ex=True, dg=2)[0]
    r['hr_firth_ge267_vs_lt267'] = raw if band[band.f267 == 1].cvd_death.sum() >= 3 else f'NE ({int(band[band.f267 == 1].cvd_death.sum())} deaths; raw {raw})'
    OUT['tiers'][dec] = r; print(dec, r, flush=True)
# biomarkers below gate
for pn in ['guideline', 'all']:
    D = pops2[pn]
    for y in OUTS:
        s = D[D[y].notna() & (D.prev_hf < 5)].copy(); s['cat'] = cat3(s); s['c1'] = (s.cat == 1).astype(float); s['c2'] = (s.cat == 2).astype(float); s['f267'] = (s.fib4 >= 2.67).astype(float)
        cov = ['age', 'age2', 'fem', 'hlp']
        r = {'n': len(s), 'n_cat': [int((s.cat == k).sum()) for k in range(3)], 'events_cat': [int(s[s.cat == k][y].sum()) for k in range(3)],
             'prev_cat': [round(100 * np.average(s[y][s.cat == k], weights=s.w_bnp[s.cat == k]), 1) if (s.cat == k).sum() else None for k in range(3)]}
        e, l, h = boot(s, lambda g: firth_vec(g[['c1', 'c2'] + cov].values.astype(float), g[y].values.astype(float), g.w_bnp.values)[:2], w='w_bnp'); o3 = fmt(e, l, h, ex=True, dg=2)
        r['or_firth_cat1_vs_0'] = o3[0]; r['or_firth_cat2_vs_0'] = o3[1]
        e, l, h = boot(s, lambda g: firth_vec(g[['f267'] + cov].values.astype(float), g[y].values.astype(float), g.w_bnp.values)[:1], w='w_bnp'); r['or_firth_ge267_vs_lt267'] = fmt(e, l, h, ex=True, dg=2)[0]
        OUT['biomarker'][f'{pn}_{y}'] = r; print(pn, y, r, flush=True)
# equal burden with FIB-4 >= 2.67 add-on
for pn in ['guideline', 'all']:
    D = pops2[pn]; M = mults(D, NB, 9100 + len(pn))
    for y in OUTS:
        P = setup(D, y); P['fp'] = P['f267']; w0 = P['w']
        est, reps = rboot(w0, M, lambda W: np.array([strat(P, W)[k] for k in KEYS])); lo, hi = ci(reps)
        OUT['equal_burden'][f'{pn}_{y}'] = {k: fci(est[i], lo[i], hi[i], 2 if k == 'thr' else 1) for i, k in enumerate(KEYS)}; print(pn, y, OUT['equal_burden'][f'{pn}_{y}'], flush=True)
json.dump(OUT, open(os.path.join(RES, 'R04_fib267.json'), 'w'), indent=1, default=float)
print('DONE')
