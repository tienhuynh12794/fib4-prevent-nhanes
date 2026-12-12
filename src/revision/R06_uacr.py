import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
# Analysis 6: albuminuria. Exact PREVENT UACR add-on equations are not available in the installed package, so UACR is handled as a covariate / add-on rule (labelled as such)
import sys, os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Rcommon.py')).read())
f18 = open(os.path.join(SRC_DIR, '18_firth.py')).read(); exec(f18[f18.index('from scipy.optimize'):f18.index("F={'dp1'")])
exec(open(os.path.join(REV_DIR, 'R_burden_fn.py')).read())
exec(open(os.path.join(REV_DIR, 'R04_fib267.py')).read().split('def cat3')[0].split('def firth_vec')[1].join(['def firth_vec', '']))
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
OUT = {'missing': {}, 'or': {}, 'equal_burden': {}}
for pn in ['guideline', 'all']:
    D = pops2[pn]
    OUT['missing'][pn] = {'n': len(D), 'uacr_missing': int(D.uacr.isna().sum()), 'pct_missing': round(100 * D.uacr.isna().mean(), 2), 'wt_pct_missing': round(100 * D.w_bnp[D.uacr.isna()].sum() / D.w_bnp.sum(), 2),
                          'alb_ge30_wt_pct': round(100 * np.average((D.uacr[D.uacr.notna()] >= 30), weights=D.w_bnp[D.uacr.notna()]), 1)}
    Du = D[D.uacr.notna()].reset_index(drop=True); Du['lacr'] = np.log(Du.uacr.clip(lower=0.1)); Du['alb'] = (Du.uacr >= 30).astype(float)
    for y in ['bnp_hi', 'tnt_hi', 'any_hi']:
        s = Du[Du[y].notna() & (Du.prev_hf < 5)]
        r = {'n_below': len(s), 'events_pos': int(s[s.fib4_pos == 1][y].sum())}
        for lab, cols in [('adj_agesex_hf', ['fib4_pos', 'age', 'age2', 'fem', 'hlp']), ('plus_logUACR', ['fib4_pos', 'age', 'age2', 'fem', 'hlp', 'lacr'])]:
            e, l, h = boot(s, lambda g: firth_vec(g[cols].values.astype(float), g[y].values.astype(float), g.w_bnp.values)[:1], w='w_bnp'); r['OR_firth_' + lab] = fmt(e, l, h, ex=True, dg=2)[0]
        e, l, h = boot(s, lambda g: firth_vec(g[['lacr', 'age', 'age2', 'fem', 'hlp']].values.astype(float), g[y].values.astype(float), g.w_bnp.values)[:1], w='w_bnp'); r['OR_per_lnUACR_unit'] = fmt(e, l, h, ex=True, dg=2)[0]
        OUT['or'][f'{pn}_{y}'] = r; print(pn, y, r, flush=True)
        # equal burden in UACR-available adults: FIB-4 add-on vs lower threshold vs age, plus albuminuria add-on rule
        P = setup(Du, y); P['alb'] = (Du.alb.values == 1); M = mults(Du, NB, 321 + len(pn)); w0 = P['w']
        def f(W):
            d = strat(P, W); W = W * P['ok']; T = W.sum(); Wy = W * P['y']; Y = Wy.sum(); m1 = P['hf'] >= 5
            ma = m1 | P['alb']; mfa = m1 | P['fp'] | P['alb']
            return np.array([d[k] for k in KEYS] + [100 * W[ma].sum() / T, 100 * Wy[ma].sum() / Y, 100 * W[mfa].sum() / T, 100 * Wy[mfa].sum() / Y])
        est, reps = rboot(w0, M, f); lo, hi = ci(reps); names = KEYS + ['burden_gate_or_alb', 'det_gate_or_alb', 'burden_gate_or_fib4_or_alb', 'det_gate_or_fib4_or_alb']
        OUT['equal_burden'][f'{pn}_{y}'] = {k: fci(est[i], lo[i], hi[i], 2 if k == 'thr' else 1) for i, k in enumerate(names)}; print(OUT['equal_burden'][f'{pn}_{y}'], flush=True)
json.dump(OUT, open(os.path.join(RES, 'R06_uacr.json'), 'w'), indent=1)
print('DONE')
