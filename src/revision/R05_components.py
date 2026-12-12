import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
# Analysis 5: non-age components of FIB-4 - discrimination below the gate and Harrell C for CVD death
import sys, os, time
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Rcommon.py')).read())
from scipy.stats import chi2
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
OUT = {'below_gate': {}, 'cvd_C': {}}
t0 = time.time()
def zs(x): return (x - x.mean()) / x.std()
for pn in ['guideline', 'all', 'hsi']:
    for y in ['bnp_hi', 'tnt_hi', 'any_hi']:
        D = pops2[pn]; s = D[D[y].notna() & (D.prev_hf < 5)].reset_index(drop=True)
        s['lAST'] = np.log(s.LBXSASSI); s['lALT'] = np.log(s.LBXSATSI); s['lPLT'] = np.log(s.LBXPLTSI); s['l2free'] = np.log2(s.LBXSASSI / (s.LBXPLTSI * np.sqrt(s.LBXSATSI)))
        base = ['age', 'age2', 'fem', 'hlp']
        specs = {'a_base': base, 'b_fib4_pos': base + ['fib4_pos'], 'c_log2_fib4': base + ['l2fib4'], 'd_AST_ALT_PLT': base + ['lAST', 'lALT', 'lPLT'], 'e_agefree_fib4': base + ['l2free']}
        Xs = {k: np.column_stack([np.ones(len(s))] + [zs(s[c].astype(float).values) for c in cols]) for k, cols in specs.items()}
        yv = s[y].values.astype(float); w0 = s.w_bnp.values; M = mults(s, NB, 5500 + len(pn))
        keys = list(specs); nadd = {k: len(specs[k]) - 4 for k in keys}
        def f(W):
            res = []; coefs = []
            lp = {}
            for k in keys:
                b = wlogit(Xs[k], yv, W); lp[k] = Xs[k] @ b; res.append(wauc(yv, lp[k], W))
                if k != 'a_base': coefs += list(b[-nadd[k]:])
            return np.array(res + [res[i] - res[0] for i in range(1, 5)] + coefs)
        est, reps = rboot(w0, M, f); lo, hi = ci(reps)
        r = {'n': len(s), 'events': int(yv.sum())}
        for i, k in enumerate(keys): r['AUC_' + k] = fci(est[i], lo[i], hi[i], 3)
        for i, k in enumerate(keys[1:]): r['dAUC_' + k] = fci(est[5 + i], lo[5 + i], hi[5 + i], 3)
        # tests: bootstrap-Wald (design-based) and naive weighted LR
        j = 9
        for k in keys[1:]:
            m = nadd[k]; b = est[j:j + m]; V = np.atleast_2d(np.cov(reps[:, j:j + m][np.isfinite(reps[:, j:j + m]).all(1)].T)); j += m
            r['wald_p_' + k] = float(1 - chi2.cdf(b @ np.linalg.solve(V, b), m))
            wn = w0 / w0.mean()
            def ll(X):
                bb = wlogit(X, yv, wn); p = 1 / (1 + np.exp(-(X @ bb))); return np.sum(wn * (yv * np.log(p) + (1 - yv) * np.log(1 - p)))
            r['LR_naive_chi2_' + k] = float(2 * (ll(Xs[k]) - ll(Xs['a_base']))); r['LR_naive_p_' + k] = float(1 - chi2.cdf(r['LR_naive_chi2_' + k], m))
        OUT['below_gate'][f'{pn}_{y}'] = r; print(pn, y, {k: v for k, v in r.items() if k.startswith(('AUC_a', 'dAUC', 'wald'))}, round(time.time() - t0), flush=True)
json.dump(OUT, open(os.path.join(RES, 'R05_components.json'), 'w'), indent=1)
# Harrell C, 10-y CVD death
for pn, D0 in {'statin_naive_all': dp1, 'decision_cohort': dc, 'decision_guideline': dc[dc.ckm_fib4]}.items():
    D = D0.reset_index(drop=True).copy()
    D['lAST'] = np.log(D.LBXSASSI); D['lALT'] = np.log(D.LBXSATSI); D['lPLT'] = np.log(D.LBXPLTSI); D['l2free'] = np.log2(D.LBXSASSI / (D.LBXPLTSI * np.sqrt(D.LBXSATSI)))
    D = D[D[['lp', 'l2fib4', 'lAST', 'lALT', 'lPLT', 'l2free']].notna().all(axis=1)].reset_index(drop=True)
    t = D.t10.values; e = (D.ev10 == 1).values.astype(float); M = mults(D, NB, 6600 + len(pn)); w0 = D.w.values
    specs = {'PREVENT-ASCVD only': ['lp'], '+ log2 FIB-4': ['lp', 'l2fib4'], '+ log AST, log ALT, log platelets': ['lp', 'lAST', 'lALT', 'lPLT'], '+ age-free FIB-4': ['lp', 'l2free']}
    X = {k: D[c].values.astype(float) for k, c in specs.items()}
    def f(W):
        cs = []
        for k in specs:
            b = cox(X[k], t, e, W); cs.append(wC(t, e, X[k] @ b, W))
        return np.array(cs + [cs[i] - cs[0] for i in range(1, 4)])
    est, reps = rboot(w0, M, f); lo, hi = ci(reps)
    r = {'n': len(D), 'events10': int(e.sum())}
    for i, k in enumerate(specs): r['C_' + k] = fci(est[i], lo[i], hi[i], 3)
    for i, k in enumerate(list(specs)[1:]): r['dC_' + k] = fci(est[4 + i], lo[4 + i], hi[4 + i], 3)
    OUT['cvd_C'][pn] = r; print(pn, r, round(time.time() - t0), flush=True)
json.dump(OUT, open(os.path.join(RES, 'R05_components.json'), 'w'), indent=1)
print('DONE')
