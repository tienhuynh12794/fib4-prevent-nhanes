import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
# Analysis 10: elevated hs-cTnT / hs-cTnI counts below the gate; either-marker endpoint without hs-cTnT
import sys, os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Rcommon.py')).read())
f18 = open(os.path.join(SRC_DIR, '18_firth.py')).read(); exec(f18[f18.index('from scipy.optimize'):f18.index("F={'dp1'")])
exec(open(os.path.join(REV_DIR, 'R_burden_fn.py')).read())
exec(open(os.path.join(REV_DIR, 'R04_fib267.py')).read().split('def cat3')[0].split('def firth_vec')[1].join(['def firth_vec', '']))
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
OUT = {'counts': {}, 'or': {}, 'equal_burden': {}}
for pn in ['guideline', 'all']:
    D = pops2[pn]
    for y in ['bnp_hi', 'tnt_hi', 'tni_hi', 'any_hi', 'bnp_tni']:
        s = D[D[y].notna() & (D.prev_hf < 5)]; Dy = D[D[y].notna()]
        r = {'n_with_marker': len(Dy), 'elevated_total': int(Dy[y].sum()), 'elevated_wt_pct': round(100 * np.average(Dy[y], weights=Dy.w_bnp), 1), 'n_below_gate': len(s),
             'below_pos_n': int((s.fib4_pos == 1).sum()), 'below_pos_elevated': int(s[s.fib4_pos == 1][y].sum()), 'below_neg_n': int((s.fib4_pos == 0).sum()), 'below_neg_elevated': int(s[s.fib4_pos == 0][y].sum()),
             'prev_pos_wt_pct': round(100 * np.average(s[y][s.fib4_pos == 1], weights=s.w_bnp[s.fib4_pos == 1]), 1), 'prev_neg_wt_pct': round(100 * np.average(s[y][s.fib4_pos == 0], weights=s.w_bnp[s.fib4_pos == 0]), 1)}
        e, l, h = boot(s, lambda g: firth_vec(g[['fib4_pos', 'age', 'age2', 'fem', 'hlp']].values.astype(float), g[y].values.astype(float), g.w_bnp.values)[:1], w='w_bnp'); r['OR_firth_adj'] = fmt(e, l, h, ex=True, dg=2)[0]
        OUT['counts'][f'{pn}_{y}'] = r; print(pn, y, r, flush=True)
        if y in ('tni_hi', 'bnp_tni'):
            P = setup(D, y); M = mults(D, NB, 2024 + len(pn)); w0 = P['w']
            est, reps = rboot(w0, M, lambda W: np.array([strat(P, W)[k] for k in KEYS])); lo, hi = ci(reps)
            OUT['equal_burden'][f'{pn}_{y}'] = {k: fci(est[i], lo[i], hi[i], 2 if k == 'thr' else 1) for i, k in enumerate(KEYS)}; print(OUT['equal_burden'][f'{pn}_{y}'], flush=True)
json.dump(OUT, open(os.path.join(RES, 'R10_troponin.json'), 'w'), indent=1)
print('DONE')
