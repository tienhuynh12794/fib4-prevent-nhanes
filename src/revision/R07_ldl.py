import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
# Analysis 7: statin tiers using measured LDL (fasting subsample) instead of the non-HDL proxy
import sys, os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Rcommon.py')).read())
exec(open(os.path.join(SRC_DIR, '18_firth.py')).read().split("F={'dp1'")[0].split('from scipy.optimize import minimize')[1].join(['from scipy.optimize import minimize', '']) ) if False else None
f18 = open(os.path.join(SRC_DIR, '18_firth.py')).read(); exec(f18[f18.index('from scipy.optimize'):f18.index("F={'dp1'")])
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
L = []
for d_, f, a in [('NHANES 1999-2000/', 'LAB13AM', 'A'), ('NHANES 2001-2002/', 'L13AM_B', 'B'), ('NHANES 2003-2004/', 'L13AM_C', 'C')]:
    x = rd(f'{DATA}/{d_}{f}.xpt')
    x['wf'] = x.WTSAF4YR * 2 / 3 if a != 'C' else x.WTSAF2YR / 3
    L.append(x[['SEQN', 'LBDLDL', 'wf']])
L = pd.concat(L)
D0 = dp1.merge(L, on='SEQN', how='left')
OUT = {'n_statin_naive': len(D0), 'n_with_ldl': int(D0.LBDLDL.notna().sum())}
other = ~(((D0.dm) & D0.age.between(40, 75)) | (D0.egfr < 60))
S = D0[D0.LBDLDL.notna() & (D0.wf > 0)].copy()
S['proxy_ok'] = (S.nonhdl >= 100) & (S.nonhdl < 220); S['ldl_ok'] = (S.LBDLDL >= 70) & (S.LBDLDL < 190)
S['oth'] = ~(((S.dm) & S.age.between(40, 75)) | (S.egfr < 60))
OUT['n_ldl_subsample'] = len(S)
def tab(m, w):
    r = {}
    for a in [True, False]:
        for b in [True, False]:
            s = m & (S.proxy_ok == a) & (S.ldl_ok == b); r[f'proxy_{"in" if a else "out"}_ldl_{"in" if b else "out"}'] = [int(s.sum()), round(100 * S.loc[s, w].sum() / S.loc[m, w].sum(), 2)]
    return r
OUT['misclass_all_ldl_subsample'] = tab(S.oth | True, 'wf')
OUT['misclass_after_other_exclusions'] = tab(S.oth, 'wf')
mm = S.oth
agree = ((S.proxy_ok == S.ldl_ok) & mm).sum() / mm.sum()
OUT['agreement_unweighted_after_other_excl'] = round(float(agree), 4)
p1 = S.proxy_ok[mm].astype(float); p2 = S.ldl_ok[mm].astype(float); w = S.wf[mm]
po = np.average((p1 == p2), weights=w); pe = np.average(p1, weights=w) * np.average(p2, weights=w) + (1 - np.average(p1, weights=w)) * (1 - np.average(p2, weights=w))
OUT['weighted_agreement'] = round(float(po), 4); OUT['weighted_kappa'] = round(float((po - pe) / (1 - pe)), 4)
OUT['corr_nonhdl_ldl'] = round(float(S[['nonhdl', 'LBDLDL']].corr().iloc[0, 1]), 3)
# decision cohorts in the subsample
base = {'proxy': S[S.oth & S.proxy_ok].copy(), 'measured_LDL': S[S.oth & S.ldl_ok].copy()}
for k, v in base.items(): v['w'] = v.wf
OUT['n_cohort'] = {k: [len(v), int(v.ckm_fib4.sum())] for k, v in base.items()}
print(OUT, flush=True)
OUT['tiers'] = {}
DEC = {'initiation': (3, 5, 5, 10), 'intensification': (5, 10, 10, 101)}
for cn, C in base.items():
    for pn, D in {'guideline': C[C.ckm_fib4], 'all': C}.items():
        for dec, (lo, hi, rlo, rhi) in DEC.items():
            band = D[(D.prev_ascvd >= lo) & (D.prev_ascvd < hi)]; ref = D[(D.prev_ascvd >= rlo) & (D.prev_ascvd < rhi)]
            allg = pd.concat([band.assign(grp=np.where(band.fib4_pos == 1, 'pos', 'neg')), ref.assign(grp='ref')])
            r = {'n': [int((band.fib4_pos == 0).sum()), int((band.fib4_pos == 1).sum()), len(ref)],
                 'deaths_all_followup': [int(band[band.fib4_pos == 0].cvd_death.sum()), int(band[band.fib4_pos == 1].cvd_death.sum()), int(ref.cvd_death.sum())],
                 'deaths_10y': [int(band[band.fib4_pos == 0].cvd10n.sum()), int(band[band.fib4_pos == 1].cvd10n.sum()), int(ref.cvd10n.sum())]}
            try:
                e, l, h = boot(allg, lambda g: np.array([cif(g[g.grp == k], 10) for k in ['neg', 'pos', 'ref']])); r['cif10_neg_pos_ref'] = fmt(e, l, h)
            except Exception as ex: r['cif10_neg_pos_ref'] = 'NE'
            if band[band.fib4_pos == 1].cvd_death.sum() >= 1 and len(band) > 20:
                try:
                    e, l, h = boot(band, lambda g: firth_cox(g[['fib4_pos', 'lp']].values.astype(float), g.t.values, (g.ev == 1).values.astype(float), g.w.values)[0]); r['hr_firth'] = fmt(e, l, h, ex=True, dg=2)[0]
                except Exception: r['hr_firth'] = 'NE'
            else: r['hr_firth'] = 'NE (too few events)'
            OUT['tiers'][f'{cn}_{pn}_{dec}'] = r; print(cn, pn, dec, r, flush=True)
json.dump(OUT, open(os.path.join(RES, 'R07_ldl.json'), 'w'), indent=1, default=float)
print('DONE')
