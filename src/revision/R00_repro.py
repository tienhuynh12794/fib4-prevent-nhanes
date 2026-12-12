import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
# Step 0: reproduce the published numbers (cohorts, decision-point 1 and 2 results) with the original estimators
import sys, os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Rcommon.py')).read())
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
OUT = {}
g1 = dc[dc.ckm_fib4]
OUT['cohorts'] = {'statin_cohort': len(dc), 'statin_guideline': int(dc.ckm_fib4.sum()), 'biomarker_cohort': len(dp2), 'biomarker_guideline': int(dp2.ckm_fib4.sum()),
                  'statin_naive_all': len(dp1), 'hsi_masld_biomarker': int(dp2.masld.sum())}
print(OUT['cohorts'], flush=True)
def dp1_block_plain(D, lo, hi, reflo, refhi, var='fib4_pos'):
    band = D[(D.prev_ascvd >= lo) & (D.prev_ascvd < hi)]; ref = D[(D.prev_ascvd >= reflo) & (D.prev_ascvd < refhi)]
    allg = pd.concat([band.assign(grp=np.where(band[var] == 1, 'pos', 'neg')), ref.assign(grp='ref')])
    e, l, h = boot(allg, lambda g: np.array([cif(g[g.grp == k], 10) for k in ['neg', 'pos', 'ref']]))
    return {'cif_neg_pos_ref': fmt(e, l, h)}
OUT['dp1'] = {}
for dec, (lo, hi, rlo, rhi) in {'initiation': (3, 5, 5, 10), 'intensification': (5, 10, 10, 101)}.items():
    OUT['dp1'][dec] = dp1_block_plain(g1, lo, hi, rlo, rhi); print(dec, OUT['dp1'][dec], flush=True)
# DP2 (original definitions)
def eff(g, y):
    W = g.w_bnp.values; yv = g[y].values; T = W.sum(); Y = (W * yv).sum()
    m1 = (g.prev_hf >= 5).values; m2 = m1 | (g.fib4_pos == 1).values; t2 = W[m2].sum() / T
    o = np.argsort(-g.prev_hf.values); cw = np.cumsum(W[o]) / T; k = np.searchsorted(cw, t2); sel = o[:k + 1]
    det_thr = (W * yv)[sel].sum() / Y
    return np.array([100 * W[m1].sum() / T, 100 * (W * yv)[m1].sum() / Y, 100 * t2, 100 * (W * yv)[m2].sum() / Y, 100 * det_thr, 100 * ((W * yv)[m2].sum() / Y - det_thr), g.prev_hf.values[o][k]])
def agef(g):
    W = g.w_bnp.values; yv = g[g.attrs['y']].values if False else None
OUT['dp2'] = {}
D = pops2['guideline']
for y in ['bnp_hi', 'tnt_hi', 'any_hi']:
    Dy = D[D[y].notna()]
    s = Dy[Dy.prev_hf < 5]
    e, l, h = boot(s, lambda g: glm(g, y, ['fib4_pos', 'age', 'age2', 'fem', 'hlp'])['fib4_pos'], w='w_bnp'); orr = fmt(e, l, h, ex=True, dg=2)[0]
    e, l, h = boot(Dy, lambda g: eff(g, y), w='w_bnp'); ef = fmt(e, l, h)
    def f(g):
        W = g.w_bnp.values; yv = g[y].values; T = W.sum(); Y = (W * yv).sum()
        m1 = (g.prev_hf >= 5).values; add = (~m1) & (g.fib4_pos == 1).values; t2 = W[m1 | add].sum() / T
        below = np.where(~m1)[0]; oa = below[np.argsort(-g.age.values[below], kind='stable')]; ca = np.cumsum(W[oa]) / T; ka = np.searchsorted(ca, t2 - W[m1].sum() / T)
        adda = np.zeros(len(g), bool); adda[oa[:ka + 1]] = True
        detf = (W * yv)[m1 | add].sum() / Y; deta = (W * yv)[m1 | adda].sum() / Y
        return np.array([100 * detf, 100 * deta, 100 * (detf - deta)])
    e, l, h = boot(Dy, f, w='w_bnp'); ag = fmt(e, l, h)
    OUT['dp2'][y] = {'n': len(Dy), 'events': int(Dy[y].sum()), 'or_below_gate_adjHF': orr, 'eff_[gate_tested,gate_det,fib_tested,fib_det,thr_det,diff_fib_minus_thr,thr]': ef, 'age_[fib_det,age_det,diff_fib_minus_age]': ag}
    print(y, OUT['dp2'][y], flush=True)
json.dump(OUT, open(os.path.join(RES, 'R00_repro.json'), 'w'), indent=1, ensure_ascii=False)
print('DONE')
