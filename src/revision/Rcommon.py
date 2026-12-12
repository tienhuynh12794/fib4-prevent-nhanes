import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
# Common set-up for the revision analyses: rebuilds the analytic data sets exactly as in the original pipeline
import os, sys, json, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
W0 = OUT_DIR      # working directory holding derived.pkl (written by 01_build.py and 02_derive.py)
os.chdir(W0)
RES = os.path.join(W0, 'res'); os.makedirs(RES, exist_ok=True)
_src = open(os.path.join(SRC_DIR, '16_v2.py')).read()
exec(_src[:_src.index("pops1={")])                    # defines dp1, dp2, dc (decision cohort), boot, cif, cox, fmt ...
exec(_src[_src.index('# ================= DECISION POINT 2'):_src.index("R['dp2']={}")])   # outs, glm, addcov
# hs-cTnI (assay A) as in 17_tni.py
_t = rd(f'{DATA}/NHANES 1999-2000/SSTROP_A.xpt')[['SEQN', 'SSTNIA']]
dp2 = dp2.merge(_t, on='SEQN', how='left')
dp2['tni_hi'] = np.where(dp2.SSTNIA.notna(), (dp2.SSTNIA >= np.where(dp2.female, 10, 12)).astype(float), np.nan)
dp2['bnp_tni'] = np.where(dp2.tni_hi.notna(), ((dp2.bnp_hi == 1) | (dp2.tni_hi == 1)).astype(float), np.nan)
dp2['hlp'] = np.log(dp2.prev_hf / (100 - dp2.prev_hf))
dp2['age2'] = dp2.age ** 2
dp2['fem'] = dp2.female.astype(float)
pops2 = {'guideline': dp2[dp2.ckm_fib4].reset_index(drop=True), 'all': dp2.reset_index(drop=True), 'hsi': dp2[dp2.masld].reset_index(drop=True)}

# ---------- replicate-weight machinery (Rao-Wu rescaled bootstrap, same scheme as boot())
def mults(df, NB, seed):
    r = np.random.default_rng(seed)
    st = df.SDMVSTRA.values; ps = df.SDMVPSU.values; groups = []
    for s_ in np.unique(st):
        ms = st == s_; up = np.unique(ps[ms]); groups.append([np.where(ms & (ps == p))[0] for p in up])
    M = np.zeros((NB, len(df)))
    for b in range(NB):
        for G in groups:
            n = len(G); k = n - 1 if n > 1 else 1; f = n / max(n - 1, 1)
            for j in r.choice(n, k, replace=True): M[b, G[j]] += f
    return M

def rboot(w0, M, fn):
    """fn(w) -> 1-d array.  Returns point estimate and replicate matrix (NaN rows if fn fails)."""
    est = np.asarray(fn(w0), float); reps = []
    for b in range(M.shape[0]):
        try: reps.append(np.asarray(fn(w0 * M[b]), float))
        except Exception: reps.append(np.full(est.shape, np.nan))
    return est, np.array(reps)

def ci(reps, q=(2.5, 97.5)):
    return np.nanpercentile(reps, q, axis=0)

def f1(x, d=1):
    return f"{x:.{d}f}"

def fci(e, l, h, d=1):
    return f"{e:.{d}f} ({l:.{d}f} to {h:.{d}f})"

def wlogit(X, y, w, iters=60, ridge=1e-9):
    """weighted logistic regression (Newton); X includes intercept column; weights scaled to mean 1 over positive weights"""
    w = w / w[w > 0].mean(); b = np.zeros(X.shape[1])
    for _ in range(iters):
        eta = np.clip(X @ b, -30, 30); p = 1 / (1 + np.exp(-eta)); v = w * p * (1 - p)
        g = X.T @ (w * (y - p)); H = (X * v[:, None]).T @ X + ridge * np.eye(X.shape[1])
        st = np.linalg.solve(H, g); b = b + st
        if np.max(np.abs(st)) < 1e-9: break
    return b

def wauc(y, s, w):
    o = np.argsort(s, kind='stable'); y = y[o]; w = w[o]; s = s[o]
    pos = w * y; neg = w * (1 - y)
    # ties: average rank treatment via grouping equal scores
    u, idx = np.unique(s, return_index=True)
    cn_tot = np.cumsum(neg)
    # cumulative negatives strictly below each unique score
    grp = np.searchsorted(u, s)
    negs = np.bincount(grp, weights=neg, minlength=len(u)); poss = np.bincount(grp, weights=pos, minlength=len(u))
    below = np.cumsum(negs) - negs
    return np.sum(poss * (below + 0.5 * negs)) / (pos.sum() * neg.sum())

def wC(t, e, score, w):
    o = np.argsort(t, kind='stable'); t, e, score, w = t[o], e[o], score[o], w[o]
    num = 0.0; den = 0.0
    for i in np.where((e == 1) & (w > 0))[0]:
        m = (t > t[i]) & (w > 0); ww = w[i] * w[m]; s = score[m]
        num += np.sum(ww * ((score[i] > s) + 0.5 * (score[i] == s))); den += np.sum(ww)
    return num / den
