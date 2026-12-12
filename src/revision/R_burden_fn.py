import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
def prep_y(D, y):
    ok = D[y].notna().values
    yv = np.where(ok, D[y].values, 0.0)
    return dict(ok=ok.astype(float), y=yv, hf=D.prev_hf.values, fp=(D.fib4_pos.values == 1), age=D.age.values, f4=D.fib4.values,
                w=D.w_bnp.values, f267=(D.fib4.values >= 2.67))

def strat(P, W, thr_fixed=None, age_fixed=None):
    """all strategies for one weight vector. returns dict of scalars"""
    W = W * P['ok']; y = P['y']; hf = P['hf']; T = W.sum(); Wy = W * y; Y = Wy.sum()
    m1 = hf >= 5; m2 = m1 | P['fp']; t2 = W[m2].sum() / T
    o = P['o_hf']; cw = np.cumsum(W[o]) / T; k = min(np.searchsorted(cw, t2), len(o) - 1)
    thr = hf[o][k]; det_thr = np.cumsum(Wy[o])[k] / Y
    oa = P['oa']; ca = np.cumsum(W[oa]) / T; ka = min(np.searchsorted(ca, t2 - W[m1].sum() / T), len(oa) - 1)
    agec = P['age'][oa][ka]; det_age = (Wy[m1].sum() + np.cumsum(Wy[oa])[ka]) / Y
    det_f = Wy[m2].sum() / Y; det_g = Wy[m1].sum() / Y
    r = dict(burden_gate=100 * W[m1].sum() / T, det_gate=100 * det_g, burden_fib=100 * t2, det_fib=100 * det_f, thr=thr, det_thr=100 * det_thr,
             agecut=agec, det_age=100 * det_age, d_fib_thr=100 * (det_f - det_thr), d_fib_age=100 * (det_f - det_age), d_age_thr=100 * (det_age - det_thr))
    return r

def setup(D, y):
    P = prep_y(D, y)
    P['o_hf'] = np.argsort(-P['hf'], kind='stable')
    below = np.where(~(P['hf'] >= 5))[0]
    P['oa'] = below[np.argsort(-P['age'][below], kind='stable')]
    return P

KEYS = ['burden_gate', 'det_gate', 'burden_fib', 'det_fib', 'thr', 'det_thr', 'agecut', 'det_age', 'd_fib_thr', 'd_fib_age', 'd_age_thr']
def run_strat(D, y, M, label):
    P = setup(D, y); w0 = P['w']
    f = lambda W: np.array([strat(P, W)[k] for k in KEYS])
    est, reps = rboot(w0, M, f)
    # fixed-threshold variants: thresholds from the full sample applied in each replicate (burden then varies)
    r0 = strat(P, w0); thr0 = r0['thr']; age0 = r0['agecut']
    def fixed(W):
        W = W * P['ok']; T = W.sum(); Y = (W * P['y']).sum(); hf = P['hf']
        m1 = hf >= 5; mt = hf >= thr0; ma = m1 | ((P['age'] >= age0) & ~m1)
        return np.array([100 * W[mt].sum() / T, 100 * (W * P['y'])[mt].sum() / Y, 100 * W[ma].sum() / T, 100 * (W * P['y'])[ma].sum() / Y])
    estF, repsF = rboot(w0, M, fixed)
    # apply replicate-derived thresholds to the original sample (internal-validation style check)
    def oos(b):
        pass
    return est, reps, estF, repsF

def summarise(est, reps, estF, repsF):
    lo, hi = ci(reps); lo90, hi90 = ci(reps, (5, 95)); d = {}
    for i, k in enumerate(KEYS):
        d[k] = dict(est=float(est[i]), lo=float(lo[i]), hi=float(hi[i]), lo90=float(lo90[i]), hi90=float(hi90[i]), median=float(np.nanmedian(reps[:, i])), nfail=int(np.isnan(reps[:, i]).sum()))
    lo, hi = ci(repsF)
    d['fixed'] = dict(est=[float(x) for x in estF], lo=[float(x) for x in lo], hi=[float(x) for x in hi])
    return d

