import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
# Analyses 1-3: threshold re-derivation inside each replicate, stability across cycles, detection-versus-testing-burden curves
import sys, os, time
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Rcommon.py')).read())
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
OUTS = {'bnp_hi': 'NT-proBNP', 'tnt_hi': 'hs-cTnT', 'any_hi': 'either (NT-proBNP or hs-cTnT)'}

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

RESULT = {'1_rederived': {}, '2_cycle': {}, '3_curves': {}, '3_burden_levels': {}}
t0 = time.time()
# ---------------------------------------------------------------- analysis 1
for pn in ['guideline', 'all', 'hsi']:
    D = pops2[pn]; M = mults(D, NB, 20261212 + len(pn))
    for y in OUTS:
        est, reps, estF, repsF = run_strat(D, y, M, pn + y)
        RESULT['1_rederived'][f'{pn}_{y}'] = summarise(est, reps, estF, repsF)
        d = RESULT['1_rederived'][f'{pn}_{y}']
        print(pn, y, 'fib', fci(d['det_fib']['est'], d['det_fib']['lo'], d['det_fib']['hi']), 'thr', fci(d['thr']['est'], d['thr']['lo'], d['thr']['hi'], 2), 'diff', fci(d['d_fib_thr']['est'], d['d_fib_thr']['lo'], d['d_fib_thr']['hi']), 'age', d['agecut']['est'], 'dage', fci(d['d_fib_age']['est'], d['d_fib_age']['lo'], d['d_fib_age']['hi']), round(time.time() - t0), flush=True)
json.dump(RESULT, open(os.path.join(RES, 'R01_burden.json'), 'w'), indent=1)
# ---------------------------------------------------------------- analysis 2 (cycles)
for pn in ['guideline', 'all']:
    for c, cl in zip('ABC', ['1999-2000', '2001-2002', '2003-2004']):
        D = pops2[pn]; D = D[D.cycle == c].reset_index(drop=True); M = mults(D, NB, 777 + ord(c))
        for y in OUTS:
            est, reps, estF, repsF = run_strat(D, y, M, '')
            RESULT['2_cycle'][f'{pn}_{cl}_{y}'] = dict(n=len(D), n_events=int(D[y].sum()), **summarise(est, reps, estF, repsF))
            d = RESULT['2_cycle'][f'{pn}_{cl}_{y}']
            print('cycle', pn, cl, y, 'thr', fci(d['thr']['est'], d['thr']['lo'], d['thr']['hi'], 2), 'age', d['agecut']['est'], 'dthr', fci(d['d_fib_thr']['est'], d['d_fib_thr']['lo'], d['d_fib_thr']['hi']), 'dage', fci(d['d_fib_age']['est'], d['d_fib_age']['lo'], d['d_fib_age']['hi']), flush=True)
json.dump(RESULT, open(os.path.join(RES, 'R01_burden.json'), 'w'), indent=1)
# ---------------------------------------------------------------- analysis 3 (curves) guideline-indicated adults
THR = np.round(np.arange(1.0, 10.0001, 0.1), 1); AGES = np.arange(30, 81); F4 = np.round(np.arange(0.5, 6.01, 0.1), 1)
BURD = [30, 35, 40]
for pn in ['guideline']:
    D = pops2[pn]; M = mults(D, NB, 4242)
    for y in OUTS:
        P = setup(D, y); w0 = P['w']; hf = P['hf']; m1 = hf >= 5; below = ~m1; age = P['age']; f4 = P['f4']
        MT = (hf[None, :] >= THR[:, None]).astype(float)
        MA = (m1[None, :] | (below[None, :] & (age[None, :] >= AGES[:, None]))).astype(float)
        MF = (m1[None, :] | (below[None, :] & (f4[None, :] >= F4[:, None]))).astype(float)
        fp = P['fp'].astype(float); f267 = P['f267'] & below
        def curves(W):
            W = W * P['ok']; T = W.sum(); Wy = W * P['y']; Y = Wy.sum()
            out = [100 * (MT @ W) / T, 100 * (MT @ Wy) / Y, 100 * (MA @ W) / T, 100 * (MA @ Wy) / Y, 100 * (MF @ W) / T, 100 * (MF @ Wy) / Y]
            m2 = m1 | P['fp']; m3 = m1 | f267
            out.append(np.array([100 * W[m1].sum() / T, 100 * Wy[m1].sum() / Y, 100 * W[m2].sum() / T, 100 * Wy[m2].sum() / Y, 100 * W[m3].sum() / T, 100 * Wy[m3].sum() / Y]))
            return np.concatenate(out)
        est, reps = rboot(w0, M, curves); lo, hi = ci(reps)
        nT, nA, nF = len(THR), len(AGES), len(F4)
        sl = np.cumsum([0, nT, nT, nA, nA, nF, nF, 6])
        names = ['thr_tested', 'thr_det', 'age_tested', 'age_det', 'f4_tested', 'f4_det', 'points']
        C = {n: dict(est=est[sl[i]:sl[i + 1]].tolist(), lo=lo[sl[i]:sl[i + 1]].tolist(), hi=hi[sl[i]:sl[i + 1]].tolist()) for i, n in enumerate(names)}
        RESULT['3_curves'][y] = dict(THR=THR.tolist(), AGES=AGES.tolist(), F4=F4.tolist(), **C)
        # matched-burden operating points (derived inside each replicate)
        def levels(W):
            W = W * P['ok']; T = W.sum(); Wy = W * P['y']; Y = Wy.sum(); res = []
            o = P['o_hf']; cw = np.cumsum(W[o]) / T; cy = np.cumsum(Wy[o]) / Y
            oa = P['oa']; ca = np.cumsum(W[oa]) / T; cay = np.cumsum(Wy[oa]) / Y
            of = np.where(below)[0]; of = of[np.argsort(-f4[of], kind='stable')]; cf = np.cumsum(W[of]) / T; cfy = np.cumsum(Wy[of]) / Y
            g = W[m1].sum() / T; gy = Wy[m1].sum() / Y
            for b in BURD:
                bb = b / 100; k = min(np.searchsorted(cw, bb), len(o) - 1); dt = cy[k]
                ka = min(np.searchsorted(ca, bb - g), len(oa) - 1); da = gy + cay[ka] if bb > g else gy
                kf = min(np.searchsorted(cf, bb - g), len(of) - 1); df_ = gy + cfy[kf] if bb > g else gy
                res += [100 * dt, 100 * da, 100 * df_, 100 * (df_ - dt), 100 * (da - dt), 100 * (df_ - da), hf[o][k], age[oa][ka], f4[of][kf]]
            return np.array(res)
        est, reps = rboot(w0, M, levels); lo, hi = ci(reps)
        nm = ['det_lower_threshold', 'det_age_extension', 'det_fib4_ranked_extension', 'diff_fib4rank_minus_threshold', 'diff_age_minus_threshold', 'diff_fib4rank_minus_age', 'threshold_value', 'age_cutoff', 'fib4_cutoff']
        RESULT['3_burden_levels'][y] = {str(b): {nm[j]: dict(est=float(est[9 * i + j]), lo=float(lo[9 * i + j]), hi=float(hi[9 * i + j])) for j in range(9)} for i, b in enumerate(BURD)}
        print('curves/levels', y, round(time.time() - t0), flush=True)
json.dump(RESULT, open(os.path.join(RES, 'R01_burden.json'), 'w'), indent=1)
# CSV of curve data
import csv
rows = []
for y in OUTS:
    C = RESULT['3_curves'][y]
    for i, t in enumerate(C['THR']): rows.append([y, 'lower_PREVENT-HF_threshold', t, C['thr_tested']['est'][i], C['thr_tested']['lo'][i], C['thr_tested']['hi'][i], C['thr_det']['est'][i], C['thr_det']['lo'][i], C['thr_det']['hi'][i]])
    for i, a in enumerate(C['AGES']): rows.append([y, 'gate_plus_age_ge', a, C['age_tested']['est'][i], C['age_tested']['lo'][i], C['age_tested']['hi'][i], C['age_det']['est'][i], C['age_det']['lo'][i], C['age_det']['hi'][i]])
    for i, a in enumerate(C['F4']): rows.append([y, 'gate_plus_FIB4_ge', a, C['f4_tested']['est'][i], C['f4_tested']['lo'][i], C['f4_tested']['hi'][i], C['f4_det']['est'][i], C['f4_det']['lo'][i], C['f4_det']['hi'][i]])
    p = C['points']['est']; pl = C['points']['lo']; ph = C['points']['hi']
    for j, nm_ in enumerate(['gate_5pct_only', 'gate_plus_FIB4_positive_(1.3/2.0)', 'gate_plus_FIB4_ge_2.67']):
        rows.append([y, nm_, '', p[2 * j], pl[2 * j], ph[2 * j], p[2 * j + 1], pl[2 * j + 1], ph[2 * j + 1]])
with open(os.path.join(RES, 'R01_curve_data.csv'), 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['outcome', 'strategy', 'parameter', 'pct_tested', 'pct_tested_lo', 'pct_tested_hi', 'pct_detected', 'pct_detected_lo', 'pct_detected_hi']); w.writerows(rows)
print('DONE', round(time.time() - t0))
