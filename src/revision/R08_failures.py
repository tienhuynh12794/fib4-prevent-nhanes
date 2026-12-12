import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
# Analysis 8: non-estimable bootstrap replicates for the sparse (Firth) analyses and replicates without events
import sys, os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Rcommon.py')).read())
f18 = open(os.path.join(SRC_DIR, '18_firth.py')).read(); exec(f18[f18.index('from scipy.optimize'):f18.index("F={'dp1'")])
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
LOG = []; _boot = boot
def boot(df, fn, w='w'):
    r = _boot(df, fn, w); L = np.asarray(LAST).reshape(len(LAST), -1)
    LOG.append((len(df), int(np.isnan(L).any(1).sum()), int((~np.isfinite(L)).any(1).sum()), int((np.abs(np.nan_to_num(L)) > 10).any(1).sum()))); return r
F = {'dp1': {}, 'dp2': {}}; names = []
pops1 = {'guideline': dc[dc.ckm_fib4], 'all': dc, 'hsi': dc[dc.masld]}
for pn, D in pops1.items():
    for dec, (lo, hi) in {'initiation': (3, 5), 'intensification': (5, 10)}.items():
        band = D[(D.prev_ascvd >= lo) & (D.prev_ascvd < hi)]
        boot(band, lambda g: firth_cox(g[['fib4_pos', 'lp']].values.astype(float), g.t.values, (g.ev == 1).values.astype(float), g.w.values)[0]); names.append(f'Firth Cox HR {pn} {dec}')
cols = ['fib4_pos', 'age', 'age2', 'fem', 'hlp']
for pn in ['guideline', 'all', 'hsi']:
    D = pops2[pn]
    for y in ['bnp_hi', 'tnt_hi', 'any_hi', 'tni_hi']:
        s = D[D[y].notna() & (D.prev_hf < 5)]
        boot(s, lambda g: firth_logit(g[cols].values.astype(float), g[y].values.astype(float), g.w_bnp.values), w='w_bnp'); names.append(f'Firth logistic OR {pn} {y}')
        # plain weighted logistic as in the main table
        boot(s, lambda g: sm.GLM(g[y], sm.add_constant(g[cols].astype(float)), family=sm.families.Binomial(), freq_weights=g.w_bnp / g.w_bnp.mean()).fit().params['fib4_pos'], w='w_bnp'); names.append(f'Plain weighted logistic OR {pn} {y}')
R = [dict(analysis=n, n=l[0], replicates_with_exception_or_nan=l[1], nonfinite=l[2], abs_log_effect_gt_10=l[3]) for n, l in zip(names, LOG)]
# replicates with zero events in the FIB-4 positive group (resampling with the same Rao-Wu scheme)
Z = []
for pn, D in pops1.items():
    for dec, (lo, hi) in {'initiation': (3, 5), 'intensification': (5, 10)}.items():
        band = D[(D.prev_ascvd >= lo) & (D.prev_ascvd < hi)].reset_index(drop=True); M = mults(band, NB, 11)
        for lab, col in [('10y', 'cvd10n'), ('all_followup', 'cvd_death')]:
            ev = ((band.fib4_pos == 1) & (band[col] == 1)).values.astype(float); k = (M @ ev == 0).sum()
            Z.append(dict(analysis=f'{pn} {dec} CVD deaths ({lab}) among FIB-4 positive', observed=int(ev.sum()), replicates_with_zero_events=int(k)))
for pn in ['guideline', 'all']:
    D = pops2[pn]
    for y in ['tnt_hi', 'tni_hi', 'any_hi', 'bnp_hi']:
        s = D[D[y].notna() & (D.prev_hf < 5)].reset_index(drop=True); M = mults(s, NB, 12)
        ev = ((s.fib4_pos == 1) & (s[y] == 1)).values.astype(float); evn = ((s.fib4_pos == 0) & (s[y] == 1)).values.astype(float)
        Z.append(dict(analysis=f'{pn} {y} elevated among FIB-4 positive below gate', observed=int(ev.sum()), replicates_with_zero_events=int((M @ ev == 0).sum()), replicates_with_zero_events_in_negatives=int((M @ evn == 0).sum())))
json.dump({'failures': R, 'zero_event_replicates': Z}, open(os.path.join(RES, 'R08_failures.json'), 'w'), indent=1)
for r in R + Z: print(r)
