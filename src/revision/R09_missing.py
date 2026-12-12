import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
# Analysis 9: flow, reasons for exclusion, included vs excluded
import sys, os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Rcommon.py')).read())
d = pd.read_pickle(os.path.join(W0, 'derived.pkl'))
OUT = {}
fl = {}
a = d.age.between(30, 79); fl['all_participants'] = len(d)
fl['age_30_79'] = int(a.sum()); m = a & (d.w > 0); fl['age_30_79_examined(MEC weight>0)'] = int(m.sum())
m2 = m & ~d.cvd_hx; fl['no_prior_CVD(MI,angina,CHD,stroke,HF)'] = int(m2.sum())
E = m2 & d.RIDEXPRG.ne(1); fl['not_pregnant=E (examined adults 30-79 without CVD)'] = int(E.sum())
reasons = {'no_linked_mortality_eligibility': E & ~d.elig.eq(1), 'missing_PREVENT_input_any': E & d.prev_ascvd.isna(), 'missing_FIB4_input_any': E & d.fib4.isna()}
for k, v in reasons.items(): fl['excluded_reason_' + k + ' (not mutually exclusive)'] = int(v.sum())
inputs = {'total cholesterol': d.LBXTC, 'HDL': d.hdl, 'systolic BP': d.sbp, 'BMI': d.BMXBMI, 'eGFR (creatinine)': d.egfr}
for k, v in inputs.items(): fl['among_E_missing_' + k] = int((E & v.isna()).sum())
for k, v in {'AST': d.LBXSASSI, 'ALT': d.LBXSATSI, 'platelets': d.LBXPLTSI}.items(): fl['among_E_missing_' + k] = int((E & v.isna()).sum())
base = E & d.elig.eq(1) & d.prev_ascvd.notna() & d.fib4.notna(); fl['included_in_analytic_base'] = int(base.sum())
fl['sequential_after_mortality_eligibility'] = int((E & d.elig.eq(1)).sum()); fl['sequential_after_PREVENT_inputs'] = int((E & d.elig.eq(1) & d.prev_ascvd.notna()).sum())
fl['statin_users_excluded_from_statin_cohort'] = int((base & d.statin).sum()); fl['statin_naive'] = int((base & ~d.statin).sum())
fl['statin_cohort_after_decision_exclusions'] = len(dc)
bm = base & ~d.hf_hx; fl['biomarker_eligible(base without HF history)'] = int(bm.sum()); bm2 = bm & d.SSBNP.notna() & (d.w_bnp > 0)
fl['biomarker_cohort(NT-proBNP and surplus weight available)'] = int(bm2.sum()); fl['biomarker_eligible_without_NTproBNP'] = int((bm & ~(d.SSBNP.notna() & (d.w_bnp > 0))).sum())
fl['hf_history_in_base'] = int((base & d.hf_hx).sum())
OUT['flow'] = fl
race = {1: 'Mexican American', 2: 'Other Hispanic', 3: 'Non-Hispanic White', 4: 'Non-Hispanic Black', 5: 'Other'}
def tabl(g1, g0, w, lab1, lab0):
    rows = {}
    def wm(x, g): s = g & x.notna(); return float(np.average(x[s], weights=w[s]))
    def wsd(x, g): s = g & x.notna(); mu = np.average(x[s], weights=w[s]); return float(np.sqrt(np.average((x[s] - mu) ** 2, weights=w[s])))
    def add(name, x, binary=False):
        a1, a0 = wm(x, g1), wm(x, g0)
        sd = np.sqrt((wsd(x, g1) ** 2 + wsd(x, g0) ** 2) / 2)
        rows[name] = {lab1: round(100 * a1 if binary else a1, 1), lab0: round(100 * a0 if binary else a0, 1), 'SMD': round(float((a1 - a0) / sd), 3)}
    add('age_mean', d.age); add('female_pct', d.female.astype(float), True)
    for k, v in race.items(): add('race_' + v + '_pct', (d.RIDRETH1 == k).astype(float), True)
    add('diabetes_pct', d.dm.astype(float), True); add('BMI_mean', d.BMXBMI); add('SBP_mean', d.sbp); add('current_smoker_pct', d.smoke.astype(float), True); add('statin_use_pct', d.statin.astype(float), True)
    add('all_PREVENT_inputs_available_pct', d.prev_ascvd.notna().astype(float), True); add('FIB4_available_pct', d.fib4.notna().astype(float), True)
    rows['n_unweighted'] = {lab1: int(g1.sum()), lab0: int(g0.sum())}
    return rows
OUT['included_vs_excluded_E'] = tabl(base, E & ~base, d.w.fillna(0).values, 'included', 'excluded')
OUT['biomarker_with_vs_without_NTproBNP'] = tabl(bm2, bm & ~bm2, d.w.fillna(0).values, 'with_NTproBNP', 'without_NTproBNP')
json.dump(OUT, open(os.path.join(RES, 'R09_missing.json'), 'w'), indent=1)
for k, v in fl.items(): print(k, v)
print(json.dumps(OUT['included_vs_excluded_E'], indent=0)); print(json.dumps(OUT['biomarker_with_vs_without_NTproBNP'], indent=0))
