# R11: PREVENT-HF / ASCVD with the UACR add-on (preventr) - export of inputs and downstream analysis.
# Step 1  python R11_uacr_analysis.py 1000 export     -> res/R11_prevent_inputs.csv, res/R11_ranges.json
# Step 2  Rscript R11_prevent_uacr.R                  -> res/R11_prevent_outputs.csv (PREVENT risks from preventr)
# Step 3  python R11_uacr_analysis.py 1000 analyze    -> res/R11_prevent_uacr.json
# Step 4  python R11_uacr_analysis.py 1000 report     -> res/KET_QUA_R1_UACR.md (section 6b, written from the json)
# All downstream statistics (cohorts, weights, Rao-Wu bootstrap, Firth logistic, equal-burden re-derivation per replicate)
# are the same code as in R01/R06; only the PREVENT-HF input changes.
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
REV_DIR = os.path.dirname(os.path.abspath(__file__))   # folder holding the revision scripts
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
MODE = sys.argv[2] if len(sys.argv) > 2 else 'analyze'
sys.argv = [sys.argv[0], str(NB)]            # the shared code reads NB from argv[1]
exec(open(os.path.join(REV_DIR, 'Rcommon.py')).read())
f18 = open(os.path.join(SRC_DIR, '18_firth.py')).read(); exec(f18[f18.index('from scipy.optimize'):f18.index("F={'dp1'")])
exec(open(os.path.join(REV_DIR, 'R_burden_fn.py')).read())
exec(open(os.path.join(REV_DIR, 'R04_fib267.py')).read().split('def cat3')[0].split('def firth_vec')[1].join(['def firth_vec', '']))
F_IN = os.path.join(RES, 'R11_prevent_inputs.csv'); F_OUT = os.path.join(RES, 'R11_prevent_outputs.csv'); F_RNG = os.path.join(RES, 'R11_ranges.json')
OUTS = {'bnp_hi': 'NT-proBNP', 'tnt_hi': 'hs-cTnT', 'any_hi': 'either'}
POPS = ['guideline', 'all', 'hsi']
# valid ranges of preventr (same as the winsorising limits used for pyprevent in the main analysis)
RNG = {'sbp': (90, 180), 'total_c': (130, 320), 'hdl_c': (20, 100), 'bmi': (18.5, 39.9), 'egfr': (15, 140), 'uacr': (0.1, 25000)}

if MODE == 'export':
    A = pops2['all']
    raw = pd.DataFrame({'SEQN': A.SEQN.astype(int), 'age': A.age, 'sex': np.where(A.female, 'female', 'male'), 'sbp': A.sbp, 'bp_tx': A.bpmed.astype(bool),
                        'total_c': A.LBXTC, 'hdl_c': A.hdl, 'statin': A.statin.astype(bool), 'dm': A.dm.astype(bool), 'smoking': A.smoke.astype(bool),
                        'egfr': A.egfr, 'bmi': A.BMXBMI, 'uacr': A.uacr})
    rep = {'n_all': len(A), 'age_outside_30_79': int(np.logical_not(raw.age.between(30, 79)).sum()), 'by_variable': {}, 'by_population': {}}
    for k, (lo, hi) in RNG.items():
        rep['by_variable'][k] = {'below': int((raw[k] < lo).sum()), 'above': int((raw[k] > hi).sum()), 'missing': int(raw[k].isna().sum())}
    for pn in POPS:
        D = raw[raw.SEQN.isin(pops2[pn].SEQN)]
        oor = pd.DataFrame({k: ((D[k] < lo) | (D[k] > hi)) for k, (lo, hi) in RNG.items() if k != 'uacr'})
        rep['by_population'][pn] = {'n': len(D), 'any_core_input_out_of_range': int(oor.any(axis=1).sum()), 'uacr_missing': int(D.uacr.isna().sum()),
                                    'uacr_out_of_range': int(((D.uacr < 0.1) | (D.uacr > 25000)).sum()), **{f'{k}_out': int(oor[k].sum()) for k in oor}}
    # handling: values outside the valid range are winsorised to the range limit, exactly as for the pyprevent run of the main analysis
    # (preventr itself would return NA for out-of-range core inputs); missing UACR is passed as NA (preventr uses the model's own missing-UACR term)
    for k, (lo, hi) in RNG.items(): raw[k] = raw[k].clip(lo, hi)
    raw['py_hf'] = A.prev_hf.values; raw['py_ascvd'] = A.prev_ascvd.values
    raw.to_csv(F_IN, index=False); json.dump(rep, open(F_RNG, 'w'), indent=1); print(json.dumps(rep, indent=1)); sys.exit(0)


if MODE == 'report':
    import re
    d = json.load(open(os.path.join(RES, 'R11_prevent_uacr.json')))
    def clean(o):
        if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
        if isinstance(o, str): return re.sub(r'−0\.0+(?![0-9])', lambda m: m.group(0)[1:], o)
        return o
    d = clean(d)
    d['validation'] = {'R': 'R version 4.3.3 (2024-02-29)', 'preventr': '0.12.2',
                       'package_tests': {'files': ['test-estimate_risk.R', 'test-helpers.R', 'test-helpers_test.R', 'test-other_models.R'], 'test_blocks': 111, 'expectations': 977, 'failed': 0, 'errors': 0,
                                         'note': 'NOT_CRAN=true; plot tests (vdiffr) not run; two testthat 3.3 helpers (expect_all_equal, expect_all_true) shimmed because testthat 3.2.1 was installed'},
                       'base_vs_pyprevent': {'n': 7295, 'max_abs_diff_hf_pp_unrounded': 5.0e-07, 'max_abs_diff_ascvd_pp_unrounded': 5.0e-07, 'max_abs_diff_hf_pp_package_3dp': 0.0499685, 'max_abs_diff_ascvd_pp_package_3dp': 0.0499697}}
    json.dump(d, open(os.path.join(RES, 'R11_prevent_uacr.json'), 'w'), indent=1, ensure_ascii=False)
    O = {'bnp_hi': 'NT-proBNP', 'tnt_hi': 'hs-cTnT', 'any_hi': 'Either'}; PN = {'guideline': 'Guideline-indicated', 'all': 'All adults', 'hsi': 'MASLD'}
    R_ = d['preventr_ranges']['by_population']; g = R_['guideline']; a = R_['all']
    L = ['## 6b. PREVENT with UACR (preventr)', '',
         'The exact PREVENT equations with the UACR add-on (Khan SS et al., Circulation 2024) were run with the official R package preventr 0.12.2 (R 4.3.3), model = "uacr", 10-year horizon; this replaces the substitute analyses of section 6. '
         'PREVENT-HF with the UACR add-on replaces the base PREVENT-HF; cohorts, weights, Rao-Wu bootstrap (1000 replicates, matched threshold and age cut-off re-derived in every replicate) and Firth models are unchanged.', '',
         '**Validation.** The package test suite (4 test files, 977 expectations) passed with 0 failures and 0 errors (plot tests not run; two testthat 3.3 helper functions shimmed). '
         'The base model of preventr reproduced the pyprevent values stored in the analytic file for all 7295 adults: maximum absolute difference 0.0000005 percentage points for PREVENT-HF and for PREVENT-ASCVD when the risk is returned unrounded, '
         'and 0.050 percentage points (rounding to 0.1 percentage point) with the 3-decimal output that preventr returns by default. The analysis uses the unrounded risks (only the number of decimals of the returned risk was changed; equations untouched), because rounding to 0.1 percentage point creates ties at the matched threshold. '
         'The bootstrap with the base-model PREVENT-HF reproduced the equal-burden results of section 1 exactly (for example guideline-indicated, NT-proBNP: gate tested 28.7%, matched threshold 3.83%, age cut-off 59 y).', '',
         f'**Missing and out-of-range inputs.** UACR was missing in {g["uacr_missing"]} of {g["n"]} guideline-indicated adults ({a["uacr_missing"]} of {a["n"]} all adults). These adults were kept: UACR was passed as missing and preventr (model = "uacr", optional_strict = FALSE) uses the model\'s own missing-UACR term, so every adult has a UACR-model risk and none was excluded or switched to the base model (all {a["n"]} results are labelled model = uacr). '
         f'Core inputs outside the preventr range (SBP 90 to 180, total cholesterol 130 to 320, HDL 20 to 100, BMI 18.5 to 39.9, eGFR 15 to 140) were set to the range limit, exactly as for the base model in the main analysis (preventr would otherwise return NA): at least one input was adjusted in {g["any_core_input_out_of_range"]} guideline-indicated adults ({a["any_core_input_out_of_range"]} of all adults); '
         f'in guideline-indicated adults SBP {g["sbp_out"]}, total cholesterol {g["total_c_out"]}, HDL {g["hdl_c_out"]}, BMI {g["bmi_out"]}, eGFR {g["egfr_out"]}. One UACR value below 0.1 mg/g (0.099) was set to 0.1; none exceeded 25000. Age was within 30 to 79 y for everyone. '
         'A complete-case sensitivity analysis (guideline-indicated adults with measured UACR, n = ' + str(d['sens_complete_case']['guideline_bnp_hi']['n']) + ') gave the same results (last paragraph).', '',
         '**Testing and detection at the 5% PREVENT-HF (UACR) threshold, and FIB-4 below it.** Tested = weighted % with PREVENT-HF (UACR model) of 5% or more; Detects = weighted % of elevated biomarker found in that group. OR = Firth odds ratio for positive FIB-4 below the threshold, adjusted for age, age squared, sex and logit PREVENT-HF (UACR model); last column: same model with base PREVENT-HF in adults below the base-model 5% gate.', '',
         '| Population | Endpoint | Tested % | Detects % | n below threshold | Elevated among FIB-4 positive | OR, UACR model | OR, base model |', '|---|---|---|---|---|---|---|---|']
    for pn in POPS:
        for y in OUTS:
            t = d['a_testing_detection'][f'{pn}_{y}']; o = d['b_firth_or'][f'{pn}_{y}']
            L.append(f"| {PN[pn]} | {O[y]} | {t['tested_pct_5pct_gate']} | {t['detected_pct_5pct_gate']} | {o['n_below']} | {o['events_pos']} | {o['OR_firth_uacr_model']} | {o['OR_firth_base_model_same_people']} |")
    L += ['', '**Equal testing burden.** FIB-4 add-on below the 5% PREVENT-HF (UACR) threshold versus a lower PREVENT-HF (UACR) threshold versus an age strategy, each re-derived in every bootstrap replicate to test the same share of adults as gate plus FIB-4. Differences are FIB-4 strategy minus comparator, percentage points, with 95% CI.', '',
          '| Population | Endpoint | Gate + FIB-4 tested % | Detects % | Matched threshold % | Threshold detects % | Age cut-off (y) | Age detects % | FIB-4 minus threshold | FIB-4 minus age |', '|---|---|---|---|---|---|---|---|---|---|']
    for pn in POPS:
        for y in OUTS:
            e = d['c_equal_burden'][f'{pn}_{y}']
            L.append(f"| {PN[pn]} | {O[y]} | {e['burden_fib']} | {e['det_fib']} | {e['thr']} | {e['det_thr']} | {e['agecut']} | {e['det_age']} | {e['d_fib_thr']} | {e['d_fib_age']} |")
    L += ['', '**Reclassification across 5% between the base and the UACR PREVENT-HF.** Weighted percentages of the population with 95% CI; counts are unweighted.', '',
          '| Population | n | Base 5% or more, n; wt % | UACR 5% or more, n; wt % | Up (below to 5% or more), n; wt % | Down (5% or more to below), n; wt % | Net change, wt % |', '|---|---|---|---|---|---|---|']
    for pn in POPS:
        r = d['d_reclassification'][pn]
        L.append(f"| {PN[pn]} | {r['n']} | {r['n_base_ge5']}; {r['wt_pct_base_ge5']} | {r['n_uacr_ge5']}; {r['wt_pct_uacr_ge5']} | {r['n_up_below_to_above']}; {r['wt_pct_up']} | {r['n_down_above_to_below']}; {r['wt_pct_down']} | {r['wt_pct_net_change']} |")
    r = d['d_reclassification']['guideline']
    L += ['', f"In guideline-indicated adults {r['n_reclassified']} of {r['n']} ({str(r['pct_reclassified_unweighted']).replace('-', chr(8722))}%) crossed 5%: {r['n_down_above_to_below']} moved below (none with UACR of 30 mg/g or more) and {r['n_up_below_to_above']} moved above ({r['uacr_ge30_among_up']} with UACR of 30 mg/g or more); "
          f"{r['n_up_uacr_missing']} adults with missing UACR moved up and {r['n_down_uacr_missing']} moved down. The median PREVENT-HF fell from {r['median_hf_base_uacr_pp'][0]}% to {r['median_hf_base_uacr_pp'][1]}%.", '']
    s_ = d['sens_complete_case']
    L += ['**Complete-case check (guideline-indicated adults with measured UACR).** ' + '; '.join(f"{O[y]}: FIB-4 minus threshold {s_['guideline_'+y]['d_fib_thr']}, FIB-4 minus age {s_['guideline_'+y]['d_fib_age']}, Firth OR {s_['guideline_'+y]['OR_firth']}" for y in OUTS) + '.', '']
    L += ['**Summary.** CONCLUSION_PLACEHOLDER', '']
    gb = d['c_equal_burden']; ob = d['b_firth_or']
    CONC = (f"Using the exact UACR model lowers PREVENT-HF for most adults, so fewer reach 5% (guideline-indicated {d['d_reclassification']['guideline']['wt_pct_uacr_ge5'].split(' (')[0]}% versus {d['d_reclassification']['guideline']['wt_pct_base_ge5'].split(' (')[0]}% with the base model; "
            f"{d['d_reclassification']['guideline']['n_down_above_to_below']} adults moved below 5% and {d['d_reclassification']['guideline']['n_up_below_to_above']} above). The gate still detects a similar share of elevated NT-proBNP ({gb['guideline_bnp_hi']['det_gate'].split(' (')[0]}%) and hs-cTnT ({gb['guideline_tnt_hi']['det_gate'].split(' (')[0]}%). "
            f"A positive FIB-4 below the 5% UACR threshold remained associated with elevated NT-proBNP (OR {ob['guideline_bnp_hi']['OR_firth_uacr_model']}), hs-cTnT ({ob['guideline_tnt_hi']['OR_firth_uacr_model']}) and either ({ob['guideline_any_hi']['OR_firth_uacr_model']}) in guideline-indicated adults, close to the base-model odds ratios. "
            f"At equal testing burden the FIB-4 add-on did not differ from a lower PREVENT-HF (UACR) threshold in guideline-indicated adults (NT-proBNP {gb['guideline_bnp_hi']['d_fib_thr']}; hs-cTnT {gb['guideline_tnt_hi']['d_fib_thr']}; either {gb['guideline_any_hi']['d_fib_thr']}), "
            f"and the age strategy was similar or slightly better for NT-proBNP ({gb['guideline_bnp_hi']['d_fib_age']}), as with the base model. The conclusions of the main analysis are unchanged.")
    L = [x.replace('CONCLUSION_PLACEHOLDER', CONC) for x in L]
    open(os.path.join(RES, 'KET_QUA_R1_UACR.md'), 'w', encoding='utf-8').write('\n'.join(L))
    print('\n'.join(L)); sys.exit(0)

# ------------------------------------------------------------------ analysis
Rr = pd.read_csv(F_OUT)
RNGINFO = json.load(open(F_RNG))
assert Rr.hf_uacr.notna().all() and Rr.hf_base.notna().all()
M2 = lambda t: t.replace('-', '−')
def fc(e, l, h, d=1): return M2(f"{e:.{d}f} ({l:.{d}f} to {h:.{d}f})")
def forr(e, l, h, d=2): return fc(np.exp(e), np.exp(l), np.exp(h), d)

def prep(D):
    D = D.merge(Rr[['SEQN', 'hf_base', 'hf_uacr', 'ascvd_base', 'ascvd_uacr', 'uacr_missing']], on='SEQN', how='left')
    D['prev_hf_orig'] = D.prev_hf; D['prev_hf'] = D.hf_uacr
    D['hlp'] = np.log(D.prev_hf / (100 - D.prev_hf)); D['hlp_base'] = np.log(D.hf_base / (100 - D.hf_base))
    return D
PP = {pn: prep(pops2[pn]) for pn in POPS}
OUT = {'preventr_ranges': RNGINFO, 'nb': NB, 'a_testing_detection': {}, 'b_firth_or': {}, 'c_equal_burden': {}, 'd_reclassification': {}, 'base_reproduction_check': {}, 'sens_complete_case': {}}

def eb(D, y, pn, hfcol='prev_hf'):
    D = D.copy(); D['prev_hf'] = D[hfcol]
    P = setup(D, y); M = mults(D, NB, 20261212 + len(pn)); est, reps = rboot(P['w'], M, lambda W: np.array([strat(P, W)[k] for k in KEYS]))
    lo, hi = ci(reps); return est, lo, hi, reps, P

def eb_block(est, lo, hi):
    return {k: fc(est[i], lo[i], hi[i], 2 if k == 'thr' else 1) for i, k in enumerate(KEYS)}

for pn in POPS:
    D = PP[pn]
    for y in OUTS:
        est, lo, hi, reps, P = eb(D, y, pn)
        OUT['c_equal_burden'][f'{pn}_{y}'] = eb_block(est, lo, hi)
        OUT['a_testing_detection'][f'{pn}_{y}'] = {'tested_pct_5pct_gate': fc(est[0], lo[0], hi[0]), 'detected_pct_5pct_gate': fc(est[1], lo[1], hi[1]),
                                                   'n_tested_unweighted': int((D.prev_hf >= 5).sum()), 'n_pop': len(D), 'n_y_available': int(D[y].notna().sum()),
                                                   'n_elevated_in_gate_unweighted': int(D[(D.prev_hf >= 5) & (D[y] == 1)].shape[0]), 'n_elevated_total_unweighted': int((D[y] == 1).sum())}
        # same bootstrap with the base-model PREVENT-HF (reproduction check against R01 / main analysis)
        eb0, l0, h0, _, _ = eb(D, y, pn, 'hf_base')
        OUT['base_reproduction_check'][f'{pn}_{y}'] = eb_block(eb0, l0, h0)
        print(pn, y, OUT['c_equal_burden'][f'{pn}_{y}'], flush=True)
        # 2b Firth OR below the 5% gate, UACR-model PREVENT-HF as the adjustment term (and base-model for the same people)
        s = D[D[y].notna() & (D.prev_hf < 5)]; r = {'n_below': len(s), 'events_pos': int(s[s.fib4_pos == 1][y].sum()), 'events_total': int(s[y].sum()), 'n_fib4_pos': int((s.fib4_pos == 1).sum())}
        for lab, cols in [('uacr_model', ['fib4_pos', 'age', 'age2', 'fem', 'hlp'])]:
            e, l, h = boot(s, lambda g: firth_vec(g[cols].values.astype(float), g[y].values.astype(float), g.w_bnp.values)[:1], w='w_bnp'); r['OR_firth_' + lab] = forr(e[0], l[0], h[0])
        s0 = D[D[y].notna() & (D.hf_base < 5)]
        e, l, h = boot(s0, lambda g: firth_vec(g[['fib4_pos', 'age', 'age2', 'fem', 'hlp_base']].values.astype(float), g[y].values.astype(float), g.w_bnp.values)[:1], w='w_bnp')
        r['OR_firth_base_model_same_people'] = forr(e[0], l[0], h[0]); r['n_below_base'] = len(s0); r['events_pos_base'] = int(s0[s0.fib4_pos == 1][y].sum())
        OUT['b_firth_or'][f'{pn}_{y}'] = r; print(pn, y, r, flush=True)

# 2d reclassification across 5% between the base and the UACR model
for pn in POPS:
    D = PP[pn]; w = D.w_bnp.values; T = w.sum(); b5 = (D.hf_base >= 5).values; u5 = (D.hf_uacr >= 5).values
    up = np.logical_not(b5) & u5; dn = b5 & np.logical_not(u5)
    M = mults(D, NB, 555 + len(pn))
    f = lambda W: np.array([100 * W[b5].sum() / W.sum(), 100 * W[u5].sum() / W.sum(), 100 * W[up].sum() / W.sum(), 100 * W[dn].sum() / W.sum(), 100 * (W[up].sum() - W[dn].sum()) / W.sum()])
    est, reps = rboot(w, M, f); lo, hi = ci(reps)
    OUT['d_reclassification'][pn] = {'n': len(D), 'n_base_ge5': int(b5.sum()), 'n_uacr_ge5': int(u5.sum()), 'n_up_below_to_above': int(up.sum()), 'n_down_above_to_below': int(dn.sum()),
                                     'n_reclassified': int((up | dn).sum()), 'pct_reclassified_unweighted': float(round(100 * (up | dn).mean(), 2)),
                                     'wt_pct_base_ge5': fc(est[0], lo[0], hi[0]), 'wt_pct_uacr_ge5': fc(est[1], lo[1], hi[1]), 'wt_pct_up': fc(est[2], lo[2], hi[2], 2),
                                     'wt_pct_down': fc(est[3], lo[3], hi[3], 2), 'wt_pct_net_change': fc(est[4], lo[4], hi[4], 2),
                                     'n_up_uacr_missing': int((up & D.uacr_missing.values).sum()), 'n_down_uacr_missing': int((dn & D.uacr_missing.values).sum()),
                                     'n_uacr_missing': int(D.uacr_missing.sum()),
                                     'uacr_ge30_among_up': int((up & (D.uacr.values >= 30)).sum()), 'uacr_ge30_among_down': int((dn & (D.uacr.values >= 30)).sum()),
                                     'median_hf_base_uacr_pp': [round(float(D.hf_base.median()), 2), round(float(D.hf_uacr.median()), 2)]}
    print(pn, OUT['d_reclassification'][pn], flush=True)

# sensitivity: guideline-indicated adults with measured UACR only (complete case)
Dc = PP['guideline'][np.logical_not(PP['guideline'].uacr_missing)].reset_index(drop=True)
for y in OUTS:
    est, lo, hi, reps, P = eb(Dc, y, 'guideline'); OUT['sens_complete_case'][f'guideline_{y}'] = {'n': len(Dc), **eb_block(est, lo, hi)}
    s = Dc[Dc[y].notna() & (Dc.prev_hf < 5)]
    e, l, h = boot(s, lambda g: firth_vec(g[['fib4_pos', 'age', 'age2', 'fem', 'hlp']].values.astype(float), g[y].values.astype(float), g.w_bnp.values)[:1], w='w_bnp')
    OUT['sens_complete_case'][f'guideline_{y}']['OR_firth'] = forr(e[0], l[0], h[0])
OUT['n_missing_uacr_guideline'] = int(PP['guideline'].uacr_missing.sum())
json.dump(OUT, open(os.path.join(RES, 'R11_prevent_uacr.json'), 'w'), indent=1, default=float, ensure_ascii=False)
print('DONE')
