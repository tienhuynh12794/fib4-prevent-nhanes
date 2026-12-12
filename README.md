# Fibrosis-4 index and PREVENT-based cardiac biomarker testing and statin recommendation tiers (NHANES 1999-2004)

Authors: Tien Manh Huynh, Hong Hieu Truong, Sang Quang Ly, Khanh-Van Thi Tran

This repository contains the Python code used for the analyses and figures of the article above. It reproduces, from the public NHANES 1999-2004 files and the linked mortality files, the survey-weighted analyses of the Fibrosis-4 index (FIB-4) at two decision points:

1. Statin initiation and intensification thresholds, defined by the 10-year PREVENT atherosclerotic cardiovascular disease (ASCVD) risk tiers, with 10-year cardiovascular death as the outcome.
2. Cardiac biomarker testing (NT-proBNP, high-sensitivity troponin T and I) below the 10-year PREVENT heart failure (PREVENT-HF) testing threshold of 5%.

No data are included in this repository. NHANES data and the linked mortality files are public and must be downloaded from the National Center for Health Statistics (see below).

## What the code does

- Builds one analytic file from the NHANES 1999-2000, 2001-2002 and 2003-2004 cycles (demographics, examination, laboratory, questionnaire, medication, surplus-serum NT-proBNP and troponin files) and the 2019 public-use linked mortality files, with pooled six-year survey weights (`01_build.py`).
- Derives eGFR (CKD-EPI 2021), FIB-4 and the other fibrosis scores, and the 10-year PREVENT-ASCVD and PREVENT-HF risks using the `pyprevent` package (inputs clipped to the validated ranges; an independent implementation of the ASCVD equation is run as a check), and defines cardiovascular and non-cardiovascular death (`02_derive.py`).
- Defines the guideline-indicated population (diabetes or two or more cardiometabolic risk factors), the steatotic liver disease (HSI-based MASLD) population and the statin decision cohort, and runs the main survey-weighted analyses: weighted Aalen-Johansen cumulative incidence, cause-specific Cox models, Firth-penalised models for sparse cells, logistic models below the PREVENT-HF gate, restricted cubic splines, interaction and sensitivity analyses, equal-burden comparisons of FIB-4 versus a lower PREVENT-HF threshold, and multiple imputation.
- Confidence intervals come from a Rao-Wu rescaled bootstrap that resamples primary sampling units within strata (percentile 95% intervals). The number of replicates is the first command-line argument of most scripts (default 1000).
- Produces the tables (JSON/CSV/text) and the figures of the main text and the supplement, and the additional analyses added during revision (`src/revision`).

All random number generators use fixed seeds (for example 2026 in `04_main.py`, 20261010 in `16_v2.py`, `comp_fib4.py`, `comp_fib4_sens.py` and `masld_v2.py`, 20261013 in `fig2_curves.py`, 20261104 in `30_review.py`), so results are reproducible for a given software environment and number of replicates. Using fewer replicates (for example 20, to test the pipeline quickly) gives wider and different intervals.

## Repository layout

```
fib4-prevent-nhanes/
  README.md, LICENSE, CITATION.cff, requirements.txt, .gitignore
  data/                      put the NHANES files here (not distributed)
  output/                    all results and figures are written here
  src/
    config.py                paths (DATA_DIR, OUT_DIR): edit here
    01_build.py ... 30_review.py, comp_fib4*.py, masld_v2.py, firth_masld.py     analysis scripts
    revision/                additional analyses (R00 ... R11, Rcommon.py, R_burden_fn.py; R11_prevent_uacr.R is an R script)
  figures/
    22_figs_v4.py, fig2_curves.py, fig2_new.py, 26_figs_supplement.py, figs_nature.py, flow10.js
```

Script names keep their original numbering. Several scripts reuse code from others by reading the other script's source text (for example `16_v2.py` loads the first part of `04_main.py`), so the `src` folder must be kept intact.

## Required data files

Create one sub-folder per cycle inside `data/` (folder names must be exactly as below, including the space) and place the files in it. The scripts read file names with the lower-case extension `.xpt`; NCHS distributes them as `.XPT`, so rename them to `.xpt` if you use a case-sensitive file system (Linux).

| NHANES 1999-2000 (folder `NHANES 1999-2000`) | NHANES 2001-2002 (folder `NHANES 2001-2002`) | NHANES 2003-2004 (folder `NHANES 2003-2004`) | Content |
|---|---|---|---|
| DEMO.xpt | DEMO_B.xpt | DEMO_C.xpt | Demographics, survey design variables and weights |
| BMX.xpt | BMX_B.xpt | BMX_C.xpt | Body measures |
| BPX.xpt | BPX_B.xpt | BPX_C.xpt | Blood pressure |
| BPQ.xpt | BPQ_B.xpt | BPQ_C.xpt | Blood pressure and cholesterol questionnaire |
| DIQ.xpt | DIQ_B.xpt | DIQ_C.xpt | Diabetes questionnaire |
| MCQ.xpt | MCQ_B.xpt | MCQ_C.xpt | Medical conditions questionnaire |
| SMQ.xpt | SMQ_B.xpt | SMQ_C.xpt | Smoking questionnaire |
| RXQ_RX.xpt | RXQ_RX_B.xpt | RXQ_RX_C.xpt | Prescription medications |
| LAB18.xpt | L40_B.xpt | L40_C.xpt | Standard biochemistry profile (AST, ALT, GGT, albumin, creatinine) |
| LAB25.xpt | L25_B.xpt | L25_C.xpt | Complete blood count (platelets) |
| LAB13.xpt | L13_B.xpt | L13_C.xpt | Total and HDL cholesterol |
| LAB10.xpt | L10_B.xpt | L10_C.xpt | Glycohemoglobin (HbA1c) |
| LAB10AM.xpt | L10AM_B.xpt | L10AM_C.xpt | Fasting plasma glucose |
| LAB16.xpt | L16_B.xpt | L16_C.xpt | Urine albumin and creatinine |
| ALQ.xpt | ALQ_B.xpt | ALQ_C.xpt | Alcohol use questionnaire |
| LAB02.xpt | L02_B.xpt | L02_C.xpt | Hepatitis B surface antigen and hepatitis C antibody |
| LAB13AM.xpt | L13AM_B.xpt | L13AM_C.xpt | Fasting subsample lipids (LDL cholesterol; used in `revision/R07_ldl.py`) |
| NHANES_1999_2000_MORT_2019_PUBLIC.dat | NHANES_2001_2002_MORT_2019_PUBLIC.dat | NHANES_2003_2004_MORT_2019_PUBLIC.dat | NCHS 2019 public-use linked mortality file |

Surplus-serum files, stored in the `NHANES 1999-2000` folder (they cover all three cycles):

- `SSBNP_A.xpt`: NT-proBNP and surplus-serum weights.
- `SSTROP_A.xpt`: high-sensitivity cardiac troponin T and I.

Where to download:

- NHANES data files: https://wwwn.cdc.gov/nchs/nhanes/ (choose the cycle, then "Data, Documentation, Codebooks"; the surplus-serum NT-proBNP and troponin files are listed under the 1999-2000 laboratory data).
- Linked mortality files (2019 public-use release, fixed-width `.dat` files): https://www.cdc.gov/nchs/data-linkage/mortality-public.htm

To use another location, edit `DATA_DIR` at the top of `src/config.py` or set the environment variable `FIB4_DATA_DIR`. Outputs go to `OUT_DIR` (default `output/`; environment variable `FIB4_OUT_DIR`). Importing `config.py` changes the working directory to `OUT_DIR`, so all relative output paths used by the scripts end up there.

## Software

Tested with Python 3.13 and the following packages (see `requirements.txt`):

- pandas 3.0.5, numpy 2.5.3, scipy 1.18.1, statsmodels 0.15.0, matplotlib 3.11.2
- pyprevent 0.1.6 (PREVENT equations)
- R 4.3.3 with the package preventr 0.12.2 (official PREVENT equations including the UACR add-on; used only in `src/revision/R11_prevent_uacr.R`). preventr needs dplyr and ggplot2 (Ubuntu packages `r-base-core`, `r-cran-dplyr`, `r-cran-ggplot2`) and is installed from the source archive with `R CMD INSTALL preventr_0.12.2.tar.gz` (CRAN). The package declares an import of `ggplot2::is_ggplot`, which ggplot2 3.4.4 does not export; with such an older ggplot2 delete the line `is_ggplot,` from the `NAMESPACE` file of the unpacked source before installing (the function is not used in the code; only `plot_risk()` is affected, and none of the analyses here call it). The package's own test suite (`tests/testthat`, `NOT_CRAN=true`) passed (977 expectations, 0 failures) in the environment used.
- scikit-learn 1.9.1 (multiple imputation in `07_mi.py`), pillow 13.0.0.post1 (TIFF output)
- Figures use the Liberation Sans font; matplotlib falls back to its default font if it is not installed.
- `figures/flow10.js` (Figure 1 flowchart) needs Node.js and the `pptxgenjs` package (tested with 4.0.1): `npm install pptxgenjs`.

Install the Python packages with `pip install -r requirements.txt`; R and preventr are needed only for the UACR analysis (`R11_*`).

## Run order

Run from the repository root. The number after the script name is the number of bootstrap replicates; replace 1000 by a small number (for example 20) for a quick test of the pipeline.

```
mkdir -p output

# 1. Data preparation
python src/01_build.py                 # writes output/raw.pkl
python src/02_derive.py                # writes output/derived.pkl

# 2. Core analyses
python src/04_main.py                  # early analyses; also provides the estimators used by other scripts
python src/05_scores.py                # six fibrosis scores
python src/09_extra.py                 # SCORE2, PREVENT-HF threshold sensitivity
python src/07_mi.py                    # multiple imputation
python src/10_ckm.py 1000              # guideline-indicated and MASLD populations, FIB-4 2.67

# 3. Main re-analysis (the log file is read by 19_finish.py)
python src/16_v2.py 1000 > output/v2.log
python src/17_tni.py 1000              # hs-cTnI
python src/18_firth.py 1000            # Firth-penalised models
python src/17b_tni_firth.py 1000       # Firth model for hs-cTnI
python src/19_finish.py 1000           # merges 16_v2 log, hs-cTnI and Firth results into v2_results.json
python src/24_gradient.py 1000         # FIB-4 categories
python src/comp_fib4.py 1000           # FIB-4 components
python src/comp_fib4_sens.py 1000      # FIB-4 components, sensitivity
python src/masld_v2.py 1000            # MASLD-only run of 16_v2
python src/firth_masld.py 1000         # MASLD-only run of 18_firth
python src/30_review.py 1000 all       # additional analyses (second argument: all, aim1, aim2)
python src/15_tables.py 1000           # cohort preparation and table helpers
python src/20_table1.py 1000           # Table 1
python src/21_flow.py                  # counts for Figure 1

# 4. Figures
python figures/fig2_curves.py 1000     # cumulative incidence curves (data for Figure 2)
python figures/fig2_new.py             # Figure 2
python figures/22_figs_v4.py           # Figures 3 and 4 and supplementary forest plots
python figures/26_figs_supplement.py   # supplementary figures
python figures/figs_nature.py          # alternative-style Figures 2 to 4 and supplementary figures, including the six-score figure
node figures/flow10.js output          # Figure 1 flowchart (PowerPoint)

# 5. Revision analyses (results go to output/res)
python src/revision/R00_repro.py 1000
python src/revision/R01_burden.py 1000
python src/revision/R01_figure.py
python src/revision/R04_fib267.py 1000
python src/revision/R05_components.py 1000
python src/revision/R06_uacr.py 1000
python src/revision/R07_ldl.py 1000
python src/revision/R08_failures.py 1000
python src/revision/R09_missing.py 1000
python src/revision/R10_troponin.py 1000

# 6. PREVENT with the UACR add-on (needs R and preventr, see Software); run the three steps in this order
python src/revision/R11_uacr_analysis.py 1000 export    # writes output/res/R11_prevent_inputs.csv (inputs for preventr)
Rscript src/revision/R11_prevent_uacr.R                 # preventr base and UACR models -> output/res/R11_prevent_outputs.csv (about 3 minutes)
python src/revision/R11_uacr_analysis.py 1000 analyze   # downstream statistics -> output/res/R11_prevent_uacr.json
python src/revision/R11_uacr_analysis.py 1000 report    # writes output/res/KET_QUA_R1_UACR.md (section 6b)
```

`04_main.py` (300 replicates), `05_scores.py` and `09_extra.py` (1000 replicates) set their number of replicates inside the script. On Windows, replace `mkdir -p output` by `mkdir output` and use backslashes if needed. The bootstrap scripts take from minutes to several hours at 1000 replicates, depending on the machine.

## Mapping of scripts to the manuscript

Main text

| Item | Scripts |
|---|---|
| Figure 1 (flow of participants) | `src/21_flow.py` (counts), `figures/flow10.js` (drawing) |
| Table 1 (baseline characteristics by FIB-4 status) | `src/20_table1.py` (uses the cohort preparation in `src/15_tables.py`) |
| Table 2 (10-year cardiovascular mortality and hazard ratios at the statin thresholds) | `src/16_v2.py`, `src/18_firth.py`, `src/19_finish.py` |
| Figure 2 (cumulative incidence at statin initiation and intensification) | `figures/fig2_curves.py`, `figures/fig2_new.py` |
| Figure 3 (FIB-4 and elevated biomarkers below the PREVENT-HF gate) | `src/16_v2.py`, `src/17_tni.py`, `src/18_firth.py`, `src/19_finish.py`, `figures/22_figs_v4.py` |
| Figure 4 (adding FIB-4 versus lowering the PREVENT-HF threshold) | `src/16_v2.py`, `src/19_finish.py`, `figures/22_figs_v4.py` |

Supplementary tables and figures (numbering as in the supplement accompanying the submitted manuscript)

| Item | Scripts |
|---|---|
| Table S1 (hazard ratio needed to reach the next tier, profile-likelihood intervals, incremental value of FIB-4) | `src/30_review.py` |
| Table S2 (sensitivity analyses for the statin decisions) | `src/30_review.py` |
| Table S3 (additional analyses for biomarker testing below the gate) | `src/30_review.py`, `src/18_firth.py` |
| Table S4 (mortality by combined FIB-4 and biomarker status) | `src/16_v2.py`, `src/19_finish.py` |
| Table S5 (fibrosis scores, formulas and cut-offs) | `src/02_derive.py`, `src/05_scores.py` |
| Table S6 (six fibrosis scores at the two decisions) | `src/05_scores.py` |
| Table S7 (sensitivity analyses, statin decision) | `src/04_main.py`, `src/09_extra.py`, `src/10_ckm.py` |
| Table S8 (sensitivity analyses, biomarker testing) | `src/16_v2.py`, `src/09_extra.py`, `src/10_ckm.py` |
| Table S9 (multiple imputation) | `src/07_mi.py` |
| Table S10 (unpenalised and Firth hazard ratios) | `src/18_firth.py`, `src/firth_masld.py` |
| Table S11 (association of FIB-4 with elevated biomarkers below the gate) | `src/16_v2.py`, `src/17_tni.py`, `src/17b_tni_firth.py`, `src/18_firth.py` |
| Table S12 (detection at equal testing burden) | `src/16_v2.py` |
| Table S13 (discrimination with and without continuous FIB-4) | `src/16_v2.py` |
| Table S14 (published studies) | not code-derived |
| Supplementary Figure, six fibrosis scores | `src/05_scores.py`, `figures/figs_nature.py` |
| Supplementary Figure, prevalence across FIB-4 categories | `src/24_gradient.py`, `figures/figs_nature.py` |
| Supplementary Figure, FIB-4 components | `src/comp_fib4.py`, `src/comp_fib4_sens.py`, `figures/26_figs_supplement.py` |
| Supplementary Figures, effect modification and sensitivity exclusions | `src/16_v2.py`, `figures/26_figs_supplement.py` |

Additional analyses added during revision (Supplementary Methods, Supplementary Tables S15 to S21 and Supplementary Figure S6; `R11` gives the exact UACR add-on analysis)

| Script (in `src/revision`) | Analysis |
|---|---|
| `R00_repro.py` | Reproduction check of the published cohort counts and main estimates |
| `R01_burden.py`, `R01_figure.py` | PREVENT-HF threshold and age cut-off re-derived inside every bootstrap replicate and by survey cycle (Supplementary Table S15); detection at fixed testing burdens (Supplementary Table S16) and testing-burden curves (Supplementary Figure S6) |
| `R04_fib267.py` | FIB-4 cut-off 2.67 and three FIB-4 categories (Supplementary Table S17) |
| `R05_components.py` | Non-age components of FIB-4 and age-free FIB-4 (Supplementary Table S18) |
| `R06_uacr.py` | Albuminuria (Supplementary Table S19) |
| `R11_prevent_uacr.R`, `R11_uacr_analysis.py` | Exact PREVENT UACR add-on equations with preventr: PREVENT-HF (UACR model) as the 5% threshold, Firth odds ratios, equal-burden comparison and reclassification relative to the base model; `R11_prevent_uacr.R` returns the risks (R), `R11_uacr_analysis.py` runs all statistics (Python) |
| `R07_ldl.py` | Statin tiers using measured LDL cholesterol in the fasting subsample (Supplementary Table S20) |
| `R08_failures.py` | Non-estimable bootstrap replicates and replicates without events (Supplementary Methods) |
| `R09_missing.py` | Included versus excluded participants (Supplementary Table S21A) |
| `R10_troponin.py` | hs-cTnT and hs-cTnI counts and the NT-proBNP or hs-cTnI endpoint (Supplementary Table S21B) |
| `Rcommon.py`, `R_burden_fn.py` | Shared set-up and helper functions (not run on their own) |

## Notes

- `masld_v2.py` and `firth_masld.py` are runs of `16_v2.py` and `18_firth.py` restricted to the HSI-MASLD population; the same population is also analysed inside `16_v2.py` and `18_firth.py`.
- `figs_nature.py` and `22_figs_v4.py` both draw Figures 2 to 4 (different styles); `figs_nature.py` also draws the supplementary six-score and FIB-4 category figures. Its arguments are absolute paths to the results folder and the output folder (defaults: `output/` and `output/figures/`).
- `26_figs_supplement.py` draws Supplementary Figures from estimates typed into the script (effect modification, sensitivity exclusions) and from `components.json` (FIB-4 components).
- The 1999-2000 creatinine values are recalibrated in `01_build.py` (1.013 x measured + 0.147); the 2001-2002 and 2003-2004 values are used as reported.

## Citation

If you use this code, please cite the article and the archived code.

- Article: Huynh TM, Truong HH, Ly SQ, Tran KVT. Fibrosis-4 index and PREVENT-based cardiac biomarker testing and statin recommendation tiers (NHANES 1999-2004). [Journal, year, volume, pages, DOI: to be added on publication]
- Code: Huynh TM, Truong HH, Ly SQ, Tran KVT. Analysis code for the article above, version 1.0.0. https://github.com/tienhuynh12794/fib4-prevent-nhanes

See also `CITATION.cff`.

## License

MIT License (see `LICENSE`). NHANES data are in the public domain and are subject to the terms of use of the National Center for Health Statistics.
