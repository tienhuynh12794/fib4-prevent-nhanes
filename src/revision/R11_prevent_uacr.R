# R11: PREVENT 10-year risks with and without the UACR add-on, computed with the official preventr package
# (Khan SS et al., Circulation 2024; R package preventr).  The Python pipeline exports the inputs
# (R11_uacr_analysis.py export); this script returns the risks; all downstream statistics stay in Python.
# Usage: Rscript R11_prevent_uacr.R [input.csv] [output.csv] [summary.txt] [dp]
# dp = decimal places of the returned risk (fraction). The package returns 3 (0.1 percentage point); the default here is 8 so that
# the 5% threshold and the matched-threshold search are not distorted by rounding ties. dp = 3 reproduces the package output exactly.
# Only the rounding digits of preventr:::run_models() are changed; the equations and coefficients are untouched.
suppressPackageStartupMessages(library(preventr))
args <- commandArgs(trailingOnly = TRUE)
here <- tryCatch(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), error = function(e) ".")
# results folder: <FIB4_OUT_DIR or <repository>/output>/res, as used by src/revision/Rcommon.py
out_dir <- Sys.getenv("FIB4_OUT_DIR", unset = file.path(here, "..", "..", "output"))
res_dir <- file.path(out_dir, "res")
fin  <- if (length(args) >= 1) args[1] else file.path(res_dir, "R11_prevent_inputs.csv")
fout <- if (length(args) >= 2) args[2] else file.path(res_dir, "R11_prevent_outputs.csv")
fsum <- if (length(args) >= 3) args[3] else file.path(res_dir, "R11_prevent_R_summary.txt")
dp   <- if (length(args) >= 4) as.integer(args[4]) else 8L
if (dp != 3L) {
  rm_fun <- preventr:::run_models; formals(rm_fun)$dp <- dp
  assignInNamespace("run_models", rm_fun, ns = "preventr")
}

dat <- read.csv(fin, stringsAsFactors = FALSE)
dat$bp_tx   <- as.logical(dat$bp_tx);   dat$statin  <- as.logical(dat$statin)
dat$dm      <- as.logical(dat$dm);      dat$smoking <- as.logical(dat$smoking)
inp <- dat[, c("age", "sex", "sbp", "bp_tx", "total_c", "hdl_c", "statin", "dm", "smoking", "egfr", "bmi", "uacr")]

run_model <- function(model) {
  # vectorised over the data frame; one row per participant (10-year horizon only)
  # split into chunks for speed (2 cores); preventr_id is re-assigned after binding
  idx <- split(seq_len(nrow(inp)), cut(seq_len(nrow(inp)), 4, labels = FALSE))
  parts <- parallel::mclapply(idx, function(i) as.data.frame(estimate_risk(use_dat = inp[i, ], model = model, time = "10yr", progress = FALSE,
                              quiet = TRUE, add_to_dat = FALSE, optional_strict = FALSE)), mc.cores = 2)
  r <- do.call(rbind, parts); r$preventr_id <- seq_len(nrow(r))
  stopifnot(nrow(r) == nrow(inp), all(r$preventr_id == seq_len(nrow(inp))))
  r
}
rb <- run_model("base")
ru <- run_model("uacr")

out <- data.frame(SEQN = dat$SEQN,
                  hf_base = 100 * rb$heart_failure, ascvd_base = 100 * rb$ascvd,
                  hf_uacr = 100 * ru$heart_failure, ascvd_uacr = 100 * ru$ascvd,
                  model_base = rb$model, model_uacr = ru$model,
                  problems_base = rb$input_problems, problems_uacr = ru$input_problems,
                  uacr_missing = is.na(dat$uacr))
write.csv(out, fout, row.names = FALSE)

# checks against the values already stored from pyprevent (percent)
d_hf <- abs(out$hf_base - dat$py_hf); d_as <- abs(out$ascvd_base - dat$py_ascvd)
sink(fsum)
cat("R:", R.version.string, "\npreventr:", as.character(packageVersion("preventr")), "\n")
cat("n rows:", nrow(out), " decimal places of risk (fraction):", dp, "\n")
cat("base model rows with NA output:", sum(is.na(out$hf_base)), "\n")
cat("UACR model rows with NA output:", sum(is.na(out$hf_uacr)), "\n")
cat("UACR missing in input:", sum(out$uacr_missing), "\n")
cat("UACR-model rows labelled model=uacr:", sum(out$model_uacr == "uacr", na.rm = TRUE), "\n")
cat("rows with any input problem (base):", sum(!is.na(out$problems_base)), " (uacr):", sum(!is.na(out$problems_uacr)), "\n")
cat("max abs diff preventr base vs pyprevent, HF (percentage points):", format(max(d_hf, na.rm = TRUE), digits = 6), "\n")
cat("max abs diff preventr base vs pyprevent, ASCVD (percentage points):", format(max(d_as, na.rm = TRUE), digits = 6), "\n")
cat("median abs diff HF:", format(median(d_hf, na.rm = TRUE), digits = 6), " ASCVD:", format(median(d_as, na.rm = TRUE), digits = 6), "\n")
cat("rows where abs diff > 0.01 pp: HF", sum(d_hf > 0.01, na.rm = TRUE), " ASCVD", sum(d_as > 0.01, na.rm = TRUE), "\n")
sink()
cat(readLines(fsum), sep = "\n")
