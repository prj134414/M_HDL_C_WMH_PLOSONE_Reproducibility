############################################################
# Reproducibility code for M_HDL_C and WMH burden manuscript
# Do not commit OpenGWAS tokens, ADNI raw data, or local paths.
############################################################

ensure_dirs <- function() {
  dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
  dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
  dir.create("results/logs", recursive = TRUE, showWarnings = FALSE)
}

log_msg <- function(log_file, ...) {
  ensure_dirs()
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""), "\n", file = log_file, append = TRUE)
}

check_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) stop("Please install missing packages: ", paste(missing, collapse = ", "))
}

null_rows <- function(x) if (is.null(x)) 0 else nrow(x)
`%||%` <- function(x, y) if (is.null(x)) y else x

# Script 01: Main two-sample MR analysis for M_HDL_C -> WMH
# Purpose: reproduce Table 2 and the harmonised dataset for downstream sensitivity analyses.

check_packages(c("TwoSampleMR", "ieugwasr", "dplyr", "readr", "tibble"))
suppressPackageStartupMessages({library(TwoSampleMR); library(ieugwasr); library(dplyr); library(readr); library(tibble)})
ensure_dirs()
log_file <- "results/logs/01_main_MR_log.txt"
if (Sys.getenv("OPENGWAS_JWT") == "") stop("OPENGWAS_JWT is not set.")

EXPOSURE_ID <- "met-d-M_HDL_C"
OUTCOME_ID <- "ubm-b-1437"

exp_dat <- extract_instruments(outcomes = EXPOSURE_ID, p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000)
log_msg(log_file, "Exposure instruments extracted: ", nrow(exp_dat))
out_dat <- extract_outcome_data(snps = exp_dat$SNP, outcomes = OUTCOME_ID)
dat <- harmonise_data(exp_dat, out_dat, action = 2)
dat_mr <- dat[dat$mr_keep, ]
log_msg(log_file, "Harmonised SNPs: ", nrow(dat), "; MR-keep SNPs: ", nrow(dat_mr))

methods <- c("mr_ivw", "mr_weighted_median", "mr_egger_regression", "mr_weighted_mode")
mr_res <- mr(dat_mr, method_list = methods) %>%
  mutate(ci_lower = b - 1.96 * se, ci_upper = b + 1.96 * se)
het_res <- mr_heterogeneity(dat_mr)
pleio_res <- mr_pleiotropy_test(dat_mr)
f_stats <- dat_mr %>% mutate(F_stat = (beta.exposure / se.exposure)^2) %>% summarise(min_F = min(F_stat, na.rm = TRUE), mean_F = mean(F_stat, na.rm = TRUE), n = n())

write_csv(dat_mr, "results/tables/harmonised_M_HDL_C_to_WMH.csv")
write_csv(mr_res, "results/tables/Table2_main_MR_results.csv")
write_csv(het_res, "results/tables/Table2_main_MR_heterogeneity.csv")
write_csv(pleio_res, "results/tables/Table2_main_MR_pleiotropy.csv")
write_csv(f_stats, "results/tables/Table2_instrument_strength_F_statistics.csv")
log_msg(log_file, "Main MR analysis completed.")
