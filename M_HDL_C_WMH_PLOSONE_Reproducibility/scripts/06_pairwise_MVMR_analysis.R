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

# Script 06: Pairwise multivariable MR
# Purpose: reproduce Supplementary Table S5 for pairwise MVMR models.

check_packages(c("TwoSampleMR", "MVMR", "dplyr", "readr", "tibble", "purrr"))
suppressPackageStartupMessages({library(TwoSampleMR); library(MVMR); library(dplyr); library(readr); library(tibble); library(purrr)})
ensure_dirs()
log_file <- "results/logs/06_pairwise_MVMR_log.txt"
if (Sys.getenv("OPENGWAS_JWT") == "") stop("OPENGWAS_JWT is not set.")

outcomes <- c(WMH = "ubm-b-1437", Lacunar_EUR = "ebi-a-GCST90014122", Lacunar_mixed = "ebi-a-GCST90014123")
models <- list(
  Model_A_M_HDL_C_plus_TG_by_PG = c("met-d-M_HDL_C", "met-d-TG_by_PG"),
  Model_B_M_HDL_C_plus_VLDL_size = c("met-d-M_HDL_C", "met-d-VLDL_size")
)

run_model <- function(model_name, exposure_ids, outcome_name, outcome_id) {
  log_msg(log_file, "Starting MVMR model: ", model_name, " outcome: ", outcome_name)
  exp_dat <- mv_extract_exposures(exposure_ids, clump_r2 = 0.001, clump_kb = 10000)
  out_dat <- extract_outcome_data(snps = unique(exp_dat$SNP), outcomes = outcome_id)
  mv_dat <- mv_harmonise_data(exp_dat, out_dat)
  res <- mv_multiple(mv_dat)
  out <- res$result %>% mutate(model = model_name, outcome = outcome_name)
  write_csv(out, file.path("results/tables", paste0(model_name, "_", outcome_name, "_MVMR_results.csv")))

  # Save instrument count and a simple instrument strength summary where available.
  inst_summary <- tibble(model = model_name, outcome = outcome_name, n_snps = length(unique(mv_dat$exposure_beta$SNP %||% exp_dat$SNP)))
  write_csv(inst_summary, file.path("results/tables", paste0(model_name, "_", outcome_name, "_instrument_summary.csv")))
  out
}

all_res <- purrr::imap_dfr(models, function(exps, model_name) {
  purrr::imap_dfr(outcomes, function(outcome_id, outcome_name) run_model(model_name, exps, outcome_name, outcome_id))
})
write_csv(all_res, "results/tables/Supplementary_Table_S5_pairwise_MVMR_results.csv")
log_msg(log_file, "Pairwise MVMR completed.")
