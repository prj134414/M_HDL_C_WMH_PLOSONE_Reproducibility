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

# Script 00: Metabolome-wide MR screening
# Purpose: reproduce metabolome-wide screening output for Supplementary Table S1.

check_packages(c("TwoSampleMR", "ieugwasr", "dplyr", "readr", "tibble", "purrr"))
suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(dplyr); library(readr); library(tibble); library(purrr)
})
ensure_dirs()
log_file <- "results/logs/00_metabolome_screening_log.txt"

if (Sys.getenv("OPENGWAS_JWT") == "") {
  stop("OPENGWAS_JWT is not set. Set your OpenGWAS token before running this script.")
}

outcome_ids <- c(WMH = "ubm-b-1437", Lacunar_EUR = "ebi-a-GCST90014122", Lacunar_mixed = "ebi-a-GCST90014123")
metabolite_file <- "data/metabolite_ids.csv"
if (!file.exists(metabolite_file)) stop("Missing data/metabolite_ids.csv")
metabolites <- read_csv(metabolite_file, show_col_types = FALSE)
if (!"id" %in% names(metabolites)) stop("data/metabolite_ids.csv must contain an 'id' column")

run_one <- function(exposure_id, outcome_id, outcome_label) {
  log_msg(log_file, "Screening exposure ", exposure_id, " against ", outcome_label)
  exp_dat <- tryCatch(
    extract_instruments(outcomes = exposure_id, p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000),
    error = function(e) { log_msg(log_file, "Instrument extraction failed for ", exposure_id, ": ", e$message); NULL }
  )
  if (is.null(exp_dat) || nrow(exp_dat) < 3) {
    return(tibble(outcome = outcome_label, id.exposure = exposure_id, nsnp = null_rows(exp_dat), method = NA_character_, b = NA_real_, se = NA_real_, pval = NA_real_, status = "insufficient_instruments"))
  }
  out_dat <- tryCatch(
    extract_outcome_data(snps = exp_dat$SNP, outcomes = outcome_id),
    error = function(e) { log_msg(log_file, "Outcome extraction failed for ", exposure_id, ": ", e$message); NULL }
  )
  if (is.null(out_dat) || nrow(out_dat) == 0) {
    return(tibble(outcome = outcome_label, id.exposure = exposure_id, nsnp = nrow(exp_dat), method = NA_character_, b = NA_real_, se = NA_real_, pval = NA_real_, status = "no_outcome_data"))
  }
  dat <- harmonise_data(exp_dat, out_dat, action = 2)
  dat <- dat[dat$mr_keep, ]
  if (nrow(dat) < 3) {
    return(tibble(outcome = outcome_label, id.exposure = exposure_id, nsnp = nrow(dat), method = NA_character_, b = NA_real_, se = NA_real_, pval = NA_real_, status = "insufficient_harmonised_snps"))
  }
  res <- mr(dat, method_list = c("mr_ivw"))
  res$nsnp <- nrow(dat)
  res$outcome <- outcome_label
  res$status <- "ok"
  res
}

for (outcome_label in names(outcome_ids)) {
  res <- purrr::map_dfr(metabolites$id, run_one, outcome_id = outcome_ids[[outcome_label]], outcome_label = outcome_label) %>%
    group_by(outcome) %>%
    mutate(fdr_p = p.adjust(pval, method = "BH"), bonferroni_p = p.adjust(pval, method = "bonferroni"), bonferroni_significant = pval < 0.05 / sum(!is.na(pval))) %>%
    ungroup() %>%
    arrange(outcome, pval)
  write_csv(res, paste0("results/tables/Supplementary_Table_S1_", outcome_label, "_metabolome_wide_MR_screening.csv"))
}
log_msg(log_file, "Completed metabolome-wide MR screening.")
