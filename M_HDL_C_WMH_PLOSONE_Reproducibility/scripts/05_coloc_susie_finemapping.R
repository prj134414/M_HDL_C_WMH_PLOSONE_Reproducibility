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

# Script 05: SuSiE fine-mapping and coloc.susie
# Purpose: reproduce SuSiE/coloc.susie summaries for Table 4 when local locus inputs and LD matrices are available.

check_packages(c("coloc", "susieR", "dplyr", "readr", "tibble", "purrr"))
suppressPackageStartupMessages({library(coloc); library(susieR); library(dplyr); library(readr); library(tibble); library(purrr)})
ensure_dirs()
log_file <- "results/logs/05_coloc_susie_log.txt"

N_EXPOSURE <- 115078
N_OUTCOME <- 32114
manifest_file <- "data/susie_locus_manifest.csv"
if (!file.exists(manifest_file)) stop("Missing data/susie_locus_manifest.csv")
manifest <- read_csv(manifest_file, show_col_types = FALSE)

run_susie_locus <- function(locus, summary_csv, ld_matrix_rds) {
  log_msg(log_file, "Running SuSiE for ", locus)
  if (!file.exists(summary_csv) || !file.exists(ld_matrix_rds)) {
    log_msg(log_file, "Skipping ", locus, ": missing ", summary_csv, " or ", ld_matrix_rds)
    return(tibble(locus = locus, status = "missing_inputs", n_snps = NA_integer_, top_PP_H4 = NA_real_, note = "Provide local harmonised summary CSV and LD matrix RDS."))
  }
  d <- read_csv(summary_csv, show_col_types = FALSE)
  R <- readRDS(ld_matrix_rds)
  common <- intersect(d$SNP, rownames(R))
  d <- d[match(common, d$SNP), ]
  R <- R[common, common]
  diag(R) <- 1

  # LD consistency diagnostics can be examined before final runs.
  z1 <- d$beta.exposure / d$se.exposure
  z2 <- d$beta.outcome / d$se.outcome
  diag1 <- tryCatch(susieR::estimate_s_rss(z1, R, n = N_EXPOSURE), error = function(e) NA)
  diag2 <- tryCatch(susieR::estimate_s_rss(z2, R, n = N_OUTCOME), error = function(e) NA)

  susie1 <- runsusie(list(beta = d$beta.exposure, varbeta = d$se.exposure^2, N = N_EXPOSURE, snp = d$SNP, type = "quant", LD = R))
  susie2 <- runsusie(list(beta = d$beta.outcome, varbeta = d$se.outcome^2, N = N_OUTCOME, snp = d$SNP, type = "quant", LD = R))
  coloc_res <- coloc.susie(susie1, susie2)
  saveRDS(list(susie_exposure = susie1, susie_outcome = susie2, coloc_susie = coloc_res, estimate_s_exposure = diag1, estimate_s_outcome = diag2), file = file.path("results/tables", paste0(locus, "_susie_coloc_results.rds")))
  tibble(locus = locus, status = "ok", n_snps = length(common), n_signal_pairs = nrow(coloc_res$summary), top_PP_H4 = ifelse(nrow(coloc_res$summary) > 0, max(coloc_res$summary$PP.H4.abf, na.rm = TRUE), NA_real_), note = NA_character_)
}

summary <- purrr::pmap_dfr(manifest %>% select(locus, summary_csv, ld_matrix_rds), run_susie_locus)
write_csv(summary, "results/tables/Table4_susie_summary.csv")
log_msg(log_file, "SuSiE fine-mapping completed or skipped depending on local inputs.")
