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

# Script 04: Standard coloc.abf analysis
# Purpose: reproduce standard colocalization summaries for Table 4.

check_packages(c("TwoSampleMR", "ieugwasr", "coloc", "dplyr", "readr", "tibble", "purrr"))
suppressPackageStartupMessages({library(TwoSampleMR); library(ieugwasr); library(coloc); library(dplyr); library(readr); library(tibble); library(purrr)})
ensure_dirs()
log_file <- "results/logs/04_coloc_abf_log.txt"
if (Sys.getenv("OPENGWAS_JWT") == "") stop("OPENGWAS_JWT is not set.")

EXPOSURE_ID <- "met-d-M_HDL_C"
OUTCOME_ID <- "ubm-b-1437"
N_EXPOSURE <- 115078
N_OUTCOME <- 32114

# User-editable loci. Coordinates are hg19/GRCh37 where available.
loci <- tibble::tribble(
  ~locus, ~chr, ~start, ~end, ~lead_label,
  "chr19_APOE", 19, 45200000, 45700000, "rs12977604",
  "chr11", 11, NA_real_, NA_real_, "rs174578"
)

run_locus <- function(locus, chr, start, end, lead_label) {
  log_msg(log_file, "Running coloc.abf for ", locus)
  # For exact reproducibility, users may instead provide locus-level summary files in data/locus_inputs.
  local_file <- file.path("data/locus_inputs", paste0(locus, "_harmonised_summary.csv"))
  if (file.exists(local_file)) {
    d <- read_csv(local_file, show_col_types = FALSE)
  } else {
    stop("Missing ", local_file, ". Provide harmonised locus-level summary statistics or adapt this script to fetch the region from your preferred GWAS source.")
  }
  d <- d %>% filter(!is.na(beta.exposure), !is.na(se.exposure), !is.na(beta.outcome), !is.na(se.outcome)) %>% distinct(SNP, .keep_all = TRUE)
  ds1 <- list(beta = d$beta.exposure, varbeta = d$se.exposure^2, snp = d$SNP, type = "quant", N = N_EXPOSURE)
  ds2 <- list(beta = d$beta.outcome, varbeta = d$se.outcome^2, snp = d$SNP, type = "quant", N = N_OUTCOME)
  res <- coloc.abf(ds1, ds2)
  saveRDS(res, file.path("results/tables", paste0(locus, "_coloc_abf.rds")))
  tibble(locus = locus, lead_label = lead_label, n_snps = nrow(d), PP.H0 = res$summary["PP.H0.abf"], PP.H1 = res$summary["PP.H1.abf"], PP.H2 = res$summary["PP.H2.abf"], PP.H3 = res$summary["PP.H3.abf"], PP.H4 = res$summary["PP.H4.abf"])
}

# The script requires local locus inputs to avoid redistributing large/restricted intermediate files.
summary <- purrr::pmap_dfr(loci, run_locus)
write_csv(summary, "results/tables/Table4_coloc_abf_summary.csv")
log_msg(log_file, "coloc.abf analysis completed.")
