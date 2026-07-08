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

# Script 03: APOE/chromosome 19 exclusion analysis
# Purpose: reproduce Table 3 and Figure 2.

check_packages(c("TwoSampleMR", "ieugwasr", "dplyr", "readr", "ggplot2", "stringr"))
suppressPackageStartupMessages({library(TwoSampleMR); library(ieugwasr); library(dplyr); library(readr); library(ggplot2); library(stringr)})
ensure_dirs()
log_file <- "results/logs/03_APOE_chr19_exclusion_log.txt"
if (Sys.getenv("OPENGWAS_JWT") == "") stop("OPENGWAS_JWT is not set.")

EXPOSURE_ID <- "met-d-M_HDL_C"
OUTCOME_ID <- "ubm-b-1437"
harm_file <- "results/tables/harmonised_M_HDL_C_to_WMH.csv"
if (file.exists(harm_file)) {
  dat <- read_csv(harm_file, show_col_types = FALSE)
} else {
  exp_dat <- extract_instruments(outcomes = EXPOSURE_ID, p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000)
  out_dat <- extract_outcome_data(snps = exp_dat$SNP, outcomes = OUTCOME_ID)
  dat <- harmonise_data(exp_dat, out_dat, action = 2) %>% filter(mr_keep)
}

run_ivw <- function(d, label, removed_n) {
  res <- mr(d, method_list = "mr_ivw") %>%
    mutate(analysis = label, removed_instruments = removed_n, ci_lower = b - 1.96 * se, ci_upper = b + 1.96 * se, mean_F = mean((d$beta.exposure / d$se.exposure)^2, na.rm = TRUE))
  res
}

# GRCh37 coordinates.
full <- dat
exclude_key <- dat %>% filter(!SNP %in% c("rs429358", "rs7412"))
exclude_apoe500 <- dat %>% filter(!(chr.exposure == 19 & pos.exposure >= 44900000 & pos.exposure <= 45900000))
exclude_extended <- dat %>% filter(!(chr.exposure == 19 & pos.exposure >= 44000000 & pos.exposure <= 46500000))
exclude_chr19 <- dat %>% filter(chr.exposure != 19)

results <- bind_rows(
  run_ivw(full, "Full instruments", nrow(dat) - nrow(full)),
  run_ivw(exclude_key, "Exclude APOE key variants rs429358/rs7412", nrow(dat) - nrow(exclude_key)),
  run_ivw(exclude_apoe500, "Exclude APOE +/-500 kb region", nrow(dat) - nrow(exclude_apoe500)),
  run_ivw(exclude_extended, "Exclude extended APOE/APOC1/TOMM40 region", nrow(dat) - nrow(exclude_extended)),
  run_ivw(exclude_chr19, "Exclude all chromosome 19 instruments", nrow(dat) - nrow(exclude_chr19))
) %>%
  transmute(analysis, nsnp, beta = b, se, ci_lower, ci_upper, pval, removed_instruments, mean_F)

write_csv(results, "results/tables/Table3_APOE_chr19_exclusion_results.csv")
write_csv(results, "data/derived_public/Table3_APOE_chr19_exclusion_results_regenerated.csv")

plot_data <- results %>% mutate(analysis = factor(analysis, levels = rev(analysis)))
p <- ggplot(plot_data, aes(x = beta, y = analysis)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.16) +
  geom_point(size = 2.8) +
  labs(x = "IVW estimate beta for genetically proxied M_HDL_C on WMH", y = NULL) +
  theme_bw(base_size = 12)
ggsave("results/figures/Fig2_APOE_chr19_exclusion_forest.png", p, width = 8, height = 5.5, dpi = 300)
ggsave("results/figures/Fig2_APOE_chr19_exclusion_forest.tiff", p, width = 8, height = 5.5, dpi = 300, compression = "lzw")
log_msg(log_file, "APOE/chromosome 19 exclusion analysis completed.")
