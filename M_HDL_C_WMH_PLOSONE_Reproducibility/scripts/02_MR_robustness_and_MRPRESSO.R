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

# Script 02: MR robustness and MR-PRESSO
# Purpose: reproduce Supplementary Tables S2-S3 and robustness figures.

check_packages(c("TwoSampleMR", "MRPRESSO", "dplyr", "readr", "ggplot2"))
suppressPackageStartupMessages({library(TwoSampleMR); library(MRPRESSO); library(dplyr); library(readr); library(ggplot2)})
ensure_dirs()
log_file <- "results/logs/02_robustness_MRPRESSO_log.txt"
harm_file <- "results/tables/harmonised_M_HDL_C_to_WMH.csv"
if (!file.exists(harm_file)) stop("Run scripts/01_main_MR_analysis.R first.")
dat <- read_csv(harm_file, show_col_types = FALSE)

single <- mr_singlesnp(dat)
loo <- mr_leaveoneout(dat)
steiger <- directionality_test(dat)
het <- mr_heterogeneity(dat)
pleio <- mr_pleiotropy_test(dat)
write_csv(single, "results/tables/Supplementary_Table_S2_single_SNP.csv")
write_csv(loo, "results/tables/Supplementary_Table_S2_leave_one_out.csv")
write_csv(steiger, "results/tables/Supplementary_Table_S2_steiger.csv")
write_csv(het, "results/tables/Supplementary_Table_S2_heterogeneity.csv")
write_csv(pleio, "results/tables/Supplementary_Table_S2_pleiotropy.csv")

presso_input <- dat %>% transmute(SNP = SNP, BetaOutcome = beta.outcome, BetaExposure = beta.exposure, SdOutcome = se.outcome, SdExposure = se.exposure)
set.seed(20260616)
presso <- mr_presso(BetaOutcome = "BetaOutcome", BetaExposure = "BetaExposure", SdOutcome = "SdOutcome", SdExposure = "SdExposure", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = presso_input, NbDistribution = 1000, SignifThreshold = 0.05)
saveRDS(presso, "results/tables/Supplementary_Table_S3_MRPRESSO.rds")
writeLines(capture.output(presso), "results/tables/Supplementary_Table_S3_MRPRESSO.txt")

# Diagnostic figures
p_scatter <- mr_scatter_plot(mr(dat), dat)[[1]]
ggsave("results/figures/Supplementary_Figure_S1_scatter.png", p_scatter, width = 7, height = 5, dpi = 300)
ggsave("results/figures/Supplementary_Figure_S1_scatter.tiff", p_scatter, width = 7, height = 5, dpi = 300, compression = "lzw")

p_forest <- mr_forest_plot(single)[[1]]
ggsave("results/figures/Supplementary_Figure_S2_single_SNP_forest.png", p_forest, width = 8, height = 9, dpi = 300)
ggsave("results/figures/Supplementary_Figure_S2_single_SNP_forest.tiff", p_forest, width = 8, height = 9, dpi = 300, compression = "lzw")

p_funnel <- mr_funnel_plot(single)[[1]]
ggsave("results/figures/Supplementary_Figure_S3_funnel.png", p_funnel, width = 7, height = 5, dpi = 300)
ggsave("results/figures/Supplementary_Figure_S3_funnel.tiff", p_funnel, width = 7, height = 5, dpi = 300, compression = "lzw")

p_loo <- mr_leaveoneout_plot(loo)[[1]]
ggsave("results/figures/Supplementary_Figure_S4_leave_one_out.png", p_loo, width = 7, height = 8, dpi = 300)
ggsave("results/figures/Supplementary_Figure_S4_leave_one_out.tiff", p_loo, width = 7, height = 8, dpi = 300, compression = "lzw")

# APOE/chromosome 19-labelled Wald ratio plot
single_label <- single %>%
  filter(!is.na(b), !grepl("All|Inverse variance|MR Egger", SNP)) %>%
  mutate(region_label = case_when(
    SNP %in% c("rs429358", "rs7412") ~ "APOE key variant",
    grepl("19", SNP) ~ "Other chr19 or APOE-related variant",
    TRUE ~ "Other instruments"
  ))
p_wald <- ggplot(single_label, aes(x = reorder(SNP, b), y = b)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(aes(ymin = b - 1.96 * se, ymax = b + 1.96 * se), size = 0.2) +
  coord_flip() +
  labs(x = NULL, y = "Single-SNP Wald ratio estimate", caption = "APOE/chromosome 19-labelled plot; labels depend on available SNP annotation.") +
  theme_bw(base_size = 10)
ggsave("results/figures/Supplementary_Figure_S5_Wald_ratio_APOE_chr19_labelled.png", p_wald, width = 8, height = 10, dpi = 300)
ggsave("results/figures/Supplementary_Figure_S5_Wald_ratio_APOE_chr19_labelled.tiff", p_wald, width = 8, height = 10, dpi = 300, compression = "lzw")
log_msg(log_file, "MR robustness and MR-PRESSO analyses completed.")
