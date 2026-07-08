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

# Script 08: Generate manuscript figures and sessionInfo from derived public files
# Purpose: recreate key figures without accessing restricted data.

check_packages(c("dplyr", "readr", "ggplot2", "grid"))
suppressPackageStartupMessages({library(dplyr); library(readr); library(ggplot2); library(grid)})
ensure_dirs()

# Figure 1 workflow using ggplot2 annotations. No watermark.
make_fig1 <- function() {
  boxes <- tibble::tribble(
    ~id, ~x, ~y, ~w, ~h, ~title, ~subtitle,
    "screen", 0, 6.2, 5.6, 0.72, "Metabolome-wide two-sample MR screening", "Nightingale metabolomics traits -> WMH volume and lacunar stroke GWAS",
    "prior", 0, 5.15, 5.6, 0.72, "Prioritized exposure", "Cholesterol in medium HDL particles (M_HDL_C)",
    "mr", -5.0, 3.45, 2.0, 1.25, "1) Primary MR", "IVW, weighted median, MR-Egger, weighted mode",
    "robust", -3.0, 3.45, 2.0, 1.25, "2) Robustness and pleiotropy", "Heterogeneity, Egger intercept, single-SNP, leave-one-out, MR-PRESSO, Steiger",
    "apoe", -1.0, 3.45, 2.0, 1.25, "3) APOE/chromosome 19 exclusion", "rs429358/rs7412, APOE +/-500 kb, extended APOE region, all chr19 instruments",
    "coloc", 1.0, 3.45, 2.0, 1.25, "4) Colocalization and fine-mapping", "coloc.abf, SuSiE, coloc.susie",
    "mvmr", 3.0, 3.45, 2.0, 1.25, "5) Multivariable MR", "Adjustment for TG_by_PG and VLDL_size",
    "adni", 5.0, 3.45, 2.0, 1.25, "6) ADNI individual-level analysis", "Metabolomics, WMH imaging, APOE-adjusted regression",
    "interpret", 0, 1.55, 8.5, 0.75, "Integrated interpretation", "Genetic evidence, regional signal assessment, and individual-level observational evidence"
  )
  p <- ggplot() + xlim(-6.2, 6.2) + ylim(0.7, 7.0) + theme_void(base_size = 12) +
    annotate("text", x = 0, y = 6.9, label = "Fig 1. Study workflow.", fontface = "bold", size = 5.2)
  for (i in seq_len(nrow(boxes))) {
    b <- boxes[i,]
    p <- p + annotate("rect", xmin = b$x-b$w/2, xmax = b$x+b$w/2, ymin = b$y-b$h/2, ymax = b$y+b$h/2, fill = ifelse(b$id == "prior", "#F2F7FB", "white"), colour = "black", linewidth = 0.45) +
      annotate("text", x = b$x, y = b$y+0.12, label = b$title, fontface = "bold", size = ifelse(b$w < 2.5, 3.1, 3.7), lineheight = 0.92) +
      annotate("text", x = b$x, y = b$y-0.22, label = b$subtitle, size = ifelse(b$w < 2.5, 2.55, 3.2), lineheight = 0.9)
  }
  # arrows from screen to prior
  p <- p + annotate("segment", x = 0, xend = 0, y = 5.84, yend = 5.51, arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.45)
  # branch from prior to modules
  p <- p + annotate("segment", x = 0, xend = 0, y = 4.79, yend = 4.35, linewidth = 0.45) +
    annotate("segment", x = -5, xend = 5, y = 4.35, yend = 4.35, linewidth = 0.45)
  for (x in c(-5,-3,-1,1,3,5)) {
    p <- p + annotate("segment", x = x, xend = x, y = 4.35, yend = 4.08, arrow = arrow(length = unit(0.16, "cm")), linewidth = 0.45)
    p <- p + annotate("segment", x = x, xend = x, y = 2.82, yend = 2.55, linewidth = 0.45)
  }
  p <- p + annotate("segment", x = -5, xend = 5, y = 2.55, yend = 2.55, linewidth = 0.45) +
    annotate("segment", x = 0, xend = 0, y = 2.55, yend = 1.96, arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.45)
  p
}
fig1 <- make_fig1()
ggsave("results/figures/Fig1_study_workflow.png", fig1, width = 10, height = 6.6, dpi = 300)
ggsave("results/figures/Fig1_study_workflow.tiff", fig1, width = 10, height = 6.6, dpi = 300, compression = "lzw")

# Figure 2 from derived public data
f2_file <- "data/derived_public/Figure2_forest_plot_data.csv"
if (file.exists(f2_file)) {
  d <- read_csv(f2_file, show_col_types = FALSE)
  # Harmonize common column names if needed.
  if (!"beta" %in% names(d) && "b" %in% names(d)) d$beta <- d$b
  if (!"ci_lower" %in% names(d) && "lower" %in% names(d)) d$ci_lower <- d$lower
  if (!"ci_upper" %in% names(d) && "upper" %in% names(d)) d$ci_upper <- d$upper
  p <- ggplot(d, aes(x = beta, y = reorder(analysis, beta))) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.16) +
    geom_point(size = 3) +
    labs(x = "IVW estimate beta for genetically proxied M_HDL_C on WMH", y = NULL) +
    theme_bw(base_size = 12)
  ggsave("results/figures/Fig2_APOE_chr19_exclusion_forest.png", p, width = 8, height = 5.6, dpi = 300)
  ggsave("results/figures/Fig2_APOE_chr19_exclusion_forest.tiff", p, width = 8, height = 5.6, dpi = 300, compression = "lzw")
}

# Figure 4 from derived public ADNI regression summary
adni_file <- "data/derived_public/Figure4_ADNI_plot_data.csv"
if (file.exists(adni_file)) {
  d <- read_csv(adni_file, show_col_types = FALSE)
  if (!"beta" %in% names(d) && "estimate" %in% names(d)) d$beta <- d$estimate
  if (!"ci_lower" %in% names(d) && "lower" %in% names(d)) d$ci_lower <- d$lower
  if (!"ci_upper" %in% names(d) && "upper" %in% names(d)) d$ci_upper <- d$upper
  label_col <- if ("model" %in% names(d)) "model" else names(d)[1]
  p <- ggplot(d, aes(x = beta, y = reorder(.data[[label_col]], beta))) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.16) +
    geom_point(size = 3) +
    labs(x = "Regression coefficient per 1-SD increase in M_HDL_C", y = NULL) +
    theme_bw(base_size = 12)
  ggsave("results/figures/Fig4_ADNI_individual_level_analysis.png", p, width = 8, height = 5.6, dpi = 300)
  ggsave("results/figures/Fig4_ADNI_individual_level_analysis.tiff", p, width = 8, height = 5.6, dpi = 300, compression = "lzw")
}

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
