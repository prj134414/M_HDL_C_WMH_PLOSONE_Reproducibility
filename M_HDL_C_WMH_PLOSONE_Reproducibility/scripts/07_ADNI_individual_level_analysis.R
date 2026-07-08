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

# Script 07: ADNI individual-level analysis
# Purpose: reproduce Table 5 and Supplementary Table S6 when approved ADNI data are available locally.
# Raw ADNI data are not redistributed in this repository.

check_packages(c("dplyr", "readr", "tidyr", "broom", "sandwich", "lmtest", "ggplot2", "lubridate"))
suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr); library(broom); library(sandwich); library(lmtest); library(ggplot2); library(lubridate)})
ensure_dirs()
log_file <- "results/logs/07_ADNI_individual_level_log.txt"

ADNI_DIR <- Sys.getenv("ADNI_DATA_DIR")
if (ADNI_DIR == "") stop("Please set ADNI_DATA_DIR to the folder containing approved ADNI files. ADNI individual-level data cannot be redistributed.")

# Default expected filenames. Edit if your ADNI exports use different names.
files <- list(
  nightingale = file.path(ADNI_DIR, "ADNINIGHTINGALE2_03Jun2026.csv"),
  wmh_later = file.path(ADNI_DIR, "UCD_WMH_04Jun2026.csv"),
  wmh_adni1 = file.path(ADNI_DIR, "UCD_ADNI1_WMH_04Jun2026.csv"),
  clinical = file.path(ADNI_DIR, "ADNIMERGE2_export.csv"),
  apoe = file.path(ADNI_DIR, "APOE_genotype.csv")
)
missing_files <- files[!file.exists(unlist(files))]
if (length(missing_files) > 0) stop("Missing ADNI input files: ", paste(unlist(missing_files), collapse = "; "), "
See data/adni_required_files_manifest.csv and edit the file mapping in this script if needed.")

parse_date_safe <- function(x) suppressWarnings(as.Date(x))
z <- function(x) as.numeric(scale(x))

fit_hc3 <- function(formula, data, label, dataset_label) {
  fit <- lm(formula, data = data)
  ct <- lmtest::coeftest(fit, vcov. = sandwich::vcovHC(fit, type = "HC3"))
  broom::tidy(ct) %>% mutate(model = label, dataset = dataset_label, n = stats::nobs(fit))
}

nearest_scan_within_window <- function(df, metab_date_col = "metab_date", scan_date_col = "scan_date", window_days = 90) {
  df %>%
    mutate(date_diff_days = abs(as.numeric(.data[[scan_date_col]] - .data[[metab_date_col]]))) %>%
    filter(!is.na(date_diff_days), date_diff_days <= window_days) %>%
    group_by(RID) %>%
    slice_min(order_by = date_diff_days, n = 1, with_ties = FALSE) %>%
    ungroup()
}

metab <- read_csv(files$nightingale, show_col_types = FALSE)
wmh_later <- read_csv(files$wmh_later, show_col_types = FALSE)
wmh_adni1 <- read_csv(files$wmh_adni1, show_col_types = FALSE)
clinical <- read_csv(files$clinical, show_col_types = FALSE)
apoe <- read_csv(files$apoe, show_col_types = FALSE)

# Harmonize column names here if needed. The following names are expected after harmonization:
# Nightingale: RID, VISCODE2, EXAMDATE or VISDATE, M_HDL_C, TG_by_PG, VLDL_size, sample_type/specimen_type
# WMH later: RID, EXAMDATE, TOTAL_WMH, CEREBRUM_TCV
# ADNI1 WMH: RID, EXAMDATE, WHITMATHYP
# Clinical: RID, age, sex, education, diagnosis, BMI, systolic_bp, diastolic_bp, hypertension, diabetes, smoking
# APOE: RID, APOE4 or genotype-derived APOE4

if (!"sample_type" %in% names(metab)) metab$sample_type <- "serum"
if (!"metab_date" %in% names(metab)) {
  date_col <- intersect(names(metab), c("EXAMDATE", "VISDATE", "COLLDATE", "USERDATE"))[1]
  if (!is.na(date_col)) metab$metab_date <- parse_date_safe(metab[[date_col]]) else metab$metab_date <- as.Date(NA)
}

metab_clean <- metab %>%
  filter(VISCODE2 == "bl") %>%
  filter(!grepl("EDTA", sample_type, ignore.case = TRUE)) %>%
  group_by(RID) %>%
  summarise(
    metab_date = min(metab_date, na.rm = TRUE),
    M_HDL_C = mean(M_HDL_C, na.rm = TRUE),
    TG_by_PG = mean(TG_by_PG, na.rm = TRUE),
    VLDL_size = mean(VLDL_size, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(is.finite(M_HDL_C), is.finite(TG_by_PG), is.finite(VLDL_size))
log_msg(log_file, "Nightingale cleaned participants: ", nrow(metab_clean))

if (!"scan_date" %in% names(wmh_later)) {
  date_col <- intersect(names(wmh_later), c("EXAMDATE", "SCAN_DATE", "SCANDATE", "MRI_DATE"))[1]
  if (is.na(date_col)) stop("Later-phase WMH file must contain a scan date column or a precomputed scan_date column.")
  wmh_later$scan_date <- parse_date_safe(wmh_later[[date_col]])
}
if (!"scan_date" %in% names(wmh_adni1)) {
  date_col <- intersect(names(wmh_adni1), c("EXAMDATE", "SCAN_DATE", "SCANDATE", "MRI_DATE"))[1]
  if (is.na(date_col)) stop("ADNI1 WMH file must contain a scan date column or a precomputed scan_date column.")
  wmh_adni1$scan_date <- parse_date_safe(wmh_adni1[[date_col]])
}
if (!"APOE4" %in% names(apoe)) stop("APOE file must contain APOE4 coded 1 for epsilon4 carriers and 0 otherwise, or edit this script to derive APOE4.")

main <- metab_clean %>%
  inner_join(wmh_later, by = "RID") %>%
  nearest_scan_within_window("metab_date", "scan_date", 90) %>%
  left_join(clinical, by = "RID") %>%
  left_join(apoe %>% select(RID, APOE4), by = "RID") %>%
  mutate(
    log_WMH = log1p(TOTAL_WMH),
    z_M_HDL_C = z(M_HDL_C), z_TG_by_PG = z(TG_by_PG), z_VLDL_size = z(VLDL_size)
  )
log_msg(log_file, "Main ADNI-GO/ADNI2 matched participants within 90 days: ", nrow(main))

res_main <- bind_rows(
  fit_hc3(log_WMH ~ z_M_HDL_C + age + sex + education + diagnosis + CEREBRUM_TCV, main, "M2: clinical + TCV", "ADNI-GO/ADNI2"),
  fit_hc3(log_WMH ~ z_M_HDL_C + age + sex + education + diagnosis + CEREBRUM_TCV + APOE4, main, "M2 + APOE4", "ADNI-GO/ADNI2"),
  fit_hc3(log_WMH ~ z_M_HDL_C + age + sex + education + diagnosis + CEREBRUM_TCV + BMI + systolic_bp + diastolic_bp + hypertension + diabetes + smoking, main, "Extended model", "ADNI-GO/ADNI2"),
  fit_hc3(log_WMH ~ z_M_HDL_C + age + sex + education + diagnosis + CEREBRUM_TCV + BMI + systolic_bp + diastolic_bp + hypertension + diabetes + smoking + APOE4, main, "Extended model + APOE4", "ADNI-GO/ADNI2"),
  fit_hc3(log_WMH ~ z_M_HDL_C + z_TG_by_PG + age + sex + education + diagnosis + CEREBRUM_TCV, main, "Dual model + TG_by_PG", "ADNI-GO/ADNI2"),
  fit_hc3(log_WMH ~ z_M_HDL_C + z_TG_by_PG + age + sex + education + diagnosis + CEREBRUM_TCV + APOE4, main, "Dual model + TG_by_PG + APOE4", "ADNI-GO/ADNI2"),
  fit_hc3(log_WMH ~ z_M_HDL_C + z_VLDL_size + age + sex + education + diagnosis + CEREBRUM_TCV, main, "Dual model + VLDL_size", "ADNI-GO/ADNI2"),
  fit_hc3(log_WMH ~ z_M_HDL_C + z_VLDL_size + age + sex + education + diagnosis + CEREBRUM_TCV + APOE4, main, "Dual model + VLDL_size + APOE4", "ADNI-GO/ADNI2")
)

adni1 <- metab_clean %>%
  inner_join(wmh_adni1, by = "RID") %>%
  nearest_scan_within_window("metab_date", "scan_date", 90) %>%
  left_join(clinical, by = "RID") %>%
  left_join(apoe %>% select(RID, APOE4), by = "RID") %>%
  mutate(log_WMH = log1p(WHITMATHYP), z_M_HDL_C = z(M_HDL_C))
log_msg(log_file, "ADNI1 matched participants within 90 days: ", nrow(adni1))
res_adni1 <- bind_rows(
  fit_hc3(log_WMH ~ z_M_HDL_C + age + sex + education + diagnosis, adni1, "M2: clinical", "ADNI1 sensitivity"),
  fit_hc3(log_WMH ~ z_M_HDL_C + age + sex + education + diagnosis + APOE4, adni1, "M2 + APOE4", "ADNI1 sensitivity")
)

# Pooled standardized analysis
main_pool <- main %>% transmute(RID, source = "ADNI-GO/ADNI2", std_log_WMH = z(log_WMH), z_M_HDL_C, age, sex, education, diagnosis, APOE4)
adni1_pool <- adni1 %>% transmute(RID, source = "ADNI1", std_log_WMH = z(log_WMH), z_M_HDL_C, age, sex, education, diagnosis, APOE4)
pooled <- bind_rows(main_pool, adni1_pool)
res_pooled <- bind_rows(
  fit_hc3(std_log_WMH ~ z_M_HDL_C + age + sex + education + diagnosis + source, pooled, "M1 standardized", "Pooled standardized"),
  fit_hc3(std_log_WMH ~ z_M_HDL_C + age + sex + education + diagnosis + source + APOE4, pooled, "M1 standardized + APOE4", "Pooled standardized")
)

all_res <- bind_rows(res_main, res_adni1, res_pooled) %>%
  mutate(ci_lower = estimate - 1.96 * std.error, ci_upper = estimate + 1.96 * std.error)

write_csv(all_res, "results/tables/Supplementary_Table_S6_ADNI_full_regression_results.csv")
write_csv(all_res %>% filter(term == "z_M_HDL_C"), "results/tables/Table5_ADNI_regression_summary.csv")
write_csv(tibble(step = c("Nightingale cleaned", "ADNI-GO/ADNI2 within 90 days", "ADNI1 within 90 days", "Pooled"), n = c(nrow(metab_clean), nrow(main), nrow(adni1), nrow(pooled))), "results/tables/Supplementary_Table_S6_ADNI_sample_selection.csv")
log_msg(log_file, "ADNI individual-level analysis completed.")
