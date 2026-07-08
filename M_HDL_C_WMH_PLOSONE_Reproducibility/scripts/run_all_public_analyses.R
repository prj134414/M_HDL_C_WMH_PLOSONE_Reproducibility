############################################################
# Run all public OpenGWAS-based analyses where possible.
# ADNI and SuSiE steps require restricted/local inputs and are not run by default.
############################################################

source("scripts/01_main_MR_analysis.R")
source("scripts/02_MR_robustness_and_MRPRESSO.R")
source("scripts/03_APOE_chr19_exclusion_analysis.R")
# Optional but time-consuming:
# source("scripts/00_metabolome_wide_MR_screening.R")
# Requires local locus inputs and LD matrices:
# source("scripts/04_colocalization_coloc_abf.R")
# source("scripts/05_coloc_susie_finemapping.R")
# Requires local ADNI restricted data:
# source("scripts/07_ADNI_individual_level_analysis.R")
source("scripts/08_generate_tables_and_figures.R")
