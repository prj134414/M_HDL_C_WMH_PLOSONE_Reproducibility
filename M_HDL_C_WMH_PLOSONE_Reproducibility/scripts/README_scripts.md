# Script order and reproducibility notes

Recommended order:

1. `01_main_MR_analysis.R`
2. `02_MR_robustness_and_MRPRESSO.R`
3. `03_APOE_chr19_exclusion_analysis.R`
4. `00_metabolome_wide_MR_screening.R` if reproducing full Supplementary Table S1
5. `04_colocalization_coloc_abf.R` when locus inputs are available
6. `05_coloc_susie_finemapping.R` when locus inputs and LD matrices are available
7. `06_pairwise_MVMR_analysis.R`
8. `07_ADNI_individual_level_analysis.R` when approved ADNI files are available locally
9. `08_generate_tables_and_figures.R`

`run_all_public_analyses.R` runs the main public summary-level scripts and then recreates figures from derived public files.
