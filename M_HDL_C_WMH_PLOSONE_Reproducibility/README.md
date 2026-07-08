# M_HDL_C and white matter hyperintensity burden: reproducibility repository

This repository accompanies the manuscript:

**Genetically predicted cholesterol in medium HDL particles and white matter hyperintensity burden: a Mendelian randomization study with ADNI individual-level analysis**

It contains R scripts, data source manifests, derived summary-level result files, and figure/table source data needed to reproduce the reported Mendelian randomization (MR), APOE/chromosome 19 sensitivity, colocalization/fine-mapping, multivariable MR, and ADNI individual-level analyses.

## Important scope note

This repository is designed for transparent peer review and reproducibility. Some source data cannot be redistributed:

- OpenGWAS summary statistics are publicly available through OpenGWAS but require internet access and, in many cases, a user token (`OPENGWAS_JWT`).
- ADNI individual-level data are third-party restricted data and cannot be shared by the authors. Qualified researchers should obtain these data directly from ADNI and place them in a local folder specified by `ADNI_DATA_DIR`.
- 1000 Genomes reference files and locus-specific LD matrices used for SuSiE fine-mapping are not redistributed because of size and licensing/practical constraints. The manifest files describe the expected inputs and how to recreate them.

Derived summary-level results and data underlying key manuscript tables and figures are provided in `data/derived_public/`.

## Repository structure

```text
M_HDL_C_WMH_PLOSONE_Reproducibility/
├─ README.md
├─ LICENSE
├─ .gitignore
├─ sessionInfo.txt
├─ scripts/
│  ├─ 00_metabolome_wide_MR_screening.R
│  ├─ 01_main_MR_analysis.R
│  ├─ 02_MR_robustness_and_MRPRESSO.R
│  ├─ 03_APOE_chr19_exclusion_analysis.R
│  ├─ 04_colocalization_coloc_abf.R
│  ├─ 05_coloc_susie_finemapping.R
│  ├─ 06_pairwise_MVMR_analysis.R
│  ├─ 07_ADNI_individual_level_analysis.R
│  ├─ 08_generate_tables_and_figures.R
│  └─ run_all_public_analyses.R
├─ data/
│  ├─ README_data_sources.md
│  ├─ metabolite_ids.csv
│  ├─ gwas_dataset_manifest.csv
│  ├─ adni_required_files_manifest.csv
│  ├─ susie_locus_manifest.csv
│  ├─ derived_public/
│  └─ locus_inputs/
├─ results/
│  ├─ tables/
│  ├─ figures/
│  └─ logs/
└─ docs/
   ├─ S7_STROBE_MR_checklist.docx
   ├─ data_availability_statement.txt
   └─ restricted_data_and_reproducibility_notes.md
```

## Quick start

### 1. Install R packages

The main analyses used R and the following packages:

```r
install.packages(c("dplyr", "readr", "tibble", "purrr", "ggplot2", "broom", "sandwich", "lmtest", "stringr"))
# MR packages may require remotes/GitHub or package-specific installation:
# install.packages("remotes")
# remotes::install_github("MRCIEU/TwoSampleMR")
# install.packages("ieugwasr")
# install.packages("MRPRESSO")
# install.packages("coloc")
# install.packages("susieR")
# install.packages("MVMR")
```

### 2. Set OpenGWAS token

```r
Sys.setenv(OPENGWAS_JWT = "your_opengwas_token")
```

Do **not** commit `.Renviron` or any file containing your token.

### 3. Run public summary-level analyses

```r
source("scripts/run_all_public_analyses.R")
```

This runs OpenGWAS-based MR analyses when a valid OpenGWAS token is available. ADNI and SuSiE analyses require local restricted inputs and are skipped unless those inputs are provided.

### 4. Recreate tables and figures from provided derived files

```r
source("scripts/08_generate_tables_and_figures.R")
```

This uses the public derived files in `data/derived_public/` and can recreate the key Figure 1 workflow, Figure 2 APOE/chromosome 19 forest plot, and Figure 4 ADNI regression forest plot.

## Data availability

Public GWAS summary statistics used in this study are available through OpenGWAS under these identifiers:

- `met-d-M_HDL_C`
- `met-d-TG_by_PG`
- `met-d-VLDL_size`
- `ubm-b-1437`
- `ebi-a-GCST90014122`
- `ebi-a-GCST90014123`

ADNI individual-level data are available to qualified researchers through ADNI after application approval and completion of the ADNI data use agreement. These third-party individual-level data cannot be redistributed by the authors.

## License

Code in this repository is released under the MIT License. Data files in `data/derived_public/` are provided to support reproducibility of the manuscript and should be cited with the associated article.
