# Data source notes

## Public GWAS summary statistics

The primary GWAS identifiers are listed in `gwas_dataset_manifest.csv`. The scripts use OpenGWAS via `TwoSampleMR`/`ieugwasr`. A valid OpenGWAS token may be required.

## Metabolome-wide screening list

`metabolite_ids.csv` contains the Nightingale/OpenGWAS metabolite IDs used to reproduce the metabolome-wide screening step. The manuscript Supplementary Table S1 reports traits that had sufficient instruments and successful harmonization for the corresponding outcome.

## ADNI restricted individual-level data

ADNI data cannot be redistributed by the authors. The required file types are listed in `adni_required_files_manifest.csv`. To run `scripts/07_ADNI_individual_level_analysis.R`, obtain the approved ADNI files, harmonize file names/column names as described in the script, and set:

```r
Sys.setenv(ADNI_DATA_DIR = "/path/to/approved/adni/files")
```

## SuSiE and LD matrix inputs

The SuSiE/coloc.susie script requires locus-level harmonized summary statistics and locus-specific European LD matrices. These are not bundled in the repository. See `susie_locus_manifest.csv` and `data/locus_inputs/README_locus_inputs.md`.

## Derived public files

`data/derived_public/` contains summary-level result files and source data underlying the manuscript tables and figures. These files do not contain ADNI individual-level records.
