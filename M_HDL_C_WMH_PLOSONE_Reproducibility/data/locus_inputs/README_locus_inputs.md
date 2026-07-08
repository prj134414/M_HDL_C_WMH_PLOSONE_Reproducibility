# Locus-level SuSiE input files

This folder is intentionally left without LD matrices or locus-level restricted/intermediate files. To reproduce SuSiE fine-mapping, generate or place the following files according to `../susie_locus_manifest.csv`:

- `chr19_APOE_harmonised_summary.csv`
- `chr19_APOE_EUR_LD.rds`
- `chr11_harmonised_summary.csv`
- `chr11_EUR_LD.rds`

Expected columns for each harmonised summary CSV:

```text
SNP, beta.exposure, se.exposure, beta.outcome, se.outcome, effect_allele, other_allele, eaf
```

The LD matrix RDS should be a numeric square matrix with row and column names equal to SNP IDs and ordered/aligned to the summary file after matching.

Recommended workflow:

1. Extract locus-level exposure and outcome summary statistics.
2. Harmonize alleles and remove duplicate SNPs and ambiguous/unresolved variants.
3. Generate a signed LD matrix from the European subset of 1000 Genomes phase 3 using PLINK with allele order preserved.
4. Align GWAS beta estimates to the A1 allele in the `.bim` file.
5. Remove palindromic SNPs when strand ambiguity cannot be resolved.
6. Use `susieR::estimate_s_rss()` and `susieR::kriging_rss()` to check LD and allele consistency.
7. Remove LD-inconsistent or potential allele-switch variants flagged by diagnostics before final SuSiE/coloc.susie.
