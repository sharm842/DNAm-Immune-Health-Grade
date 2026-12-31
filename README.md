# DNAm-derived immune health grade (IHG): IDOL-RPC and CBC

This workflow adapts the HRS pilot code to a new cohort. It estimates white blood cell fractions using IDOL + EpiDISH (RPC), merges the estimates with CBC counts, calculates absolute CD4 and CD8 T-cell counts, and assigns IHG. Run the steps sequentially after editing the inputs in Step 1. The count source and units must be confirmed for the new cohort.

## 1. Setup and inputs

Edit the configuration below to match the 10KFS files and variable names. The methylation file must contain CpGs in rows and samples in columns. CBC IDs must match the methylation sample IDs; if they differ, link them using the study's sample crosswalk first.

```r
# Install packages once, if needed:
# install.packages(c("data.table", "matrixStats", "BiocManager"))
# BiocManager::install(c("EpiDISH", "FlowSorted.Blood.EPIC"))

library(data.table)
library(matrixStats)
library(EpiDISH)
library(FlowSorted.Blood.EPIC)

# EDIT THESE INPUTS
beta_file <- "beta_idol_slim.csv"    # DNAm beta values; CpGs x samples
cbc_file  <- "CBC_data.csv"          # CBC data
cpg_col   <- 1L                      # Column containing CpG IDs
cbc_id_col <- "sample_id"            # CBC sample/participant ID
cbc_count_col <- "PALYM"             # Absolute lymphocyte count
count_source <- "lymphocyte"         # "lymphocyte" or "wbc"
# For WBC method, change cbc_count_col to total absolute WBC count.
cbc_multiplier <- 1000               # 10^3 cells/uL or 10^9 cells/L -> cells/uL
# Set multiplier to 1 if the CBC counts are already in cells/uL.
apply_hrs_qc <- FALSE                 # Optional exploratory HRS filters
```

## 2. Load the DNAm beta matrix and IDOL reference

Use the same IDOL reference as in HRS. The input may contain the IDOL CpGs only or a broader beta matrix. For very large methylation datasets, using a pre-extracted IDOL CpG file is more memory-efficient.

```r
X <- fread(beta_file, header = TRUE, data.table = FALSE, check.names = FALSE)

rownames(X) <- X[[cpg_col]]
beta0 <- as.matrix(X[, -cpg_col, drop = FALSE])
storage.mode(beta0) <- "double"
beta0[beta0 < 0] <- 0
beta0[beta0 > 1] <- 1

data("IDOLOptimizedCpGs.compTable", package = "FlowSorted.Blood.EPIC")
ref_all <- as.matrix(IDOLOptimizedCpGs.compTable)

stopifnot(!is.null(rownames(ref_all)),
          all(c("CD4T", "CD8T", "NK", "Bcell") %in% colnames(ref_all)))
```

## 3. Match CpGs and handle missing beta values

Match CpG identifiers and keep the matrix and reference in identical row order. As in the HRS pilot, partially missing CpGs are imputed using the row median. Completely missing CpGs cannot be imputed by this rule and are removed from both matrices.

```r
common <- intersect(rownames(beta0), rownames(ref_all))
beta <- beta0[common, , drop = FALSE]
ref  <- ref_all[common, , drop = FALSE]

keep <- rowSums(!is.na(beta)) > 0
beta <- beta[keep, , drop = FALSE]
ref  <- ref[keep, , drop = FALSE]

stopifnot(nrow(beta) > 0, identical(rownames(beta), rownames(ref)))
cat("Usable IDOL CpGs:", nrow(beta), "of", nrow(ref_all), "\n")

na_rows <- which(rowSums(is.na(beta)) > 0)
if (length(na_rows)) {
  med <- rowMedians(beta, na.rm = TRUE)
  for (i in na_rows) beta[i, is.na(beta[i, ])] <- med[i]
}
```

## 4. Estimate immune cell proportions using IDOL-RPC

Run EpiDISH with robust partial correlation (RPC), as used in the HRS pilot. The output contains six estimated cell proportions per sample. Fractions are on the 0-1 scale and refer to the modeled white blood cell population.

```r
res <- epidish(beta.m = beta, ref.m = ref, method = "RPC")
est <- res$estF

# Ensure rows represent samples and align them to the input sample order.
if (!all(colnames(beta) %in% rownames(est)) &&
    all(colnames(beta) %in% colnames(est))) est <- t(est)
stopifnot(all(colnames(beta) %in% rownames(est)))
est <- est[colnames(beta), , drop = FALSE]

# Normalize each sample's estimated fractions.
total <- rowSums(est)
total[!is.finite(total) | total <= 0] <- NA_real_
est <- est / total

cell_estimates <- data.table(sample_id = rownames(est), est)

print(dim(est))
print(colnames(est))
print(head(cell_estimates))
fwrite(cell_estimates, "cell_estimates_idol6_RPC.csv")
```

## 5. Merge DNAm estimates with CBC data

The input CBC count must be absolute, not a percentage. Use the matching sample identifier in both files and one CBC record per sample. Samples without matched CBC counts are retained with missing CBC-derived values.

```r
cbc <- fread(cbc_file, colClasses = list(character = cbc_id_col))
stopifnot(all(c(cbc_id_col, cbc_count_col) %in% names(cbc)))

cbc_small <- cbc[, .(sample_id = as.character(get(cbc_id_col)),
                     CBC_count = as.numeric(get(cbc_count_col)))]

stopifnot(!anyDuplicated(cell_estimates$sample_id),
          !anyDuplicated(cbc_small$sample_id),
          any(cell_estimates$sample_id %in% cbc_small$sample_id))

merged_IHG <- merge(cell_estimates, cbc_small,
                    by = "sample_id", all.x = TRUE)

merged_IHG[, CBC_per_uL := CBC_count * cbc_multiplier]
merged_IHG[!is.finite(CBC_per_uL) | CBC_per_uL <= 0, CBC_per_uL := NA_real_]

cat("Matched CBC counts:", sum(!is.na(merged_IHG$CBC_per_uL)), "\n")
```

## 6. Estimate absolute CD4 and CD8 T-cell counts

Select the count source in Step 1. If using absolute lymphocyte counts, first re-normalize the DNAm fractions within lymphocytes. If using total WBC counts, multiply the original WBC-denominator fractions directly by WBC count. Do not multiply WBC-denominator fractions directly by lymphocyte count.

```r
if (count_source == "lymphocyte") {
  merged_IHG[, lymph_frac_dnam := CD4T + CD8T + NK + Bcell]
  merged_IHG[!is.finite(lymph_frac_dnam) | lymph_frac_dnam <= 0,
             lymph_frac_dnam := NA_real_]

  if (apply_hrs_qc) {
    merged_IHG[lymph_frac_dnam < 0.01, lymph_frac_dnam := NA_real_]
  }

  merged_IHG[, CD4T_lymph := CD4T / lymph_frac_dnam]
  merged_IHG[, CD8T_lymph := CD8T / lymph_frac_dnam]

  merged_IHG[, CD4_count_dnam := CD4T_lymph * CBC_per_uL]
  merged_IHG[, CD8_count_dnam := CD8T_lymph * CBC_per_uL]

} else if (count_source == "wbc") {
  merged_IHG[, CD4_count_dnam := CD4T * CBC_per_uL]
  merged_IHG[, CD8_count_dnam := CD8T * CBC_per_uL]

} else {
  stop("count_source must be 'lymphocyte' or 'wbc'.")
}
```

## 7. Calculate CD4/CD8 ratio and immune health grade

Apply the same four-category IHG definition from the HRS pilot. Non-finite or nonpositive ratios are treated as missing. The optional HRS pilot thresholds (lymphocyte fraction below 0.01 and ratio above 10) are not automatic exclusions in this new cohort.

```r
merged_IHG[, CD4CD8_ratio := CD4_count_dnam / CD8_count_dnam]

merged_IHG[!is.finite(CD4CD8_ratio) | CD4CD8_ratio <= 0 |
             !is.finite(CD4_count_dnam) | CD4_count_dnam < 0 |
             !is.finite(CD8_count_dnam) | CD8_count_dnam <= 0,
           CD4CD8_ratio := NA_real_]

if (apply_hrs_qc && count_source == "lymphocyte") {
  merged_IHG[CD4CD8_ratio > 10, CD4CD8_ratio := NA_real_]
}

merged_IHG[, IHG :=
  fifelse(CD4CD8_ratio >= 1 & CD4_count_dnam >= 800, "IHG-I",
  fifelse(CD4CD8_ratio >= 1 & CD4_count_dnam <  800, "IHG-II",
  fifelse(CD4CD8_ratio <  1 & CD4_count_dnam >= 800, "IHG-III",
  fifelse(CD4CD8_ratio <  1 & CD4_count_dnam <  800, "IHG-IV",
          NA_character_))))]

merged_IHG[, IHG := factor(IHG,
  levels = c("IHG-I", "IHG-II", "IHG-III", "IHG-IV"),
  ordered = TRUE)]
```

| IHG | CD4/CD8 ratio | Absolute CD4 (cells/µL) |
| --- | --- | --- |
| IHG-I | ≥1 | ≥800 |
| IHG-II | ≥1 | <800 |
| IHG-III | <1 | ≥800 |
| IHG-IV | <1 | <800 |

## 8. Check and save results

The final CSV contains sample IDs, the six cell fractions, CBC count, estimated absolute CD4/CD8 counts, CD4/CD8 ratio, and IHG. Review the matched CpG count, matched CBC count, and IHG distribution before downstream analysis.

```r
summary(merged_IHG$CD4_count_dnam)
summary(merged_IHG$CD8_count_dnam)
summary(merged_IHG$CD4CD8_ratio)
table(merged_IHG$IHG, useNA = "ifany")

fwrite(merged_IHG, "IHG_DNAm_CBC_output.csv")
```

## Outputs

- `cell_estimates_idol6_RPC.csv`: estimated leukocyte fractions.
- `IHG_DNAm_CBC_output.csv`: estimates merged with CBC and final IHG classification.

The HRS-specific cross-reference, flow cytometry validation, and association analyses are intentionally excluded. The two CBC count approaches are alternative calculations, not evidence that one has better agreement in HRS.
