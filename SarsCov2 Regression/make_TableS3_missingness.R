# =====================================================================
# make_TableS3_missingness.R
# Builds the per-variable missingness table (Supplementary Table S3)
# for the exact 96 Table S1 predictors, so the 10 / 73 / 13 split
# matches the sentence in Methods Section 2.4.
#
# Run from inside "SarsCov2 Regression" (where final_df.csv is):
#   Rscript make_TableS3_missingness.R
# =====================================================================

fname <- "final_df.csv"
df <- read.csv(fname, row.names = 1, check.names = FALSE)

# Reproduce the SAME derived columns / drops the modeling pipeline uses,
# so missingness is computed on the analysis predictor space.
df[["dPol2017"]] <- df[["pollution.2.5..2017."]] - df[["pollution.2.5.2013.2017.avg"]]
df["Maldives", "GDP15_SM"] <- NA   # matches the pipeline's manual correction

# ---- Identify the predictor columns = everything EXCEPT identifiers /
#      outcome-construction variables (per Table S1 note: c, start, end,
#      R0, Country.Code are not predictors). Adjust names here if your
#      column headers differ.
non_predictors <- c("R0", "c", "start", "end", "Country.Code",
                    "country", "Country")
pred_cols <- setdiff(colnames(df), non_predictors)

N <- nrow(df)
n_missing <- sapply(df[, pred_cols, drop = FALSE], function(x) sum(is.na(x)))

S3 <- data.frame(
  variable    = pred_cols,
  n_missing   = as.integer(n_missing),
  pct_missing = round(100 * n_missing / N, 1),
  stringsAsFactors = FALSE
)
S3$action <- ifelse(S3$n_missing >= 100, "removed (>=100 missing)",
              ifelse(S3$n_missing > 0,   "median-imputed",
                                         "complete (no imputation)"))
# order: removed first, then imputed (desc missing), then complete
ord <- order(-(S3$n_missing >= 100), -S3$n_missing, S3$variable)
S3 <- S3[ord, ]

# ---- summary counts to CHECK against the manuscript sentence (10 / 73 / 13)
removed  <- sum(S3$n_missing >= 100)
imputed  <- sum(S3$n_missing > 0 & S3$n_missing < 100)
complete <- sum(S3$n_missing == 0)
med_imp  <- round(100 * median(S3$n_missing[S3$n_missing > 0 & S3$n_missing < 100]) / N, 1)

cat("=== SUMMARY (verify against Methods 2.4) ===\n")
cat(sprintf("Total predictor columns counted : %d  (manuscript says 96)\n", nrow(S3)))
cat(sprintf("  removed (>=100 missing)       : %d  (manuscript says 10)\n", removed))
cat(sprintf("  median-imputed (1-99 missing) : %d  (manuscript says 73)\n", imputed))
cat(sprintf("  complete (0 missing)          : %d  (manuscript says 13)\n", complete))
cat(sprintf("  median %% missing among imputed : %.1f%%  (manuscript says 4.2%%)\n", med_imp))
cat("\nIf the total is NOT 96, your column set includes extra columns (e.g. the\n")
cat("raw temperature vars replaced by PCA, or WAQI duplicates). Add those names\n")
cat("to 'non_predictors' above until the counts match Table S1's 96 predictors.\n\n")

write.csv(S3, "TableS3_missingness.csv", row.names = FALSE)
cat("Wrote TableS3_missingness.csv (", nrow(S3), "rows )\n")
