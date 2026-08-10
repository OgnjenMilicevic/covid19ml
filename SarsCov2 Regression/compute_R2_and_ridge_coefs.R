# =====================================================================
# compute_R2_and_ridge_coefs.R
# Focused, faithful re-computation for reviewer comments 5 and 6.
#
# It reuses the EXACT preprocessing from selected_models_evaluation_parallel.R
# (same seed, same split, same deskew, same scaling, same PCA) and then:
#   (1) reproduces the standardized test MSE for Ridge/Union  -> must match
#       Table 2 (~0.78). This is a fidelity check: if it does not match,
#       STOP and tell Marko before using any numbers below.
#   (2) computes the PROPER test R2 the way Marko specified, on the
#       back-transformed (original-scale) R0:
#          R2 = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
#       per split, then reports the MEDIAN over 100 splits.
#   (3) exports absolute standardized Ridge coefficients for the Union set
#       (the FINAL model) -> Supplementary Table S5.
#
# Run from inside the "SarsCov2 Regression" folder (where final_df.csv lives):
#   Rscript compute_R2_and_ridge_coefs.R
# =====================================================================

set.seed(777)
suppressMessages({
  library(caret)
  library(glmnet)
  library(e1071)   # skewness()
})

repetitions <- 100
fname <- "final_df.csv"

union_cols <- c("total_alc","OpenUV_max","wind.speed","GDP15_SM","obesity_prev",
  "total_NH3_2015","urban.population....2018.","total_SO2_2015","no2",
  "CLRSKY_SFC_SW_DWN","ALLSKY_SFC_SW_DWN","CholesterolF","so2",
  "Under.5.mort..2018.","T2MWET","T2M_MIN","Weight","NMVOC_pc","o3",
  "PPP.per.capita","fast_glucF")

# ---------------------------------------------------------------------
# DOMAIN ASSIGNMENTS for the block cross-validation (comment 5).
# These follow Supplementary Table S1 EXACTLY (five thematic sections):
#   1 Weather data (meteorological, incl. solar/UV)   -> "meteorological"
#   2 Sociodemographic data                           -> "sociodemographic"
#   3 Health indicators (WHO GHO)                      -> "health"
#   4 Air pollution data (WAQI, EDGAR, IQAIR)          -> "air_pollution"
#   5 Social connectedness and other variables         -> "connectedness_other"
# Verified against Table S1; every Union predictor appears once.
# ---------------------------------------------------------------------
domain <- c(
  # --- Section 1: Weather / meteorological (incl. solar & UV) ---
  OpenUV_max               = "meteorological",   # S1.1 #19  UV index
  CLRSKY_SFC_SW_DWN        = "meteorological",   # S1.1 #17  clear-sky SW irradiance
  ALLSKY_SFC_SW_DWN        = "meteorological",   # S1.1 #16  all-sky SW irradiance
  T2MWET                   = "meteorological",   # S1.1 #8   wet-bulb temperature
  T2M_MIN                  = "meteorological",   # S1.1 #3   min temperature
  # --- Section 2: Sociodemographic / economic ---
  GDP15_SM                 = "sociodemographic", # S1.2 #2
  "urban.population....2018." = "sociodemographic", # S1.2 #4
  PPP.per.capita           = "sociodemographic", # S1.2 #7
  Under.5.mort..2018.      = "sociodemographic", # S1.2 #11  (NOT health)
  # --- Section 3: Health indicators (WHO GHO) ---
  CholesterolF             = "health",           # S1.3 #3
  obesity_prev             = "health",           # S1.3 #9
  fast_glucF               = "health",           # S1.3 #12
  total_alc                = "health",           # S1.3 #16
  # --- Section 4: Air pollution (WAQI direct + EDGAR emissions) ---
  no2                      = "air_pollution",    # S1.4 #7   WAQI
  o3                       = "air_pollution",    # S1.4 #8   WAQI
  so2                      = "air_pollution",    # S1.4 #9   WAQI
  total_NH3_2015           = "air_pollution",    # S1.4 #22  EDGAR
  NMVOC_pc                 = "air_pollution",    # S1.4 #25  EDGAR
  total_SO2_2015           = "air_pollution",    # S1.4 #30  EDGAR
  wind.speed               = "air_pollution",    # S1.4 #35  WAQI (NOT meteorological)
  # --- Section 5: Social connectedness & other ---
  Weight                   = "connectedness_other" # S1.5 #3  urban/total pop ratio (NOT health)
)
# sanity: every union predictor is assigned exactly once
stopifnot(setequal(names(domain), union_cols))

# ---- skew functions copied verbatim from the original pipeline ----
fun_list <- list(
  list(to=function(x){exp(x)}, from=function(x){log(x)}),
  list(to=function(x){x^3},    from=function(x){x^(1/3)}),
  list(to=function(x){x^2},    from=function(x){x^0.5}),
  list(to=function(x){x},      from=function(x){x}),
  list(to=function(x){x^0.5},  from=function(x){x^2}),
  list(to=function(x){x^(1/3)},from=function(x){x^3}),
  list(to=function(x){log(x)}, from=function(x){exp(x)})
)
corcskew <- function(x, fun_list){
  if (any(x<=0)){
    out <- x; vals <- NA
    trans <- list(to=function(x){x}, from=function(x){x})
  } else {
    vals <- numeric(length(fun_list))
    for (i in seq(length(fun_list))) vals[i] <- skewness(fun_list[[i]][["to"]](x))
    i_min <- which.min(abs(vals)); trans <- fun_list[[i_min]]; out <- trans$to(x)
  }
  list(out=out, vals=vals, to=trans[["to"]], from=trans[["from"]])
}
deskew <- function(dfx, fun_list){
  transforms <- vector(mode="list", length=ncol(dfx))
  for (i in seq(ncol(dfx))){
    result <- corcskew(dfx[[i]], fun_list)
    transforms[[i]] <- list(to=result$to, from=result$from)
    dfx[[i]] <- result$out
  }
  list(out=dfx, transforms=transforms)
}
apply_fun_skew <- function(dfx, transforms, to_from){
  for (i in seq(ncol(dfx))) dfx[[i]] <- transforms[[i]][[to_from]](dfx[[i]])
  dfx
}

mse <- function(v1,v2) sum((v1-v2)^2)/length(v1)

# Fit ridge on a given set of predictor columns and return PROPER test R2
# (back-transformed to original R0 scale). Reused for full and reduced models.
ridge_r2 <- function(cols, df, test, r0_from, r0_mean, r0_sd, obs_test_orig){
  Xtr <- as.matrix(df[, cols, drop=FALSE]); ytr <- df$R0
  Xte <- as.matrix(test[, cols, drop=FALSE])
  cvfit <- cv.glmnet(Xtr, ytr, alpha=0, nfolds=5)
  lam <- cvfit$lambda.min
  pred_std <- as.numeric(predict(cvfit, Xte, s=lam))
  pred_orig <- r0_from(pred_std * r0_sd + r0_mean)
  ss_res <- sum((obs_test_orig - pred_orig)^2)
  ss_tot <- sum((obs_test_orig - mean(obs_test_orig))^2)
  1 - ss_res/ss_tot
}

r2_test <- numeric(repetitions)      # proper R2 (original scale), full Union model
mse_std_test <- numeric(repetitions) # standardized MSE (Table-2 check)
coef_mat <- matrix(NA, nrow=repetitions, ncol=length(union_cols),
                   dimnames=list(NULL, union_cols))

doms <- unique(domain[union_cols])
# leave-one-domain-out test R2 per split (block cross-validation)
r2_drop <- matrix(NA, nrow=repetitions, ncol=length(doms), dimnames=list(NULL, doms))

cat("=====================================================================\n")
cat(" compute_R2_and_ridge_coefs.R  — outputs for Marko to verify\n")
cat("=====================================================================\n")
cat("\nDomain map used (from Supplementary Table S1) — please verify:\n")
dm <- data.frame(variable=names(domain), domain=as.character(domain))
dm <- dm[order(dm$domain, dm$variable), ]
print(dm, row.names=FALSE)
cat(sprintf("\n%d Union predictors across %d domains: %s\n",
            length(union_cols), length(doms), paste(doms, collapse=", ")))
cat("Note: no meteorological TEMPERATURE except T2M_MIN/T2MWET enters Union;\n")
cat("      wind.speed/no2/o3/so2 are AIR POLLUTION (WAQI) per Table S1, not weather.\n")
cat("      Weight is Section 5 (urban/total pop ratio), NOT a health/body-weight var.\n\n")
flush.console()

for (rep in seq(repetitions)) {
  df <- read.csv(fname, row.names = 1)
  nr <- nrow(df); nc <- ncol(df)
  first_col <- 6
  df <- df[, first_col:nc]
  df[["dPol2017"]] <- df[["pollution.2.5..2017."]] - df[["pollution.2.5.2013.2017.avg"]]
  df <- df[, which(!colnames(df) %in% c("pollution.2.5.2013.2017.avg",
                                        "pollution.2.5..2017.",
                                        "Share.of.adults.who.are.obese......OWID."))]
  df["Maldives","GDP15_SM"] <- NA
  cs <- colSums(is.na(df)); df <- df[, cs < 100]

  in_train <- createDataPartition(df$R0, p=0.8, list=FALSE)
  test <- df[-in_train,]; df <- df[in_train,]

  # median-impute (train medians applied to both) -- as in the original
  for (col in colnames(df)) {
    mdn <- median(df[[col]], na.rm=TRUE)
    df[is.na(df[[col]]), col] <- mdn
    test[is.na(test[[col]]), col] <- mdn
  }

  # capture ORIGINAL-scale test R0 BEFORE any transform (for proper R2)
  obs_test_orig <- test$R0

  # deskew (train-learned transforms applied to test)
  result <- deskew(df, fun_list)
  df <- result$out
  test <- apply_fun_skew(test, result$transforms, "to")
  r0_from <- result$transforms[[ which(colnames(df)=="R0") ]][["from"]]

  # scale (train mean/sd applied to both)
  mns <- lapply(df, mean); sds <- lapply(df, sd)
  df   <- as.data.frame(scale(df))
  test <- as.data.frame(scale(test, center=unlist(mns), scale=unlist(sds)))
  r0_mean <- mns[["R0"]]; r0_sd <- sds[["R0"]]

  # ---- Ridge on the Union set (alpha = 0), lambda.min, as in the paper ----
  Xtr <- as.matrix(df[, union_cols]); ytr <- df$R0
  Xte <- as.matrix(test[, union_cols]); yte_std <- test$R0
  cvfit <- cv.glmnet(Xtr, ytr, alpha=0, nfolds=5)
  lam <- cvfit$lambda.min

  pred_std <- as.numeric(predict(cvfit, Xte, s=lam))   # standardized scale
  mse_std_test[rep] <- mse(pred_std, yte_std)          # -> compare to Table 2

  # back-transform predictions to ORIGINAL R0 scale
  pred_deskewed <- pred_std * r0_sd + r0_mean
  pred_orig <- r0_from(pred_deskewed)

  ss_res <- sum((obs_test_orig - pred_orig)^2)
  ss_tot <- sum((obs_test_orig - mean(obs_test_orig))^2)
  r2_test[rep] <- 1 - ss_res/ss_tot

  # standardized ridge coefficients (predictors already standardized)
  co <- as.numeric(coef(cvfit, s=lam))[-1]  # drop intercept
  coef_mat[rep, ] <- co

  # ---- BLOCK CROSS-VALIDATION: leave one domain out, refit, measure R2 drop ----
  # Uses the SAME split, deskew, scaling; only the predictor columns change.
  for (d in doms) {
    keep <- union_cols[ domain[union_cols] != d ]
    r2_reduced <- ridge_r2(keep, df, test, r0_from, r0_mean, r0_sd, obs_test_orig)
    r2_drop[rep, d] <- r2_test[rep] - r2_reduced   # how much test R2 falls without domain d
  }
}

cat("\n================= FIDELITY CHECK =================\n")
cat(sprintf("Ridge/Union standardized test MSE (median over %d splits): %.3f\n",
            repetitions, median(mse_std_test)))
cat("  -> Table 2 reports ~0.78. If this is close, the R2 below is trustworthy.\n")

cat("\n================= REVIEWER COMMENT 6 =================\n")
cat(sprintf("Ridge/Union PROPER test R2 (median over %d splits): %.3f\n",
            repetitions, median(r2_test)))
cat(sprintf("Ridge/Union PROPER test R2 (mean):                  %.3f\n",
            mean(r2_test)))

cat("\n================= REVIEWER COMMENT 5 =================\n")
cat("Absolute standardized Ridge coefficients, Union set (mean over splits):\n")
abs_mean <- sort(colMeans(abs(coef_mat)), decreasing=TRUE)
print(round(abs_mean, 3))

out <- data.frame(variable=names(abs_mean),
                  abs_std_coef=round(as.numeric(abs_mean),3))
write.csv(out, "TableS5_ridge_union_abs_coefs.csv", row.names=FALSE)
cat("\nWrote TableS5_ridge_union_abs_coefs.csv\n")

cat("\n========== REVIEWER COMMENT 5 (BLOCK CROSS-VALIDATION) ==========\n")
cat("Method: leave-one-domain-out. For each domain, all its predictors are\n")
cat("removed, ridge is refit on the SAME split/preprocessing, and the drop in\n")
cat("proper test R2 is recorded. A larger drop = the domain contributes more\n")
cat("unique predictive information. This is robust to within-domain collinearity\n")
cat("and does not depend on coefficient bookkeeping.\n\n")

grp_n <- sapply(doms, function(d) sum(domain[union_cols]==d))
blk <- data.frame(
  domain          = doms,
  n_predictors    = as.integer(grp_n),
  meanR2_drop     = round(colMeans(r2_drop), 3),
  medianR2_drop   = round(apply(r2_drop, 2, median), 3)
)
blk <- blk[order(-blk$meanR2_drop), ]
cat(sprintf("Full Union model median test R2: %.3f\n\n", median(r2_test)))
cat("Leave-one-domain-out drop in test R2 (mean & median over splits):\n")
print(blk, row.names=FALSE)
cat("\n  meanR2_drop = average fall in test R2 when the domain is removed\n")
cat("  (can be slightly negative if a domain adds noise on some splits)\n")
write.csv(blk, "TableS6_block_cv_domain_dropR2.csv", row.names=FALSE)
cat("\nWrote TableS6_block_cv_domain_dropR2.csv\n")

cat("\n---------- secondary: summed |coef| per domain (for comparison) ----------\n")
grp_sum <- sapply(doms, function(d) mean(rowSums(abs(coef_mat[, names(domain)[domain==d], drop=FALSE]))))
grp2 <- data.frame(domain=doms, n_predictors=as.integer(grp_n),
                   sum_abs_coef=round(grp_sum,3),
                   share=round(grp_sum/sum(grp_sum),3))
grp2 <- grp2[order(-grp2$sum_abs_coef),]
print(grp2, row.names=FALSE)
write.csv(grp2, "TableS7_summed_coef_per_domain.csv", row.names=FALSE)
cat("\nWrote TableS7_summed_coef_per_domain.csv (secondary reference only)\n")
cat("\nIf block-CV and summed-|coef| RANK THE DOMAINS THE SAME WAY, the domain\n")
cat("story is robust. If they DISAGREE, report block-CV and note method-sensitivity.\n")

cat("\n=====================================================================\n")
cat(" CONSOLIDATED SUMMARY (paste into the email to Marko)\n")
cat("=====================================================================\n")
cat(sprintf("Fidelity: Ridge/Union standardized test MSE = %.3f (Table 2 ~0.78)\n",
            median(mse_std_test)))
cat(sprintf("Comment 6: Ridge/Union proper test R2 = %.3f (median), %.3f (mean), n=%d splits\n",
            median(r2_test), mean(r2_test), repetitions))
cat("Comment 5 primary (block-CV leave-one-domain-out drop in test R2):\n")
for (i in seq_len(nrow(blk)))
  cat(sprintf("   %-20s n=%d  meanDrop=%+.3f  medianDrop=%+.3f\n",
              blk$domain[i], blk$n_predictors[i], blk$meanR2_drop[i], blk$medianR2_drop[i]))
cat("Files written: TableS5_ridge_union_abs_coefs.csv, TableS6_block_cv_domain_dropR2.csv,\n")
cat("               TableS7_summed_coef_per_domain.csv\n")
cat("\nOPEN ISSUES to raise with Marko:\n")
cat(" - Domain map is from Table S1; confirm the 5 borderline calls above.\n")
cat(" - Between-domain collinearity: leave-one-domain-out UNDER-credits correlated\n")
cat("   domains (dropped signal is recoverable from others). Report as descriptive.\n")
cat(" - UV argument in the paper should rest on peak-timing/UV-min alignment (Fig 8C),\n")
cat("   NOT on coefficient magnitude (OpenUV_max ridge |coef| is small).\n")
cat("=====================================================================\n")
