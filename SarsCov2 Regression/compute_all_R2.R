# =====================================================================
# compute_all_R2.R
# Proper test R2 for ALL nine algorithms x six predictor sets (comment 6).
#
# METHOD (report this to Marko):
#   For each of 100 train/test splits, the model is fixed and predictions are
#   made on the held-out test countries. Predictions are back-transformed to the
#   ORIGINAL R0 scale (undo standardization, then undo the per-variable skew
#   transform), and R2 is computed against the test set's own mean:
#
#       R2_split = 1 - sum((y - yhat)^2) / sum((y - mean(y_test))^2)
#
#   with y = observed original-scale test R0, yhat = back-transformed prediction,
#   mean(y_test) = mean of observed test R0 IN THAT SPLIT. Reported value = MEDIAN
#   of R2_split over the 100 splits.
#   - Denominator uses the TEST set's own TSS (not training variance): standard
#     test R2, not 1 - standardized_MSE.
#   - Using mean(y_test) is NOT leakage: the model is already fixed; the test mean
#     only scores it, never fits or selects it.
#   - This is NOT caret::postResample Rsquared (= squared Pearson correlation),
#     which ignores bias/scale errors.
#
# HYPERPARAMETERS: taken from Supplementary Table S2 (the reported final tuning),
#   so models are NOT re-tuned per split (re-tuning would give different models
#   than the paper). Linear/penalized fits are essentially exact; RF/SVR/XGB use
#   the Table S2 values with library defaults for any parameter not in S2 (flagged).
#
# Each cell is wrapped in tryCatch: a model that errors yields NA (with a warning)
# instead of stopping the run. A standardized-MSE column is printed next to R2 so
# you can verify which cells reproduce Table 2.
#
# Run from inside "SarsCov2 Regression" (where final_df.csv is):
#   Rscript compute_all_R2.R
# =====================================================================

set.seed(777)
suppressMessages({
  library(caret); library(glmnet); library(e1071); library(MASS); library(pls)
  have_ranger  <- requireNamespace("ranger",  quietly=TRUE)
  have_xgboost <- requireNamespace("xgboost", quietly=TRUE)
})

repetitions <- 100
fname <- "final_df.csv"

# ---- predictor sets (Table 1) ----
sets <- list(
  SAIC   = c("so2","Weight","NMVOC_pc","o3","PPP.per.capita","fast_glucF","obesity_prev"),
  Lasso1 = c("T2M_MIN","so2","CholesterolF","total_alc"),
  Lasso2 = c("T2MWET","ALLSKY_SFC_SW_DWN","so2","CholesterolF","total_alc"),
  RF1    = c("total_alc","OpenUV_max","wind.speed","GDP15_SM","obesity_prev","total_NH3_2015",
             "urban.population....2018.","total_SO2_2015","no2","CLRSKY_SFC_SW_DWN",
             "ALLSKY_SFC_SW_DWN","CholesterolF","so2"),
  RF2    = c("total_alc","OpenUV_max","wind.speed","GDP15_SM","obesity_prev","total_NH3_2015",
             "total_SO2_2015","Under.5.mort..2018.","no2","CholesterolF"),
  Union  = c("total_alc","OpenUV_max","wind.speed","GDP15_SM","obesity_prev","total_NH3_2015",
             "urban.population....2018.","total_SO2_2015","no2","CLRSKY_SFC_SW_DWN",
             "ALLSKY_SFC_SW_DWN","CholesterolF","so2","Under.5.mort..2018.","T2MWET",
             "T2M_MIN","Weight","NMVOC_pc","o3","PPP.per.capita","fast_glucF")
)

# ---- Table S2 hyperparameters, per predictor set ----
# N=PCR ncomp; ridge/lasso/en lambda; en_alpha (mix); rf mtry/min.node.size;
# svr cost; xgb nrounds/eta/max_depth/gamma/colsample/min_child_weight/subsample.
S2 <- list(
  SAIC  =list(N=5,ridge=0.158,lasso=0.013,en=0.061,en_a=0.1,mtry=5,mns=4,C=2,
              xnr=300,xeta=0.01,xmd=2,xgam=0.05,xcls=0.8,xmcw=1,xsbs=0.5),
  Lasso1=list(N=2,ridge=0.501,lasso=1e-05,en=0.265,en_a=0.1,mtry=1,mns=3,C=1,
              xnr=250,xeta=0.01,xmd=2,xgam=0.1,xcls=0.8,xmcw=1,xsbs=0.75),
  Lasso2=list(N=2,ridge=0.501,lasso=0.01,en=0.299,en_a=0.1,mtry=5,mns=10,C=0.5,
              xnr=400,xeta=0.005,xmd=2,xgam=0.5,xcls=0.6,xmcw=1,xsbs=1),
  RF1   =list(N=2,ridge=0.794,lasso=0.126,en=0.343,en_a=0.1,mtry=3,mns=9,C=2,
              xnr=750,xeta=0.005,xmd=2,xgam=0.9,xcls=0.4,xmcw=2,xsbs=0.75),
  RF2   =list(N=2,ridge=0.501,lasso=0.040,en=0.284,en_a=0.1,mtry=3,mns=9,C=1,
              xnr=600,xeta=0.005,xmd=2,xgam=0.7,xcls=0.4,xmcw=1,xsbs=0.75),
  Union =list(N=3,ridge=0.631,lasso=0.032,en=0.218,en_a=0.1,mtry=4,mns=6,C=1,
              xnr=750,xeta=0.005,xmd=2,xgam=0.7,xcls=0.4,xmcw=2,xsbs=0.5)
)

# ---- skew helpers (verbatim from the pipeline) ----
fun_list <- list(
  list(to=function(x){exp(x)}, from=function(x){log(x)}),
  list(to=function(x){x^3},    from=function(x){x^(1/3)}),
  list(to=function(x){x^2},    from=function(x){x^0.5}),
  list(to=function(x){x},      from=function(x){x}),
  list(to=function(x){x^0.5},  from=function(x){x^2}),
  list(to=function(x){x^(1/3)},from=function(x){x^3}),
  list(to=function(x){log(x)}, from=function(x){exp(x)}))
corcskew <- function(x, fun_list){
  if (any(x<=0)){ out<-x; trans<-list(to=function(x){x}, from=function(x){x})
  } else { vals<-sapply(fun_list, function(f) skewness(f[["to"]](x)))
    trans<-fun_list[[which.min(abs(vals))]]; out<-trans$to(x) }
  list(out=out, to=trans[["to"]], from=trans[["from"]]) }
deskew <- function(dfx, fun_list){
  transforms <- vector("list", ncol(dfx))
  for (i in seq(ncol(dfx))){ r<-corcskew(dfx[[i]],fun_list)
    transforms[[i]]<-list(to=r$to, from=r$from); dfx[[i]]<-r$out }
  list(out=dfx, transforms=transforms) }
apply_fun_skew <- function(dfx, transforms, to_from){
  for (i in seq(ncol(dfx))) dfx[[i]] <- transforms[[i]][[to_from]](dfx[[i]]); dfx }

mse <- function(v1,v2) sum((v1-v2)^2)/length(v1)
r2_from_std <- function(pred_std, obs_orig, r0_from, r0_mean, r0_sd){
  pred_orig <- r0_from(pred_std * r0_sd + r0_mean)
  1 - sum((obs_orig - pred_orig)^2)/sum((obs_orig - mean(obs_orig))^2) }

algos <- c("OLS","Robust","PCR","Ridge","Lasso","ElasticNet","RandomForest","SVR","XGBoost")
# storage: [algo, set, split] for R2 and standardized MSE
R2A  <- array(NA, c(length(algos), length(sets), repetitions),
              dimnames=list(algos, names(sets), NULL))
MSEA <- array(NA, c(length(algos), length(sets), repetitions),
              dimnames=list(algos, names(sets), NULL))

cat("Running", repetitions, "splits x", length(sets), "sets x", length(algos), "algorithms...\n")
if (!have_ranger)  cat("  NOTE: package 'ranger' not installed -> RandomForest = NA\n")
if (!have_xgboost) cat("  NOTE: package 'xgboost' not installed -> XGBoost = NA\n")

for (rep in seq(repetitions)) {
  df <- read.csv(fname, row.names=1)
  df <- df[, 6:ncol(df)]
  df[["dPol2017"]] <- df[["pollution.2.5..2017."]] - df[["pollution.2.5.2013.2017.avg"]]
  df <- df[, !colnames(df) %in% c("pollution.2.5.2013.2017.avg","pollution.2.5..2017.",
                                  "Share.of.adults.who.are.obese......OWID.")]
  df["Maldives","GDP15_SM"] <- NA
  df <- df[, colSums(is.na(df)) < 100]

  in_train <- createDataPartition(df$R0, p=0.8, list=FALSE)
  test <- df[-in_train,]; df <- df[in_train,]
  for (col in colnames(df)) { m <- median(df[[col]], na.rm=TRUE)
    df[is.na(df[[col]]),col] <- m; test[is.na(test[[col]]),col] <- m }

  obs_test_orig <- test$R0
  res <- deskew(df, fun_list); df <- res$out
  test <- apply_fun_skew(test, res$transforms, "to")
  r0_from <- res$transforms[[ which(colnames(df)=="R0") ]][["from"]]
  mns <- lapply(df, mean); sds <- lapply(df, sd)
  df   <- as.data.frame(scale(df))
  test <- as.data.frame(scale(test, center=unlist(mns), scale=unlist(sds)))
  r0_mean <- mns[["R0"]]; r0_sd <- sds[["R0"]]

  for (sn in names(sets)) {
    cols <- sets[[sn]]; hp <- S2[[sn]]
    form <- as.formula(paste("R0 ~", paste(sprintf("`%s`", cols), collapse=" + ")))
    Xtr <- as.matrix(df[, cols, drop=FALSE]); Xte <- as.matrix(test[, cols, drop=FALSE])
    ytr <- df$R0; yte_std <- test$R0

    fit_eval <- function(predfun) {
      p <- tryCatch(predfun(), error=function(e){ warning(e$message); rep(NA_real_, length(yte_std)) })
      list(r2  = if (all(is.na(p))) NA else r2_from_std(p, obs_test_orig, r0_from, r0_mean, r0_sd),
           mse = if (all(is.na(p))) NA else mse(p, yte_std))
    }
    store <- function(a, res) { R2A[a, sn, rep] <<- res$r2; MSEA[a, sn, rep] <<- res$mse }

    store("OLS",        fit_eval(function() as.numeric(predict(lm(form, data=df), test))))
    store("Robust",     fit_eval(function() as.numeric(predict(rlm(form, data=df, maxit=100), test))))
    store("PCR",        fit_eval(function() as.numeric(predict(pcr(form, data=df, scale=TRUE), test, ncomp=hp$N))))
    store("Ridge",      fit_eval(function() as.numeric(predict(glmnet(Xtr, ytr, alpha=0,   lambda=hp$ridge), Xte, s=hp$ridge))))
    store("Lasso",      fit_eval(function() as.numeric(predict(glmnet(Xtr, ytr, alpha=1,   lambda=hp$lasso), Xte, s=hp$lasso))))
    store("ElasticNet", fit_eval(function() as.numeric(predict(glmnet(Xtr, ytr, alpha=hp$en_a, lambda=hp$en), Xte, s=hp$en))))
    if (have_ranger)
      store("RandomForest", fit_eval(function() {
        m <- ranger::ranger(form, data=df, mtry=hp$mtry, min.node.size=hp$mns,
                            splitrule="extratrees", num.trees=500)
        as.numeric(predict(m, test)$predictions) }))
    store("SVR",        fit_eval(function() as.numeric(predict(svm(form, data=df, cost=hp$C), test))))
    if (have_xgboost)
      store("XGBoost",  fit_eval(function() {
        m <- xgboost::xgboost(data=Xtr, label=ytr, nrounds=hp$xnr, eta=hp$xeta,
              max_depth=hp$xmd, gamma=hp$xgam, colsample_bytree=hp$xcls,
              min_child_weight=hp$xmcw, subsample=hp$xsbs, verbose=0)
        as.numeric(predict(m, Xte)) }))
  }
  if (rep %% 10 == 0) cat("  split", rep, "done\n")
}

med <- function(A) apply(A, c(1,2), median, na.rm=TRUE)
R2_med  <- round(med(R2A),  3)
MSE_med <- round(med(MSEA), 3)

cat("\n=====================================================================\n")
cat(" TEST R2 (median over", repetitions, "splits) -- proper, original-scale\n")
cat("=====================================================================\n")
print(R2_med)
cat("\n=====================================================================\n")
cat(" STANDARDIZED test MSE (median) -- FIDELITY CHECK vs Table 2\n")
cat(" (Ridge/Union should be ~0.78; large mismatches flag models to re-verify)\n")
cat("=====================================================================\n")
print(MSE_med)

write.csv(R2_med,  "R2_median_all_models.csv")
write.csv(MSE_med, "MSEstd_median_all_models.csv")
cat("\nWrote R2_median_all_models.csv and MSEstd_median_all_models.csv\n")

cat("\n--- CONFIDENCE NOTES (for Marko) ---\n")
cat("HIGH confidence (near-deterministic given Table S2 lambda/ncomp):\n")
cat("  OLS, Robust, PCR, Ridge, Lasso, ElasticNet.\n")
cat("APPROXIMATE (Table S2 values + library defaults for unlisted params):\n")
cat("  RandomForest (num.trees=500 default), SVR (default epsilon/gamma; only\n")
cat("  cost from S2), XGBoost. Verify these hyperparameters against your code\n")
cat("  if the standardized-MSE fidelity column is far from Table 2 for them.\n")
