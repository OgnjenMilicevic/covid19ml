# =====================================================================
# make_OLS_refit_coefs.R
# Regenerates the post-selection OLS standardized coefficients on the
# Union predictor set (the "OpenUV_max = 0.43 leads" table) FROM SCRATCH
# using final_df.csv, so it is reproducible from committed public data
# (does NOT depend on importance_matrix.csv, which is not in the repo).
#
# Output is the table Marko's response calls:
#   "Absolute standardized coefficients from the post-selection OLS refit
#    on the Union predictor set."
#
# NOTE ON NUMBERING: manuscript + referee-2 response currently say "Table S5".
# If you renumber to S4, change those two references too. This script just
# writes the CSV; rename the file/caption to match whichever you choose.
#
# Run from inside "SarsCov2 Regression":
#   Rscript make_OLS_refit_coefs.R
# =====================================================================

suppressMessages({ library(e1071) })   # skewness()

fname <- "final_df.csv"

union_cols <- c("total_alc","OpenUV_max","wind.speed","GDP15_SM","obesity_prev",
  "total_NH3_2015","urban.population....2018.","total_SO2_2015","no2",
  "CLRSKY_SFC_SW_DWN","ALLSKY_SFC_SW_DWN","CholesterolF","so2",
  "Under.5.mort..2018.","T2MWET","T2M_MIN","Weight","NMVOC_pc","o3",
  "PPP.per.capita","fast_glucF")

# ---- skew helpers (verbatim from the modeling pipeline) ----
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
  for (i in seq(ncol(dfx))) dfx[[i]] <- corcskew(dfx[[i]], fun_list)$out
  dfx }

# ---- preprocess exactly as the pipeline does, on the FULL dataset ----
df <- read.csv(fname, row.names = 1, check.names = FALSE)
df <- df[, 6:ncol(df)]
df[["dPol2017"]] <- df[["pollution.2.5..2017."]] - df[["pollution.2.5.2013.2017.avg"]]
df <- df[, !colnames(df) %in% c("pollution.2.5.2013.2017.avg","pollution.2.5..2017.",
                                "Share.of.adults.who.are.obese......OWID.")]
df["Maldives","GDP15_SM"] <- NA
df <- df[, colSums(is.na(df)) < 100]

# median-impute (full-data medians; this is a descriptive full-data refit)
for (col in colnames(df)) df[is.na(df[[col]]), col] <- median(df[[col]], na.rm = TRUE)

# deskew, then standardize (center + scale) so coefficients are comparable
df <- deskew(df, fun_list)
df <- as.data.frame(scale(df))

stopifnot(all(union_cols %in% colnames(df)))

# ---- post-selection OLS refit on the Union set, standardized coefficients ----
form <- as.formula(paste("R0 ~", paste(sprintf("`%s`", union_cols), collapse = " + ")))
ols  <- lm(form, data = df)

# ---------- DIAGNOSTIC: why might coefficients be missing? ----------
X <- as.matrix(df[, union_cols])
cat("=== DIAGNOSTICS ===\n")
cat(sprintf("rows used in fit           : %d (should be 118; if ~95, data was split upstream)\n", nrow(df)))
cat(sprintf("Union predictors           : %d\n", length(union_cols)))
cat(sprintf("design-matrix rank         : %d (aliasing if < %d)\n", qr(X)$rank, length(union_cols)))
cat(sprintf("condition number           : %.1f\n", kappa(scale(X))))
na_coef <- names(which(is.na(coef(ols))))
if (length(na_coef) > 0) {
  cat("COEFFICIENTS SET TO NA (aliased by lm):\n"); print(na_coef)
} else cat("All coefficients estimated (none NA).\n")
# any columns that became constant/NaN after deskew+scale (a common cause)?
bad <- names(which(sapply(df[, union_cols], function(z) any(!is.finite(z)) || sd(z)==0)))
if (length(bad) > 0) { cat("NON-FINITE / CONSTANT columns after preprocessing:\n"); print(bad) }
cat("===================\n\n")

co   <- coef(ols)[-1]                       # drop intercept
co   <- co[!is.na(co)]                      # keep only estimated coefficients
names(co) <- gsub("`", "", names(co))

S <- data.frame(
  variable      = names(co),
  std_coef      = round(as.numeric(co), 3),
  abs_std_coef  = round(abs(as.numeric(co)), 3),
  stringsAsFactors = FALSE
)
S <- S[order(-S$abs_std_coef), ]
S$rank <- seq_len(nrow(S))

cat("=== Post-selection OLS standardized coefficients (Union) ===\n")
cat("Top of ranking (verify OpenUV_max leads, ~0.43):\n")
print(head(S[, c("rank","variable","abs_std_coef")], 25), row.names = FALSE)

write.csv(S, "TableS_OLS_refit_Union_coefs.csv", row.names = FALSE)
cat("\nWrote TableS_OLS_refit_Union_coefs.csv\n")
cat("Rename to TableS4/TableS5 to match the number you choose in the manuscript.\n")
