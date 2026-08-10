library("caret")
library("MASS")
library("tidyverse")
library("pls")
library("glmnet")
library("countrycode")
library("e1071")
library("plyr")
library("zoo")
library("rootSolve")
library("itsmr")
set.seed(777)

do_transform <- TRUE

fname <- "final_df.csv"
df <- read.csv(fname, row.names = 1)
nr <- nrow(df)
nc <- ncol(df)
kAIC <- log(nr)
nfolds <- 5

# Subset numerical values
first_col <- 6 # careful here, might change
df <- df[,first_col:nc]
original_R0 <- df$R0

# Create columns
df[["dPol2017"]] <- df[["pollution.2.5..2017."]] - df[["pollution.2.5.2013.2017.avg"]]
# Drop columns
df <- df[,which(!colnames(df) %in% c("pollution.2.5.2013.2017.avg",
                                     "pollution.2.5..2017.",
                                     "Share.of.adults.who.are.obese......OWID."))]

# Correct values
df["Maldives","GDP15_SM"] <- NA

# Filter mostly missing columns
cs <- colSums(is.na(df))
print(cs[cs>0])
df <- df[,cs<100]
nc <- ncol(df)

# Remaining missing values
for (col in colnames(df)) {
  mdn <- median(df[[col]], na.rm = TRUE)
  df[is.na(df[[col]]), col] <- mdn
}

################
# AUTO CORRECT SKEWNESS
################
if (do_transform) {
  fun_list <- list(
    list(to=function(x){exp(x)}, from=function(x){log(x)}),
    list(to=function(x){x^3}, from=function(x){x^(1/3)}),
    list(to=function(x){x^2}, from=function(x){x^0.5}),
    list(to=function(x){x}, from=function(x){x}),
    list(to=function(x){x^0.5}, from=function(x){x^2}),
    list(to=function(x){x^(1/3)}, from=function(x){x^3}),
    list(to=function(x){log(x)}, from=function(x){exp(x)})
  )
  
  corcskew <- function(x, fun_list){
    if (any(x<=0)){
      #print(x)
      out <- x
      vals <- NA
      trans <- list(to=function(x){x}, from=function(x){x})
    } else {
      vals <- numeric(length(fun_list))
      for (i in seq(length(fun_list))) {
        vals[i] <- skewness(fun_list[[i]][["to"]](x))
      }
      i_min <- which.min(abs(vals))
      trans <- fun_list[[i_min]]
      out <- trans$to(x)
    }
    list(out=out,vals=vals,to=trans[["to"]],from=trans[["from"]])
  }
  
  deskew <- function(dfx, fun_list){
    transforms <- vector(mode = "list", length = ncol(dfx))
    for (i in seq(ncol(dfx))){
      result <- corcskew(dfx[[i]],fun_list)
      transforms[[i]] <- list(to=result$to, from=result$from)
      dfx[[i]] <- result$out
      print(result$vals)
      print(result$to)
    }
    list(out=dfx, transforms=transforms)
  }
  
  apply_fun_skew <- function(dfx, transforms, to_from){
    for (i in seq(ncol(dfx))){
      dfx[[i]] <- transforms[[i]][[to_from]](dfx[[i]])
    }
    dfx
  }
  
  result <- deskew(df, fun_list)
  df <- result$out
}

##########################
# Normalize
mns <- lapply(df, mean)
sds <- lapply(df, sd)
df <- as.data.frame(scale(df))

# PCA on segments
######################
cols <- c("T2M","T2M_MAX","T2M_MIN","T10M","T10M_MAX","T10M_MIN","TS","temperature")
temp.pca <- prcomp(df[,cols], center = TRUE,scale. = TRUE)

# df <- df[,!colnames(df) %in% cols] # no need to remove
df$Tpc1 <- temp.pca$x[,1]
df$Tpc2 <- temp.pca$x[,2]
mns[["Tpc1"]] <- mean(df$Tpc1)
mns[["Tpc2"]] <- mean(df$Tpc2)
sds[["Tpc1"]] <- sd(df$Tpc1)
sds[["Tpc2"]] <- sd(df$Tpc2)


model_list <- list()

# Set seed for analyses
set.seed (666)

print("-------------------")
print("OLS regression")
print("-------------------")

# Formulas
#################

form.saic <- R0 ~ so2 + Weight + NMVOC_pc + o3 + PPP.per.capita + fast_glucF + obesity_prev

form.lasso1 <- R0 ~ T2M_MIN + so2 + CholesterolF + total_alc
form.lasso2 <- R0 ~ T2MWET + ALLSKY_SFC_SW_DWN + so2 + CholesterolF + total_alc

form.rf1 <- R0 ~ total_alc + OpenUV_max + wind.speed + GDP15_SM + obesity_prev + total_NH3_2015 + 
  urban.population....2018. + total_SO2_2015 + no2 + 
  CLRSKY_SFC_SW_DWN + ALLSKY_SFC_SW_DWN + CholesterolF + so2
form.rf2 <- R0 ~ total_alc + OpenUV_max + wind.speed + GDP15_SM + obesity_prev + total_NH3_2015 + 
   total_SO2_2015 + Under.5.mort..2018. + no2 + CholesterolF

form.uni <- R0 ~ total_alc + OpenUV_max + wind.speed + GDP15_SM + obesity_prev + total_NH3_2015 + 
  urban.population....2018. + total_SO2_2015 + no2 + 
  CLRSKY_SFC_SW_DWN + ALLSKY_SFC_SW_DWN + CholesterolF + so2 + Under.5.mort..2018. + T2MWET + T2M_MIN +
  Weight + NMVOC_pc + o3 + PPP.per.capita + fast_glucF

formula_list <- list(saic = form.saic,
                     lasso1 = form.lasso1,
                     lasso2 = form.lasso2,
                     rf1 = form.rf1,
                     rf2 = form.rf2,
                     uni = form.uni)
mod_names <- c("saic", "lasso1", "lasso2", "rf1", "rf2", "uni")

# Create df of hyperparameters
hyp_fname <- "par_mat_100.csv"
hyp_df <- read.csv(hyp_fname, row.names = 1)
  
# Models
###################

lm_list <- list()
for (name in mod_names){
  form <- formula_list[[name]]
  lm_mod <- lm(form, data=df)
  lm_list <- c(lm_list, list(lm_mod))
}
names(lm_list) <- mod_names
model_list <- c(model_list, "ols" = list(lm_list))
  
print("-------------------")
print("Robust regression")
print("-------------------")

rlm_list <- list()
for (form in formula_list){
  rlm_mod <- rlm(form, data=df, maxit = 100)
  rlm_list <- c(rlm_list, list(rlm_mod))
  print("Underweighted obsevations:")
  print(rownames(df)[rlm_mod$w < 0.8])
}
names(rlm_list) <- mod_names
model_list <- c(model_list, "robust" = list(rlm_list))
  
  
print("-------------------")
print("Principal component regression")
print("-------------------")
  
pcr_list <- list()
for (name in mod_names){
  form <- formula_list[[name]]
  pcr_mod <- pcr(form, data=df, scale = TRUE, validation = "CV")
  pcr_list <- c(pcr_list, list(pcr_mod))
}
names(pcr_list) <- mod_names
model_list <- c(model_list, "pcr" = list(pcr_list))
  
  
print("-------------------")
print("Ridge regression")
print("-------------------")

# Parameters
lambdas <- 10^seq(4, -5, by = -.1)

ridge_list <- list()
for (name in mod_names){
  form <- formula_list[[name]]
  x <- df[,all.vars(form[[3]])]
  ridge_mod <- cv.glmnet(as.matrix(x), df$R0, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=nfolds)
  ridge_list <- c(ridge_list, list(ridge_mod))
}
names(ridge_list) <- mod_names
model_list <- c(model_list, "ridge" = list(ridge_list))
  
  
print("-------------------")
print("Lasso regression")
print("-------------------")
  
lasso_list <- list()
for (name in mod_names){
  form <- formula_list[[name]]
  x <- df[,all.vars(form[[3]])]
  lasso_mod <- cv.glmnet(as.matrix(x), df$R0, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=nfolds)
  lasso_list <- c(lasso_list, list(lasso_mod))
}
names(lasso_list) <- mod_names
model_list <- c(model_list, "lasso" = list(lasso_list))
  
  
print("-------------------")
print("ElasticNet regression")
print("-------------------")

en_list <- list()
for (name in mod_names){
  form <- formula_list[[name]]
  x <- df[,all.vars(form[[3]])]
  en_mod <- cv.glmnet(as.matrix(x), df$R0, alpha = hyp_df[name, "en_alp"], 
                      lambda = lambdas, type.measure="mse", nfolds=nfolds)
  en_list <- c(en_list, list(en_mod))
}
names(en_list) <- mod_names
model_list <- c(model_list, "en" = list(en_list))

print("-------------------")
print("Random forest regression")
print("-------------------")

rf_list <- list()
for (name in mod_names){
  form <- formula_list[[name]]
  nfeat <- length(all.vars(form[[3]]))
  mtry_vals <- round(hyp_df[name, "rf_mtry"])
  tuneGrid <- expand.grid(mtry=mtry_vals,
                          min.node.size = round(hyp_df[name, "rf_mns"]),
                          splitrule=hyp_df[name, "rf_spr"])
  rf_all <- train(
    form, data = df,
    method = "ranger",
    importance="permutation", 
    tuneGrid = tuneGrid)
  rf_mod <- rf_all$finalModel
  rf_list <- c(rf_list, list(rf_mod))
}
names(rf_list) <- mod_names
model_list <- c(model_list, "rf" = list(rf_list))


print("-------------------")
print("Support vector regression")
print("-------------------")

sv_list <- list()
for (name in mod_names){
  form <- formula_list[[name]]
  sv_mod <- svm(form,  data = df, epsilon = hyp_df[name, "sv_eps"], cost = hyp_df[name, "sv_cost"])
  sv_list <- c(sv_list, list(sv_mod))
}
names(sv_list) <- mod_names
model_list <- c(model_list, "sv" = list(sv_list))
  
  
print("-------------------")
print("XGBoost regression")
print("-------------------")

xgb_list <- list()
for (name in mod_names){
  form <- formula_list[[name]]
  final_grid <- expand.grid(
    nrounds = hyp_df[name, "xgb_nro"],
    eta = hyp_df[name, "xgb_eta"],
    max_depth = hyp_df[name, "xgb_mxd"],
    gamma = hyp_df[name, "xgb_gam"],
    colsample_bytree = hyp_df[name, "xgb_cls"],
    min_child_weight = hyp_df[name, "xgb_mcw"],
    subsample = hyp_df[name, "xgb_sbs"]
  )
  train_control <- caret::trainControl(
    method = "none",
    verboseIter = FALSE, # no training log
    allowParallel = FALSE # FALSE for reproducible results 
  )
  
  xgb_mod <- caret::train(
    form, 
    data = df,
    trControl = train_control,
    tuneGrid = final_grid,
    method = "xgbTree",
    verbose = TRUE,
    nthread = 1,
    objective ='reg:squarederror' # added to suppress warnings
  )
  xgb_list <- c(xgb_list, list(xgb_mod))
}
names(xgb_list) <- mod_names
model_list <- c(model_list, "xgb" = list(xgb_list))

  
weighted_predicitons <- function(model_list, df, weights, agg){
  ind_pred <- 0
  list_of_predictions <- list()
  for (name in mod_names){
    form <- formula_list[[name]]
    
    vec <- predict(model_list[["ols"]][[name]], df)
    wgt <- weights["OLS Regression",paste0(name,"_test")]
    if (!is.na(wgt)) {
      ind_pred = ind_pred + 1
      list_of_predictions[[ind_pred]] <- vec * wgt
    }
    
    vec <- predict(model_list[["robust"]][[name]], df)
    wgt <- weights["Robust Regression",paste0(name,"_test")]
    if (!is.na(wgt)) {
      ind_pred = ind_pred + 1
      list_of_predictions[[ind_pred]] <- vec * wgt
    }
    
    mod <- model_list[["pcr"]][[name]]
    par <- as.integer(which.min(MSEP(mod)$val["CV","R0",])) - 1
    vec <- predict(mod, df, ncomp = par)
    wgt <- weights["PC Regression",paste0(name,"_test")]
    if (!is.na(wgt)) {
      ind_pred = ind_pred + 1
      list_of_predictions[[ind_pred]] <- vec * wgt
    }
    
    mod <- model_list[["ridge"]][[name]]
    lam <- mod$lambda.min
    cols <- attr(terms(form), "term.labels")
    vec <- predict(mod, as.matrix(df[,cols]), s = lam)
    wgt <- weights["Ridge Regression",paste0(name,"_test")]
    if (!is.na(wgt)) {
      ind_pred = ind_pred + 1
      list_of_predictions[[ind_pred]] <- vec * wgt
    }
    
    mod <- model_list[["lasso"]][[name]]
    lam <- mod$lambda.min
    cols <- attr(terms(form), "term.labels")
    vec <- predict(mod, as.matrix(df[,cols]), s = lam)
    wgt <- weights["Lasso Regression",paste0(name,"_test")]
    if (!is.na(wgt)) {
      ind_pred = ind_pred + 1
      list_of_predictions[[ind_pred]] <- vec * wgt
    }
    
    mod <- model_list[["en"]][[name]]
    lam <- mod$lambda.min
    cols <- attr(terms(form), "term.labels")
    vec <- predict(mod, as.matrix(df[,cols]), s = lam)
    wgt <- weights["ElasticNet Regression",paste0(name,"_test")]
    if (!is.na(wgt)) {
      ind_pred = ind_pred + 1
      list_of_predictions[[ind_pred]] <- vec * wgt
    }
    
    vec <- predict(model_list[["rf"]][[name]], df)$predictions
    wgt <- weights["Random Forest Regression",paste0(name,"_test")]
    if (!is.na(wgt)) {
      ind_pred = ind_pred + 1
      list_of_predictions[[ind_pred]] <- vec * wgt
    }
    
    vec <- predict(model_list[["sv"]][[name]], df)
    wgt <- weights["Support Vector Regression",paste0(name,"_test")]
    if (!is.na(wgt)) {
      ind_pred = ind_pred + 1
      list_of_predictions[[ind_pred]] <- vec * wgt
    }
    
    vec <- predict(model_list[["xgb"]][[name]], df)
    wgt <- weights["XGBoost Regression",paste0(name,"_test")]
    if (!is.na(wgt)) {
      ind_pred = ind_pred + 1
      list_of_predictions[[ind_pred]] <- vec * wgt
    }
  }
  mat <- do.call(cbind, list_of_predictions)
  if (agg == "mean"){
    final <- rowSums(mat)/sum(weights, na.rm = TRUE)
  }
  if (agg == "median"){
    final <- apply(mat, 1, median)
  }
  final
}
  
mean_mat <- read.csv("mean_mat_100.csv")
rownames(mean_mat) <- mean_mat[[1]]

# # Weighted mean 1/MSE
# mean_weights <- as.matrix(mean_mat[,seq(3,13,by=2)])
# mean_weights[mean_weights > 0.8] <- NA
# mean_weights <- 1/mean_weights
# wp_train_mean <- weighted_predicitons(model_list, df, mean_weights, "mean")
# ensamble_train_mean <- mse(wp_train_mean, df$R0)
# 
# # Ensemble median
# median_weights <- as.matrix(mean_mat[,seq(3,13,by=2)])
# median_weights <- ifelse(median_weights > 0.8, NA, 1)
# wp_train_median <- weighted_predicitons(model_list, df, median_weights, "median")
# ensamble_train_median <- mse(wp_train_median, df$R0)

library("openxlsx")
fname <- "countries_0.1_10year_average_full.xlsx"
df_raw <- read.xlsx(fname)

# Fill problematic missing
df_raw$BUCAP15[is.na(df_raw$BUCAP15)] <- median(df_raw$BUCAP15, na.rm = TRUE)
df_raw$GDP15_SM[is.na(df_raw$GDP15_SM)] <- median(df_raw$GDP15_SM, na.rm = TRUE)

# Countries definition (all of them)
#countries <- rownames(df)
#countries[countries=="Brunei Darussalam"] = "Brunei"

# inclusion/exclusion matrix
include_mat <- matrix(0, nrow = 9, ncol = 6)
rownames(include_mat) <- c("ols","robust","pcr","ridge","lasso","en","rf","sv","xgb")
colnames(include_mat) <- mod_names
include_mat["en","lasso1"] <- 1
include_mat["en","rf1"] <- 1
include_mat["lasso","lasso1"] <- 1
include_mat["lasso","rf1"] <- 1
include_mat["ols","lasso1"] <- 1
include_mat["pcr","lasso1"] <- 1
include_mat["pcr","rf1"] <- 1
include_mat["pcr","uni"] <- 1
include_mat["ridge","lasso1"] <- 1
include_mat["ridge","rf1"] <- 1
include_mat["ridge","uni"] <- 1
include_mat["robust","lasso1"] <- 1

countries <- df_raw$Country[!is.na(df_raw$Country)]
countries <- countries[!countries %in% c("Palestina")]
rownames(df)[rownames(df)=="North Macedonia"] = "Macedonia"

output_df <- as.data.frame(matrix(0.0, nrow = length(countries), ncol = 13))
rownames(output_df) <- countries
colnames(output_df) <- c("country","R0","median_R0","A_SF","t_peak","GOF","tmin_T2MWET","tmin_T2M_MIN","tmin_windspeed","tmax_windspeed","tmin_OpenUV","tmin_CLRSKY_SFC_SW_DWN","tmin_ALLSKY_SFC_SW_DWN")
output_df$R0 <- original_R0
output_df$country <- countries

pred_mat = matrix(nrow=length(countries), ncol=365, dimnames=list(countries))

for (country in countries){
  if (country %in% c("Palestina")){
    next
  }
  ind <- which(df_raw$Country==country)
  mini_df <- df_raw[ind:(ind+364),4:ncol(df_raw)] # country, date, X3
  c0 <- 1
  
  # Accuracies for model selection (from x100 execution)
  fname_acc <- "mean_mat_100.csv"
  accur_df <- read.csv(fname_acc, row.names = 1)
  rownames(accur_df) <- names(model_list)
  
  # OpenUV name change
  colnames(mini_df)[colnames(mini_df)=="OpenUV"] <- "OpenUV_max"
  
  # Scale with same means and values
  scale_names <- colnames(mini_df)[colnames(mini_df) %in% colnames(df)]
  mini_df[,scale_names] <- as.data.frame(scale(mini_df[,scale_names], center = mns[scale_names], scale = sds[scale_names]))
  
  # Add missing columns - those non-weather
  for (col in colnames(df)){
    if (!(col %in% colnames(mini_df))){
      mini_df[[col]] <- df[country,col]
    }
  }
  mini_df <- mini_df[,colnames(df)]
  
  # Transform with same deskew
  if (do_transform) {
    mini_df <- apply_fun_skew(mini_df, result$transforms, "to")
  }
  
  # Replace missing values
  for (col in colnames(mini_df)) {
    #mdn <- median(mini_df[[col]], na.rm = TRUE)
    #mini_df[is.na(mini_df[[col]]), col] <- mdn
    #mini_df[[col]] <- (na.locf(mini_df[[col]],na.rm = FALSE) + rev(na.locf(rev(mini_df[[col]]),na.rm = FALSE)))/2
    mini_df[[col]] <- na.approx(mini_df[[col]], rule = 2)
    
  }
  
  # PCA on segments
  ######################
  cols_pca <- c("T2M","T2M_MAX","T2M_MIN","T10M","T10M_MAX","T10M_MIN","TS","temperature")
  test_pca_mat <- scale(as.matrix(mini_df[, cols_pca]), temp.pca$center, temp.pca$scale) %*% temp.pca$rotation
  mini_df$Tpc1 <- test_pca_mat[, 1]
  mini_df$Tpc2 <- test_pca_mat[, 2]
  
  # df <- df[,!colnames(df) %in% cols] # no need to remove
  mini_df$Tpc1 <- mini.pca$x[,1]
  mini_df$Tpc2 <- mini.pca$x[,2]
  
  # Dataframe of all prediciton for exporting
  export <- TRUE
  pred_df <- as.data.frame(matrix(0.0, nrow = 365, ncol = 0))
  
  form <- formula_list[["uni"]]
  lam <- hyp_df["uni", paste0("ridge","_lam")]
  cols <- attr(terms(form), "term.labels")
  pred <- predict(model_list[["ridge"]][["uni"]], as.matrix(mini_df[,cols]), s = lam)*sds$R0 + mns$R0
  pred_mat[country,] = pred
  
  # Fit sine wave
  med <- median(pred)
  days <- 1:365
  pred_vec <- as.numeric(pred)

  # Helper for NLS
  cosine_model <- function(par, days, pred_vec) {
    A_SF <- par[1]
    t_peak <- par[2]
    fitted <- med * (1 + A_SF * cos(2 * pi * (days - t_peak) / 365))
    sum((pred_vec - fitted)^2)
  }

  # Two initial conditions to avoid local minima
  best_result <- NULL
  best_rss <- Inf
  for (t_init in c(1, 183)) {
    tryCatch({
      nls_fit <- nls(
        pred_vec ~ med * (1 + A_SF * cos(2 * pi * (days - t_peak) / 365)),
        start = list(A_SF = 0.05, t_peak = t_init),
        algorithm = "port",
        lower = c(0, 1),
        upper = c(1, 365),
        control = nls.control(maxiter = 500)
      )
      rss <- sum(residuals(nls_fit)^2)
      if (rss < best_rss) {
        best_rss <- rss
        best_result <- nls_fit
      }
    }, error = function(e) {
      # NLS may fail to converge for some countries; skip this init
    })
  }

  if (!is.null(best_result)) {
    A_SF_est <- coef(best_result)[["A_SF"]]
    t_peak_est <- coef(best_result)[["t_peak"]]
    # GOF = 1 - RSS/TSS (as described in paper)
    TSS <- sum((pred_vec - med)^2)
    GOF <- 1 - best_rss / TSS
  } else {
    # Fallback: grid search if NLS fails
    A_SF_est <- NA
    t_peak_est <- NA
    GOF <- NA
  }

  output_df[country, "median_R0"] = med
  output_df[country, "A_SF"] = A_SF_est
  output_df[country, "t_peak"] = t_peak_est
  output_df[country, "GOF"] = GOF
  # Minimum parameters
  output_df[country,"tmin_T2MWET"] = which.min(mini_df$T2MWET)
  output_df[country,"tmin_T2M_MIN"] = which.min(mini_df$T2M_MIN)
  output_df[country,"tmin_windspeed"] = which.min(mini_df$WS2M)
  output_df[country,"tmax_windspeed"] = which.max(mini_df$WS2M)
  output_df[country,"tmin_OpenUV"] = which.min(mini_df$OpenUV_max)
  output_df[country,"tmin_CLRSKY_SFC_SW_DWN"] = which.min(mini_df$CLRSKY_SFC_SW_DWN)
  output_df[country,"tmin_ALLSKY_SFC_SW_DWN"] = which.min(mini_df$ALLSKY_SFC_SW_DWN)
  
  # Range over mean for parameters
  output_df[country,"A_T2MWET"] = diff(range(mini_df$T2MWET))/mean(mini_df$T2MWET)
  output_df[country,"A_T2M_MIN"] = diff(range(mini_df$T2M_MIN))/mean(mini_df$T2M_MIN)
  output_df[country,"A_windspeed"] = diff(range(mini_df$WS2M))/mean(mini_df$WS2M)
  output_df[country,"A_OpenUV"] = diff(range(mini_df$OpenUV_max))/mean(mini_df$OpenUV_max)
  output_df[country,"A_CLRSKY_SFC_SW_DWN"] = diff(range(mini_df$CLRSKY_SFC_SW_DWN))/mean(mini_df$CLRSKY_SFC_SW_DWN)
  output_df[country,"A_ALLSKY_SFC_SW_DWN"] = diff(range(mini_df$ALLSKY_SFC_SW_DWN))/mean(mini_df$ALLSKY_SFC_SW_DWN)
  
}

# Skip one as there is some weird character at the beginning
cow_df <- read.delim("Data/cow.txt", sep=";", comment.char = "#", fill=TRUE, quote = "", header = TRUE, skip = 1)
rownames(cow_df) <- trimws(cow_df$ISOen_name)
# Translate
rownames(cow_df)[rownames(cow_df)=="Czech Republic"] = "Czechia"
rownames(cow_df)[rownames(cow_df)=="Viet Nam"] = "Vietnam"
rownames(cow_df)[rownames(cow_df)=="Cote d'Ivoire"] = "Cote dIvoire"
output_df[["Lon"]] <- cow_df[rownames(output_df),"BGNc_longitude"]
output_df[["Lat"]] <- cow_df[rownames(output_df),"BGNc_latitude"]

if (export){
  write.table(output_df, paste0("Exports/sine_fits.csv"), row.names = FALSE, sep = ",")
  write.table(pred_mat, paste0("Exports/predicted_vals.csv"), row.names = TRUE, sep = ",")
}

# Print the coefficients for ridge
main_model = model_list[["ridge"]][["uni"]]
c_mat <- main_model$glmnet.fit$beta
c_vec <- c_mat[,which(main_model$lambda == main_model$lambda.min)]
c_vec[order(abs(c_vec))]

# Visualizations
countries_to_plot = c("Albania", "Venezuela", "Aruba")
for (cntr in countries_to_plot){
  fit = output_df[cntr, "median_R0"] + output_df[cntr, "A_SF"]*cos(2*pi*(1:365-output_df[cntr, "t_peak"])/365)
  plot(pred_mat[cntr,], ylab="R0", main=cntr)
  lines(fit, col="red", lwd=4)
  #legend()
}
