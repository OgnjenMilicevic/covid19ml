library("MASS")
library("caret")
library("tidyverse")
library("pls")
library("glmnet")
library("countrycode")
library("e1071")
set.seed(777)

df_pred_list = list()

for (rep in seq(10)){
  print(paste0("Starting iteration: ", rep))

nfolds <- 5
p <- 0.8 # prop train
fname <- "final_df.csv"
df <- read.csv(fname, row.names = 1)
nr <- nrow(df)
kAIC <- log(nr)

# Create columns
df[["dPol2017"]] <- df[["pollution.2.5..2017."]] - df[["pollution.2.5.2013.2017.avg"]]
# Drop columns
df <- df[,which(!colnames(df) %in% c("pollution.2.5.2013.2017.avg",
                                     "pollution.2.5..2017.",
                                     "Share.of.adults.who.are.obese......OWID."))]
cs <- colSums(is.na(df))
print(cs[cs>0])
df <- df[,cs<100]
nc <- ncol(df)
  
# Split to training and testing

in_train <- createDataPartition(df$R0, p=0.8, list=FALSE)
test <- df[-in_train,]
df <- df[in_train,]

# Missing values
first_col <- 6 # careful here, might change
df <- df[,first_col:nc] 
test <- test[,first_col:nc]
for (col in colnames(df)) {
  mdn <- median(df[[col]], na.rm = TRUE)
  df[is.na(df[[col]]), col] <- mdn
  test[is.na(test[[col]]), col] <- mdn
}

# PCA on segments
######################
cols <- c("T2M","T2M_MAX","T2M_MIN","T10M","T10M_MAX","T10M_MIN","TS","temperature")
temp.pca <- prcomp(df[,cols], center = TRUE,scale. = TRUE)

# df <- df[,!colnames(df) %in% cols] # no need to remove
df$Tpc1 <- temp.pca$x[,1]
df$Tpc2 <- temp.pca$x[,2]

# Transform test the same way
test_mat <- scale(as.matrix(test[, cols]), temp.pca$center, temp.pca$scale) %*% temp.pca$rotation
# test_temp <- test[,!colnames(test) %in% cols]
test$Tpc1 <- test_mat[,1]
test$Tpc2 <- test_mat[,2]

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

# Models
###################

lm_list <- list()
for (form in formula_list){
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
for (form in formula_list){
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
for (form in formula_list){
  x <- df[,all.vars(form[[3]])]
  ridge_mod <- cv.glmnet(as.matrix(x), df$R0, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=nfolds)
  ridge_list <- c(ridge_list, list(ridge_mod))
}
names(ridge_list) <- mod_names
model_list <- c(model_list, "ridge" = list(ridge_list))


print("-------------------")
print("Lasso regression")
print("-------------------")

lasso_vars <- function(mod){
  ind <- which(mod$lambda==mod$lambda.min)
  vec <- mod$glmnet.fit$beta[,ind]
  vec[abs(vec)>1e-10]
}
# Parameters
lambdas <- 10^seq(4, -5, by = -.1)

lasso_list <- list()
for (form in formula_list){
  x <- df[,all.vars(form[[3]])]
  lasso_mod <- cv.glmnet(as.matrix(x), df$R0, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=nfolds)
  lasso_list <- c(lasso_list, list(lasso_mod))
  plot(lasso_mod)
  print(lasso_vars(lasso_mod))
}
names(lasso_list) <- mod_names
model_list <- c(model_list, "lasso" = list(lasso_list))


print("-------------------")
print("ElasticNet regression")
print("-------------------")
print_best <- function(mdl){
  ind <- rownames(mdl$bestTune)
  print(mdl$results[ind,])
}
# Parameters
trc <- trainControl("repeatedcv", number = nfolds, repeats = 10)

en_list <- list()
for (form in formula_list){
  en_mod <- train(
    form, data = df,
    method = "glmnet",
    trControl = trc,
    tuneLength = 100)
  en_list <- c(en_list, list(en_mod))
  print_best(en_mod)
}
names(en_list) <- mod_names
model_list <- c(model_list, "en" = list(en_list))


print("-------------------")
print("Random forest regression")
print("-------------------")

# Parameters
trc <- trainControl("cv", number = nfolds)

rf_list <- list()
for (form in formula_list){
  nfeat <- length(all.vars(form[[3]]))
  mtry_vals <- unique(c(as.integer(nfeat/3),as.integer(sqrt(nfeat)),min(5,nfeat)))
  tuneGrid <- expand.grid(mtry=mtry_vals,
                          min.node.size = seq(12),
                          splitrule=c("variance", "extratrees", "maxstat","beta"))
  rf_all <- train(
    form, data = df,
    method = "ranger",
    trControl = trc,
    importance="permutation", 
    tuneGrid = tuneGrid)
  rf_mod <- rf_all$finalModel
  rf_list <- c(rf_list, list(rf_mod))
  plot(sort(rf_mod$variable.importance), main=as.character(form))
}
names(rf_list) <- mod_names
model_list <- c(model_list, "rf" = list(rf_list))


print("-------------------")
print("Support vector regression")
print("-------------------")

# Parameters
trc <- tune.control(sampling = "cross", cross = nfolds)

sv_list <- list()
for (form in formula_list){
  sv_all <- tune(svm, 
                 form,  data = df,
                 ranges = list(epsilon = seq(0.01,0.9,0.02), cost = 2^(-3:9)),
                 tunecontrol = trc
  ) 
  sv_mod <- sv_all$best.model
  sv_list <- c(sv_list, list(sv_mod))
}
names(sv_list) <- mod_names
model_list <- c(model_list, "sv" = list(sv_list))


print("-------------------")
print("XGBoost regression")
print("-------------------")

# note to start nrounds from 200, as smaller learning rates result in errors so
# big with lower starting points that they'll mess the scales
nfolds <- 5
nrounds <- 300
# helper function for the plots
tuneplot <- function(x, probs = .90) {
  ggplot(x) +
    coord_cartesian(ylim = c(quantile(x$results$RMSE, probs = probs), min(x$results$RMSE))) +
    theme_bw()
}

xgb_list <- list()
for (form in formula_list){
  tune_control <- caret::trainControl(
    method = "repeatedcv", # cross-validation
    number = nfolds, # with n folds
    repeats = 10,
    #index = createFolds(tr_treated$Id_clean), # fix the folds
    verboseIter = FALSE, # no training log
    allowParallel = TRUE # FALSE for reproducible results 
  )
  train_control <- caret::trainControl(
    method = "none",
    verboseIter = FALSE, # no training log
    allowParallel = TRUE # FALSE for reproducible results 
  )
  
  tune_grid <- expand.grid(
    nrounds = seq(from = 20, to = nrounds, by = 10),
    eta = c(0.025, 0.05, 0.1, 0.3),
    max_depth = c(2, 3, 4, 5, 6),
    gamma = 0,
    colsample_bytree = 1,
    min_child_weight = 1,
    subsample = 1
  )
  
  xgb_tune <- caret::train(
    form, 
    data = df,
    trControl = tune_control,
    tuneGrid = tune_grid,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to supress warnings
  )
  
  tuneplot(xgb_tune)
  xgb_tune$bestTune
  # nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
  # 104      80         2 0.05     0                1                1         1
  
  tune_grid2 <- expand.grid(
    nrounds = seq(from = 20, to = nrounds, by = 10),
    eta = xgb_tune$bestTune$eta,
    max_depth = ifelse(xgb_tune$bestTune$max_depth == 2,
                       c(xgb_tune$bestTune$max_depth:4),
                       xgb_tune$bestTune$max_depth - 1:xgb_tune$bestTune$max_depth + 1),
    gamma = 0,
    colsample_bytree = 1,
    min_child_weight = c(1, 2, 3),
    subsample = 1
  )
  
  xgb_tune2 <- caret::train(
    form, 
    data = df,
    trControl = tune_control,
    tuneGrid = tune_grid2,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to suppress warnings
  )
  tuneplot(xgb_tune2)
  xgb_tune2$bestTune
  
  tune_grid3 <- expand.grid(
    nrounds = seq(from = 10, to = nrounds, by = 10),
    eta = xgb_tune$bestTune$eta,
    max_depth = xgb_tune2$bestTune$max_depth,
    gamma = 0,
    colsample_bytree = c(0.4, 0.6, 0.8, 1.0),
    min_child_weight = xgb_tune2$bestTune$min_child_weight,
    subsample = c(0.5, 0.75, 1.0)
  )
  
  xgb_tune3 <- caret::train(
    form, 
    data = df,
    trControl = tune_control,
    tuneGrid = tune_grid3,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to suppress warnings
  )
  
  tuneplot(xgb_tune3, probs = .95)
  xgb_tune3$bestTune
  
  # Tune Gamma
  tune_grid4 <- expand.grid(
    nrounds = seq(from = 10, to = nrounds, by = 10),
    eta = xgb_tune$bestTune$eta,
    max_depth = xgb_tune2$bestTune$max_depth,
    gamma = c(0, 0.05, 0.1, 0.5, 0.7, 0.9, 1.0),
    colsample_bytree = xgb_tune3$bestTune$colsample_bytree,
    min_child_weight = xgb_tune2$bestTune$min_child_weight,
    subsample = xgb_tune3$bestTune$subsample
  )
  
  xgb_tune4 <- caret::train(
  form, 
    data = df,
    trControl = tune_control,
    tuneGrid = tune_grid4,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to suppress warnings
  )
  
  tuneplot(xgb_tune4)
  xgb_tune4$bestTune
  
  # Now, we have tuned the hyperparameters and can start reducing the learning rate to get to the final model:
  tune_grid5 <- expand.grid(
    nrounds = seq(from = 100, to = 1500, by = 50),
    eta = c(0.005, 0.01, 0.015, 0.025, 0.05),
    max_depth = xgb_tune2$bestTune$max_depth,
    gamma = xgb_tune4$bestTune$gamma,
    colsample_bytree = xgb_tune3$bestTune$colsample_bytree,
    min_child_weight = xgb_tune2$bestTune$min_child_weight,
    subsample = xgb_tune3$bestTune$subsample
  )
  #nrounds = seq(from = 10, to = 200, by = 10),
  #eta = c(0.1, 0.15, 0.25, 0.3, 0.4),
  xgb_tune5 <- caret::train(
    form, 
    data = df,
    trControl = tune_control,
    tuneGrid = tune_grid5,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to suppress warnings
  )
  
  tuneplot(xgb_tune5)
  xgb_tune5$bestTune
  
  final_grid <- expand.grid(
    nrounds = xgb_tune5$bestTune$nrounds,
    eta = xgb_tune5$bestTune$eta,
    max_depth = xgb_tune5$bestTune$max_depth,
    gamma = xgb_tune5$bestTune$gamma,
    colsample_bytree = xgb_tune5$bestTune$colsample_bytree,
    min_child_weight = xgb_tune5$bestTune$min_child_weight,
    subsample = xgb_tune5$bestTune$subsample
  )
  xgb_mod <- caret::train(
    form, 
    data = df,
    trControl = train_control,
    tuneGrid = final_grid,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to suppress warnings
  )
  xgb_list <- c(xgb_list, list(xgb_mod))
}
names(xgb_list) <- mod_names
model_list <- c(model_list, "xgb" = list(xgb_list))


print("Testing all models...")
# Testing all the models
#############################
mse <- function(v1,v2){
  sum((v1-v2)**2)/length(v1)
}

# All variables
set.seed(185)
rnms <- c("OLS Regression",
          "Robust Regression",
          "PC Regression",
          "Ridge Regression",
          "Lasso Regression",
          "ElasticNet Regression",
          "Random Forest Regression",
          "Support Vector Regression",
          "XGBoost Regression"
          )
df_pred_total <- data.frame(row.names = rnms)
for (name in mod_names) {
  df_pred <- data.frame(train=numeric(), test=numeric())
  form <- formula_list[[name]]
  
  e1 <- mse(predict(model_list[["ols"]][[name]], df), df$R0)
  e2 <- mse(predict(model_list[["ols"]][[name]], test), test$R0)
  row <- data.frame(train=e1, test=e2, row.names = "OLS Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model_list[["robust"]][[name]], df), df$R0)
  e2 <- mse(predict(model_list[["robust"]][[name]], test), test$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Robust Regression")
  df_pred <- rbind(df_pred, row)
  
  mod <- model_list[["pcr"]][[name]]
  par <- as.integer(which.min(MSEP(mod)$val["CV","R0",])) - 1
  e1 <- mse(predict(mod, df, ncomp = par), df$R0)
  e2 <- mse(predict(mod, test, ncomp = par), test$R0)
  row <- data.frame(train=e1, test=e2, row.names = "PC Regression")
  df_pred <- rbind(df_pred, row)
  
  mod <- model_list[["ridge"]][[name]]
  lam <- mod$lambda.min
  cols <- attr(terms(form), "term.labels")
  e1 <- mse(predict(mod, as.matrix(df[,cols]), s = lam), df$R0)
  e2 <- mse(predict(mod, as.matrix(test[,cols]), s = lam), test$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Ridge Regression")
  df_pred <- rbind(df_pred, row)
  
  mod <- model_list[["lasso"]][[name]]
  lam <- mod$lambda.min
  cols <- attr(terms(form), "term.labels")
  e1 <- mse(predict(mod, as.matrix(df[,cols]), s = lam), df$R0)
  e2 <- mse(predict(mod, as.matrix(test[,cols]), s = lam), test$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Lasso Regression")
  df_pred <- rbind(df_pred, row)
  
  mod <- model_list[["en"]][[name]]
  lam <- mod$lambda.min
  cols <- attr(terms(form), "term.labels")
  e1 <- mse(predict(mod, as.matrix(df[,cols]), s = lam), df$R0)
  e2 <- mse(predict(mod, as.matrix(test[,cols]), s = lam), test$R0)
  row <- data.frame(train=e1, test=e2, row.names = "ElasticNet Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model_list[["rf"]][[name]], df)$predictions, df$R0)
  e2 <- mse(predict(model_list[["rf"]][[name]], test)$predictions, test$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Random Forest Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model_list[["sv"]][[name]], df), df$R0)
  e2 <- mse(predict(model_list[["sv"]][[name]], test), test$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Support Vector Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model_list[["xgb"]][[name]], df), df$R0)
  e2 <- mse(predict(model_list[["xgb"]][[name]], test), test$R0)
  row <- data.frame(train=e1, test=e2, row.names = "XGBoost Regression")
  df_pred <- rbind(df_pred, row)
  
  colnames(df_pred) <- c(paste0(name,"_train"), paste0(name,"_test"))
  df_pred_total <- cbind(df_pred_total, df_pred)
}

df_pred_list[[rep]] <- df_pred_total
}

mean_mat <- aaply(laply(df_pred_list, as.matrix), c(2, 3), mean)
sd_mat <- aaply(laply(df_pred_list, as.matrix), c(2, 3), sd)

# Write results to files
