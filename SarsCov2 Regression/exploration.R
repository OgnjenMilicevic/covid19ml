library("MASS")
library("caret")
library("tidyverse")
library("pls")
library("glmnet")
library("countrycode")
library("e1071")

set.seed(777)
df_all_list = list()
df_temp_list = list()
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
  
  df_all <- df
  
  # PCA on segments
  ######################
  cols <- c("T2M","T2M_MAX","T2M_MIN","T10M","T10M_MAX","T10M_MIN","TS","temperature")
  temp.pca <- prcomp(df[,cols], center = TRUE,scale. = TRUE)
  
  df <- df[,!colnames(df) %in% cols]
  df$Tpc1 <- temp.pca$x[,1]
  df$Tpc2 <- temp.pca$x[,2]
  
  # Transform test the same way
  test_mat <- scale(as.matrix(test[, cols]), temp.pca$center, temp.pca$scale) %*% temp.pca$rotation
  test_temp <- test[,!colnames(test) %in% cols]
  test_temp$Tpc1 <- test_mat[,1]
  test_temp$Tpc2 <- test_mat[,2]
  
  # Set seed for analyses
  set.seed (666)
  
  # StepAIC
  #############################
  
  # R0
  #orig_form <- 
  model <- glm(R0 ~ 1, data = df_all, family = gaussian) %>%
    stepAIC(scope=formula(lm(R0~., data = df_all)), trace = FALSE, direction="both", k = kAIC)
  # Summarize the final selected model
  summary(model)
  
  # Create ordinary model
  lmodel <- lm(formula = model$formula, data=df_all)
  summary(lmodel)
  
  # Plot and investigate residuals
  plot(lmodel)
  
  # Show contributions
  #predict(lmodel, df["Portugal",names(lmodel$coefficients[2:length(lmodel$coefficients)])], type="terms")
  
  model2 <- glm(R0~1, data = df, family = gaussian) %>%
    stepAIC(scope=formula(lm(R0~., data = df)), trace = FALSE, direction="both", k=kAIC)
  # Summarize the final selected model
  summary(model2)
  form2 <- model2$formula
  lmodel2 <- lm(formula = form2, data = df)
  summary(lmodel2)
  
  print("-------------------")
  print("Robust regression")
  print("-------------------")
  
  #model.robust.all <- rlm(R0~., data = df_all, maxit=10000)
  #summary(model.robust.all)
  #model.robust.temp <- rlm(R0~., data = df, maxit=10000)
  #summary(model.robust.temp)
  model.robust.saic <- rlm(form2, data = df, maxit=10000)
  summary(model.robust.saic)
  print("Underweighted obsevations (sAIC model):")
  print(rownames(df)[model.robust.saic$w < 0.8])
  
  print("-------------------")
  print("Principal component regression")
  print("-------------------")
  pcr_model_all <- pcr(R0 ~., data = df_all, scale = TRUE, validation = "CV")
  summary(pcr_model_all)
  pcr_model_temp <- pcr(R0 ~., data = df, scale = TRUE, validation = "CV")
  summary(pcr_model_temp)
  pcr_model_saic <- pcr(form2, data = df, scale = TRUE, validation = "CV")
  summary(pcr_model_saic)
  
  
  # Ridge regression
  print("-------------------")
  print("Ridge regression")
  print("-------------------")
  # All
  y <- df_all$R0
  x <- df_all[,!colnames(df_all) %in% c("R0")]
  lambdas <- 10^seq(4, -5, by = -.1)
  cv.ridge.all <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=nfolds)
  print(cv.ridge.all)
  # All no temp
  y <- df$R0
  x <- df[,!colnames(df) %in% c("R0")]
  lambdas <- 10^seq(4, -5, by = -.1)
  cv.ridge.temp <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=nfolds)
  print(cv.ridge.temp)
  # stepAIC new
  y <- df$R0
  x <- df[,all.vars(form2[[3]])]
  lambdas <- 10^seq(4, -5, by = -.1)
  cv.ridge.saic <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=nfolds)
  print(cv.ridge.saic)
  
  # Lasso regression
  print("-------------------")
  print("Lasso regression")
  print("-------------------")
  lasso_vars <- function(mod){
    ind <- which(mod$lambda==mod$lambda.min)
    vec <- mod$glmnet.fit$beta[,ind]
    vec[abs(vec)>1e-10]
  }
  # All
  y <- df_all$R0
  x <- df_all[,!colnames(df_all) %in% c("R0")]
  lambdas <- 10^seq(4, -5, by = -.1)
  cv.lasso.all <- cv.glmnet(as.matrix(x), y, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=nfolds)
  print(cv.lasso.all)
  plot(cv.lasso.all, main="Lasso-All")
  print("All variables:")
  print(lasso_vars(cv.lasso.all))
  # All no temp
  y <- df$R0
  x <- df[,!colnames(df) %in% c("R0")]
  lambdas <- 10^seq(4, -5, by = -.1)
  cv.lasso.temp <- cv.glmnet(as.matrix(x), y, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=nfolds)
  print(cv.lasso.temp)
  plot(cv.lasso.temp, main="Lasso-Temp")
  print("No temp variables:")
  print(lasso_vars(cv.lasso.temp))
  # stepAIC
  y <- df$R0
  x <- df[,all.vars(form2[[3]])]
  lambdas <- 10^seq(4, -5, by = -.1)
  cv.lasso.saic <- cv.glmnet(as.matrix(x), y, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=nfolds)
  print(cv.lasso.saic)
  plot(cv.lasso.saic, main="Lasso-sAIC")
  print("stepAIC variables:")
  print(lasso_vars(cv.lasso.saic))
  #r2_lasso <- cor(y,predict(cv.lasso, s=cv.lasso$lambda.min, newx=as.matrix(x)))^2
  
  # ElasticNet regression
  print("-------------------")
  print("ElasticNet regression")
  print("-------------------")
  print_best <- function(mdl){
    ind <- rownames(mdl$bestTune)
    print(mdl$results[ind,])
  }
  trc <- trainControl("repeatedcv", number = nfolds, repeats = 10)
  # All
  model.EN.all <- train(
    R0 ~., data = df_all, method = "glmnet",
    trControl = trc,
    tuneLength = 100)
  print_best(model.EN.all)
  # All no temp
  model.EN.temp <- train(
    R0 ~., data = df, method = "glmnet",
    trControl = trc,
    tuneLength = 100)
  print_best(model.EN.temp)
  # All no temp
  model.EN.saic <- train(
    form2, data = df, method = "glmnet",
    trControl = trc,
    tuneLength = 100)
  print_best(model.EN.saic)
  
  print("-------------------")
  print("Random forest regression")
  print("-------------------")
  trc <- trainControl("repeatedcv", number = nfolds, repeats = 10)
  tuneGrid <- expand.grid(mtry=c(nc/3,sqrt(nc),5),
                        min.node.size = seq(12),
                        splitrule=c("variance", "extratrees", "maxstat","beta"))
  # All
  rfregFit <- train(R0~., 
                    data = df_all, 
                    method = "ranger",
                    trControl=trc,
                    # calculate importance
                    importance="permutation", 
                    tuneGrid = tuneGrid
  )
  model.RF.all <- rfregFit$finalModel
  plot(sort(model.RF.all$variable.importance), main="RF-All")
  print(names(sort(model.RF.all$variable.importance,decreasing = TRUE))[1:13])
  # All without temp
  rfregFit <- train(R0~., 
                    data = df, 
                    method = "ranger",
                    trControl=trc,
                    # calculate importance
                    importance="permutation", 
                    tuneGrid = tuneGrid
  )
  model.RF.temp <- rfregFit$finalModel
  plot(sort(model.RF.temp$variable.importance), main="RF-Temp")
  print(names(sort(model.RF.temp$variable.importance,decreasing = TRUE))[1:11])
  # StepAIC
  # retune number of mtry
  nfeat <- length(attr(terms(form2), "term.labels"))
  mtry_vals <- unique(c(as.integer(nfeat/3),as.integer(sqrt(nfeat)),5))
  tuneGrid <- expand.grid(mtry=mtry_vals,
                          min.node.size = seq(12),
                          splitrule=c("variance", "extratrees", "maxstat","beta"))
  rfregFit <- train(form2, 
                    data = df, 
                    method = "ranger",
                    trControl=trc,
                    # calculate importance
                    importance="permutation", 
                    tuneGrid = tuneGrid
  )
  model.RF.saic <- rfregFit$finalModel
  plot(sort(model.RF.saic$variable.importance), main="RF-sAIC")
  print(names(sort(model.RF.saic$variable.importance,decreasing = TRUE))[1:7])
  print("-------------------")
  print("Support vector regression")
  print("-------------------")
  trc <- tune.control(sampling = "cross", cross = nfolds)
  # All
  tuneResult <- tune(svm, R0 ~ .,  data = df_all,
                     ranges = list(epsilon = seq(0.2,1.5,0.1), cost = 2^(-3:9)),
                     tunecontrol = trc
  ) 
  plot(tuneResult)
  model.SV.all <- tuneResult$best.model
  # All no temp
  tuneResult <- tune(svm, R0 ~ .,  data = df,
                     ranges = list(epsilon = seq(0.2,0.6,0.02), cost = 2^(-3:9)),
                                   tunecontrol = trc
  ) 
  plot(tuneResult)
  model.SV.temp <- tuneResult$best.model
  # StepAIC
  tuneResult <- tune(svm, form2,  data = df,
                     ranges = list(epsilon = seq(0.01,0.6,0.02), cost = 2^(-3:9)),
                                   tunecontrol = trc
  ) 
  plot(tuneResult)
  model.SV.saic <- tuneResult$best.model
  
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
    R0~., 
    data = df_all,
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
    R0~., 
    data = df_all,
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
    R0~., 
    data = df_all,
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
    R0~., 
    data = df_all,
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
    R0~., 
    data = df_all,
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
  model.XGB.all <- caret::train(
    R0~., 
    data = df_all,
    trControl = train_control,
    tuneGrid = final_grid,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to suppress warnings
  )
  
  # Temp removed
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
    R0~., 
    data = df,
    trControl = tune_control,
    tuneGrid = tune_grid,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to supress warnings
  )
  
  tuneplot(xgb_tune)
  xgb_tune$bestTune
  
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
    R0~., 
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
    R0~., 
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
    R0~., 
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
    R0~., 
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
  model.XGB.temp <- caret::train(
    R0~., 
    data = df,
    trControl = train_control,
    tuneGrid = final_grid,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to suppress warnings
  )
  
  # StepAIC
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
    form2, 
    data = df,
    trControl = tune_control,
    tuneGrid = tune_grid,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to suppress warnings
  )
  
  tuneplot(xgb_tune)
  xgb_tune$bestTune
  
  tune_grid2 <- expand.grid(
    nrounds = seq(from = 20, to = nrounds, by = 10),
    eta = xgb_tune$bestTune$eta,
    max_depth = ifelse(xgb_tune$bestTune$max_depth == 2,
                       c(xgb_tune$bestTune$max_depth:4),
                       (xgb_tune$bestTune$max_depth - 1):(xgb_tune$bestTune$max_depth + 1)),
    gamma = 0,
    colsample_bytree = 1,
    min_child_weight = c(1, 2, 3),
    subsample = 1
  )
  
  xgb_tune2 <- caret::train(
    form2, 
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
    form2, 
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
    form2, 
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
    form2, 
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
  model.XGB.saic <- caret::train(
    form2, 
    data = df,
    trControl = train_control,
    tuneGrid = final_grid,
    method = "xgbTree",
    verbose = TRUE,
    objective ='reg:squarederror' # added to suppress warnings
  )
  
  print("Testing all models...")
  # Testing all the models
  #############################
  mse <- function(v1,v2){
    sum((v1-v2)**2)/length(v1)
  }
  
  # All variables
  set.seed(185)
  df_pred <- data.frame(train=numeric(), test=numeric())
  tr.df <- df_all
  test.df <- test
  e1 <- mse(predict(lm(R0 ~ ., data = df_all), tr.df), tr.df$R0)
  e2 <- mse(predict(lm(R0 ~ ., data = df_all), test.df), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "OLS Regression")
  df_pred <- rbind(df_pred, row)
  
  row <- data.frame(train=NA, test=NA, row.names = "Robust Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(pcr_model_all, tr.df, ncomp = 7), tr.df$R0)
  e2 <- mse(predict(pcr_model_all, test.df, ncomp = 7), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "PC Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(cv.ridge.all, as.matrix(tr.df[,-1]), s = cv.ridge.all$lambda.min), tr.df$R0)
  e2 <- mse(predict(cv.ridge.all, as.matrix(test.df[,-1]), s = cv.ridge.all$lambda.min), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Ridge Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(cv.lasso.all, as.matrix(tr.df[,-1]), s = cv.lasso.all$lambda.min), tr.df$R0)
  e2 <- mse(predict(cv.lasso.all, as.matrix(test.df[,-1]), s = cv.lasso.all$lambda.min), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Lasso Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model.EN.all, as.matrix(tr.df[,-1]), s = model.EN.all$lambda.min), tr.df$R0)
  e2 <- mse(predict(model.EN.all, as.matrix(test.df[,-1]), s = model.EN.all$lambda.min), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "ElasticNet Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model.RF.all, tr.df)$predictions, tr.df$R0)
  e2 <- mse(predict(model.RF.all, test.df)$predictions, test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Random Forest Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model.SV.all, tr.df), tr.df$R0)
  e2 <- mse(predict(model.SV.all, test.df), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Support Vector Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model.XGB.all, tr.df), tr.df$R0)
  e2 <- mse(predict(model.XGB.all, test.df), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "XGBoost Regression")
  df_pred <- rbind(df_pred, row)
  
  df_pred_all <- df_pred
  
  
  # All variables with PCR Temp
  set.seed(185)
  df_pred <- data.frame(train=numeric(), test=numeric())
  tr.df <- df
  test.df <- test_temp
  e1 <- mse(predict(lm(R0 ~ ., data = tr.df), tr.df), tr.df$R0)
  e2 <- mse(predict(lm(R0 ~ ., data = tr.df), test.df), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "OLS Regression")
  df_pred <- rbind(df_pred, row)
  
  row <- data.frame(train=NA, test=NA, row.names = "Robust Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(pcr_model_temp, tr.df, ncomp = 7), tr.df$R0)
  e2 <- mse(predict(pcr_model_temp, test.df, ncomp = 7), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "PC Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(cv.ridge.temp, as.matrix(tr.df[,-1]), s = cv.ridge.temp$lambda.min), tr.df$R0)
  e2 <- mse(predict(cv.ridge.temp, as.matrix(test.df[,-1]), s = cv.ridge.temp$lambda.min), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Ridge Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(cv.lasso.temp, as.matrix(tr.df[,-1]), s = cv.lasso.temp$lambda.min), tr.df$R0)
  e2 <- mse(predict(cv.lasso.temp, as.matrix(test.df[,-1]), s = cv.lasso.temp$lambda.min), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Lasso Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model.EN.temp, as.matrix(tr.df[,-1]), s = model.EN.temp$lambda.min), tr.df$R0)
  e2 <- mse(predict(model.EN.temp, as.matrix(test.df[,-1]), s = model.EN.temp$lambda.min), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "ElasticNet Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model.RF.temp, tr.df)$predictions, tr.df$R0)
  e2 <- mse(predict(model.RF.temp, test.df)$predictions, test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Random Forest Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model.SV.temp, tr.df), tr.df$R0)
  e2 <- mse(predict(model.SV.temp, test.df), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "Support Vector Regression")
  df_pred <- rbind(df_pred, row)
  
  e1 <- mse(predict(model.XGB.temp, tr.df), tr.df$R0)
  e2 <- mse(predict(model.XGB.temp, test.df), test.df$R0)
  row <- data.frame(train=e1, test=e2, row.names = "XGBoost Regression")
  df_pred <- rbind(df_pred, row)
  
  df_pred_temp <- df_pred
  
  df_all_list[[rep]] = df_pred_all
  df_temp_list[[rep]] = df_pred_temp
}
