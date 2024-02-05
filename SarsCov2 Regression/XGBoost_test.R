
for (i in seq(10, xgb_tune5$bestTune$nrounds, 10)){

  final_grid <- expand.grid(
    nrounds = i,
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
  e1 <- mse(predict(model.XGB.all, tr.df), tr.df$R0)
  e2 <- mse(predict(model.XGB.all, test.df), test.df$R0)
  print(c(e1,e2))
}