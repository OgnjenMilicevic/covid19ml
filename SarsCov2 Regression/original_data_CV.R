library("MASS")
library("caret")
library("tidyverse")
library("pls")
library("glmnet")
set.seed (666)
vals <- 100
kf <- 10

fname <- "SarsCov2_R0/Data/c-R0_NewCountriesV1.csv"
df <- read.csv(fname)
rownames(df) <- df$country

#################
## FUNCTIONS
#################
get_pcr <- function(df_in, nc){
  rmseps = vector(mode = "numeric", length = vals)
  for (i in seq(vals)){
    folds <- createFolds(seq(1:nrow(df)), k = kf)
    temp = vector(mode = "numeric", length = kf)
    for (j in seq(kf)){
      test <- df_in[folds[[j]],]
      train <- df_in[-folds[[j]],]
      mod_temp <- pcr(R0 ~., data = train, scale = TRUE)
      y_pred <- predict(mod_temp, test, ncomp=nc)
      res <- y_pred-test$R0
      temp[j] <- (sum(res^2)/nrow(test))^0.5
    }
    rmseps[i] <- mean(temp)
  }
  mean(rmseps)
}


# Missing vlaues
df <- df[,6:ncol(df)]
cs <- colSums(is.na(df))
print(cs[cs>0])
df <- df[,cs<100]
for (col in colnames(df)) {
  mdn <- median(df[[col]], na.rm = TRUE)
  df[is.na(df[[col]]), col] <- mdn
}

# Create columns
df[["dPol2017"]] <- df[["pollution.2.5..2017."]] - df[["pollution.2.5.2013.2017.avg"]]

# Drop columns
df <- df[,which(!colnames(df) %in% c("pollution.2.5.2013.2017.avg","pollution.2.5..2017."))]
df_all <- df

# StepAIC
#############################

# R0
model <- glm(R0 ~ ., data = df, family = gaussian) %>%
  stepAIC(trace = FALSE, direction="both")
# Summarize the final selected model
summary(model)

# Create ordinary model
form_all <- R0 ~ Median.age..CIA. + urban.population....2018. + 
  Share.of.adults.who.are.obese......OWID. + avg.BMI...OWID. + 
  PPP.per.capita + Smokers...2016 + T2M + T2M_MIN + T10M + 
  TS + RH2M + T2MDEW + PRECTOT + BUCAP15 + temperature + humidity + 
  no2 + so2 + Weight + dPol2017
lmodel <- lm(formula = form_all, data=df)
summary(lmodel)
rmseps = vector(mode = "numeric", length = vals)
for (i in seq(vals)){
  folds <- createFolds(seq(1:nrow(df)), k = kf)
  temp = vector(mode = "numeric", length = kf)
  for (j in seq(kf)){
    test <- df[folds[[j]],]
    train <- df[-folds[[j]],]
    mod_temp <- lm(formula = form_all, data=train)
    y_pred <- predict(mod_temp, test[,names(mod_temp$coefficients[2:length(mod_temp$coefficients)])])
    res <- y_pred-test$R0
    temp[j] <- (sum(res^2)/nrow(test))^0.5
  }
  rmseps[i] <- mean(temp)
}
print("Mean manual RMSEP 10CV for StepAIC model:")
print(mean(rmseps))

# Plot and investigate residuals
#plot(lmodel)

# Show contributions
#predict(lmodel, df["Portugal",names(lmodel$coefficients[2:length(lmodel$coefficients)])], type="terms")

# PCA on segments
######################
cols <- c("T2M","T2M_MAX","T2M_MIN","T10M","T10M_MAX","T10M_MIN","TS","temperature")
temp.pca <- prcomp(df[,cols], center = TRUE,scale. = TRUE)

df <- df[,!colnames(df) %in% cols]
df$Tpc1 <- temp.pca$x[,1]
df$Tpc2 <- temp.pca$x[,2]
model2 <- glm(R0 ~ ., data = df, family = gaussian) %>%
  stepAIC(trace = FALSE, direction="both")
# Summarize the final selected model
summary(model2)
form <- R0 ~ Share.of.adults.who.are.obese......OWID. + 
  avg.BMI...OWID. + RH2M + T2MDEW + o3 + no2 + so2 + Weight + 
  dPol2017 + Tpc1 + CVD_canc_diab_CRD..2016.
lmodel2 <- lm(formula = form, data = df)
summary(lmodel2)
rmseps = vector(mode = "numeric", length = vals)
for (i in seq(vals)){
  folds <- createFolds(seq(1:nrow(df)), k = kf)
  temp = vector(mode = "numeric", length = kf)
  for (j in seq(kf)){
    test <- df[folds[[j]],]
    train <- df[-folds[[j]],]
    mod_temp <- lm(formula = form, data=train)
    y_pred <- predict(mod_temp, test[,names(mod_temp$coefficients[2:length(mod_temp$coefficients)])])
    res <- y_pred-test$R0
    temp[j] <- (sum(res^2)/nrow(test))^0.5
  }
  rmseps[i] <- mean(temp)
}
print("Mean manual RMSEP 10CV for StepAIC model with reduced temperatures:")
print(mean(rmseps))

# Perform PCR
pcr_model_all <- pcr(R0 ~., data = df_all, scale = TRUE, validation = "CV")
summary(pcr_model_all)
print("Mean manual RMSEP 10CV for PCR on full dataset:")
print(get_pcr(df_all, 9))
pcr_model_temp <- pcr(R0 ~., data = df, scale = TRUE, validation = "CV")
summary(pcr_model_temp)
print("Mean manual RMSEP 10CV for PCR on full dataset with reduced temp:")
print(get_pcr(df, 8))
pcr_model2 <- pcr(form, data = df, scale = TRUE, validation = "CV")
summary(pcr_model2)
print("Mean manual RMSEP 10CV for PCR on StepAIC with reduced temp:")
print(get_pcr(df[,c("R0",labels(terms(form)))], 10))
print(get_pcr(df[,c("R0",labels(terms(form)))], 11))

# Ridge regression
print("Ridge--------------------------------------------------")
lambdas <- 10^seq(4, -5, by = -.1)
# All
y <- df_all$R0
x <- df_all[,!colnames(df) %in% c("R0")]
metric <- vector(mode="numeric", length=length(lambdas))
for (i in seq(vals)){
  cv.ridge.all <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=10)
  metric <- metric + cv.ridge.all$cvm
}
metric = metric/vals
print("Lambda and RMSEP (all variables):")
print(lambdas[which.min(metric)])
print(min(metric)^0.5)
# All no temp
y <- df$R0
x <- df[,!colnames(df) %in% c("R0")]
metric <- vector(mode="numeric", length=length(lambdas))
for (i in seq(vals)){
  cv.ridge <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=10)
  metric <- metric + cv.ridge$cvm
}
metric = metric/vals
print("Lambda and RMSEP (all variables reduced temp):")
print(lambdas[which.min(metric)])
print(min(metric)^0.5)
# stepAIC
y <- df$R0
x <- df[,c("Share.of.adults.who.are.obese......OWID.", "avg.BMI...OWID.", "RH2M", "T2MDEW", "o3", "no2", "so2", "Weight", "dPol2017", "Tpc1", "CVD_canc_diab_CRD..2016.")]
metric <- vector(mode="numeric", length=length(lambdas))
for (i in seq(vals)){
  cv.ridge.stepAIC <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=10)
  metric <- metric + cv.ridge.stepAIC$cvm
}
metric = metric/vals
print("Lambda and RMSEP (StepAIC reduced temp):")
print(lambdas[which.min(metric)])
print(min(metric)^0.5)

# Lasso regression
print("Lasso--------------------------------------------------")
lambdas <- 10^seq(4, -6, by = -.1)
# All
y <- df_all$R0
x <- df_all[,!colnames(df) %in% c("R0")]
metric <- vector(mode="numeric", length=length(lambdas))
for (i in seq(vals)){
  cv.lasso.all <- cv.glmnet(as.matrix(x), y, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=10)
  metric <- metric + cv.lasso.all$cvm
}
metric = metric/vals
print("Lambda and RMSEP (all variables):")
print(lambdas[which.min(metric)])
print(min(metric)^0.5)
# All no temp
y <- df$R0
x <- df[,!colnames(df) %in% c("R0")]
metric <- vector(mode="numeric", length=length(lambdas))
for (i in seq(vals)){
  cv.lasso <- cv.glmnet(as.matrix(x), y, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=10)
  metric <- metric + cv.lasso$cvm
}
metric = metric/vals
print("Lambda and RMSEP (all variables reduced temp):")
print(lambdas[which.min(metric)])
print(min(metric)^0.5)
# stepAIC
y <- df$R0
x <- df[,c("Share.of.adults.who.are.obese......OWID.", "avg.BMI...OWID.", "RH2M", "T2MDEW", "o3", "no2", "so2", "Weight", "dPol2017", "Tpc1", "CVD_canc_diab_CRD..2016.")]
metric <- vector(mode="numeric", length=length(lambdas))
for (i in seq(vals)){
  cv.lasso.stepAIC <- cv.glmnet(as.matrix(x), y, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=10)
  metric <- metric + cv.lasso.stepAIC$cvm
}
metric = metric/vals
print("Lambda and RMSEP (stepAIC with reduced temp):")
print(lambdas[which.min(metric)])
print(min(metric)^0.5)
r2_lasso <- cor(y,predict(cv.lasso.stepAIC, s=lambdas[which.min(metric)], newx=as.matrix(x)))^2
