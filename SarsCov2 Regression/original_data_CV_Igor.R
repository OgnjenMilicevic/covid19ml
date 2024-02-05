library("MASS")
library("caret")
library("tidyverse")
library("pls")
library("glmnet")
set.seed (666)
vals <- 100
kf <- 10

#fname <- "SarsCov2_R0/Data/c-R0_NewCountriesV1.csv"
fname <- "SarsCov2_R0/Data/c-R0_NewCountriesReducedV1.csv"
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
df_all <- df

# StepAIC
#############################

# R0
model <- glm(R0 ~ ., data = df, family = gaussian) %>%
  stepAIC(trace = FALSE, direction="both")
# Summarize the final selected model
summary(model)

# Create ordinary model
form <- R0 ~ Share.of.adults.who.are.obese......OWID. + 
  CVD_canc_diab_CRD..2016. + T2M + BUCAP15 + GDP15_SM + Weight
lmodel <- lm(formula = form, data=df)
summary(lmodel)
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
print("Mean manual RMSEP 10CV for StepAIC model:")
print(mean(rmseps))

# Plot and investigate residuals
#plot(lmodel)

# Perform PCR
pcr_model_all <- pcr(R0 ~., data = df_all, scale = TRUE, validation = "CV")
summary(pcr_model_all)
print("Mean manual RMSEP 10CV for PCR on full dataset:")
print(get_pcr(df_all, 9))
pcr_model2 <- pcr(form, data = df, scale = TRUE, validation = "CV")
summary(pcr_model2)
print("Mean manual RMSEP 10CV for PCR on StepAIC:")
print(get_pcr(df[,c("R0",labels(terms(form)))], 5))
print(get_pcr(df[,c("R0",labels(terms(form)))], 6))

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
# stepAIC
y <- df$R0
x <- df[,labels(terms(form))]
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
# stepAIC
y <- df$R0
x <- df[,labels(terms(form))]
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
