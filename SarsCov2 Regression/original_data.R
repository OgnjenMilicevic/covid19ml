library("MASS")
library("caret")
library("tidyverse")
library("pls")
library("glmnet")
set.seed (666)

fname <- "SarsCov2_R0/Data/c-R0_NewCountriesV1.csv"
df <- read.csv(fname)
rownames(df) <- df$country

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

# Creat ordinary model
lmodel <- lm(formula = R0 ~ Median.age..CIA. + urban.population....2018. + 
               Share.of.adults.who.are.obese......OWID. + avg.BMI...OWID. + 
               PPP.per.capita + Smokers...2016 + T2M + T2M_MIN + T10M + 
               TS + RH2M + T2MDEW + PRECTOT + BUCAP15 + temperature + humidity + 
               no2 + so2 + Weight + dPol2017, data=df)
summary(lmodel)

# Plot and investigate residuals
#plot(lmodel)

# Show contributions
predict(lmodel, df["Portugal",names(lmodel$coefficients[2:length(lmodel$coefficients)])], type="terms")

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

# Perform PCR
pcr_model_all <- pcr(R0 ~., data = df_all, scale = TRUE, validation = "CV")
summary(pcr_model_all)
pcr_model_temp <- pcr(R0 ~., data = df, scale = TRUE, validation = "CV")
summary(pcr_model_temp)
pcr_model2 <- pcr(form, data = df, scale = TRUE, validation = "CV")
summary(pcr_model2)

# Ridge regression
# All
y <- df_all$R0
x <- df_all[,!colnames(df) %in% c("R0")]
lambdas <- 10^seq(4, -5, by = -.1)
cv.ridge.all <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=10)
print(cv.ridge.all)
# All no temp
y <- df$R0
x <- df[,!colnames(df) %in% c("R0")]
lambdas <- 10^seq(4, -5, by = -.1)
cv.ridge.temp <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=10)
print(cv.ridge.temp)
# stepAIC
y <- df$R0
x <- df[,c("Share.of.adults.who.are.obese......OWID.", "avg.BMI...OWID.", "RH2M", "T2MDEW", "o3", "no2", "so2", "Weight", "dPol2017", "Tpc1", "CVD_canc_diab_CRD..2016.")]
lambdas <- 10^seq(4, -5, by = -.1)
cv.ridge <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=10)
print(cv.ridge)

# Lasso regression
# All
y <- df_all$R0
x <- df_all[,!colnames(df) %in% c("R0")]
lambdas <- 10^seq(4, -5, by = -.1)
cv.lasso.all <- cv.glmnet(as.matrix(x), y, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=10)
print(cv.lasso.all)
# All no temp
y <- df$R0
x <- df[,!colnames(df) %in% c("R0")]
lambdas <- 10^seq(4, -5, by = -.1)
cv.lasso.temp <- cv.glmnet(as.matrix(x), y, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=10)
print(cv.lasso.temp)
# stepAIC
y <- df$R0
x <- df[,c("Share.of.adults.who.are.obese......OWID.", "avg.BMI...OWID.", "RH2M", "T2MDEW", "o3", "no2", "so2", "Weight", "dPol2017", "Tpc1", "CVD_canc_diab_CRD..2016.")]
lambdas <- 10^seq(4, -5, by = -.1)
cv.lasso <- cv.glmnet(as.matrix(x), y, alpha = 0.5, lambda = lambdas, type.measure="mse", nfolds=10)
print(cv.lasso)
r2_lasso <- cor(y,predict(cv.lasso, s=cv.lasso$lambda.min, newx=as.matrix(x)))^2
