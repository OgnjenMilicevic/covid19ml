library("MASS")
library("caret")
library("tidyverse")
library("pls")
library("glmnet")
library("countrycode")
set.seed (666)

fname <- "./Data/c-R0_NewCountriesV1.csv"
fname2 <- "./WHO/out_WHO.csv"
df1 <- read.csv(fname)
df2 <- read.csv(fname2)
df2 <- df2[,2:ncol(df2)]
df2$Country <- as.character(df2$Country)
df2$Country[df2$Country=="Bolivia (Plurinational State of)"] <- "Bolivia"
df2$Country[df2$Country=="Cabo Verde"] <- "Cape Verde"
df2$Country[df2$Country=="Côte d'Ivoire"] <- "Cote dIvoire"
df2$Country[df2$Country=="Iran (Islamic Republic of)"] <- "Iran"
df2$Country[df2$Country=="Republic of Moldova"] <- "Moldova"
df2$Country[df2$Country=="Republic of North Macedonia"] <- "North Macedonia"
df2$Country[df2$Country=="Russian Federation"] <- "Russia"
df2$Country[df2$Country=="United Kingdom of Great Britain and Northern Ireland"] <- "United Kingdom"
df2$Country[df2$Country=="Venezuela (Bolivarian Republic of)"] <- "Venezuela"
df2$Country[df2$Country=="Viet Nam"] <- "Vietnam"
df <- merge(df1, df2, by.x="country", by.y="Country", all.x=TRUE)

# Population
fname <- "./WORLDBANK/API_SP.POP.TOTL_DS2_en_csv_v2_1345178.csv"
df_pop <- read.csv(fname, skip = 4)[,c("Country.Name","X2015")]
colnames(df_pop) <- c("Country.Name","Population_2015")
df_pop$Country.Name <- sub("Bahamas, The", "Bahamas", df_pop$Country.Name)
df_pop$Country.Name <- sub("Cabo Verde", "Cape Verde", df_pop$Country.Name)
df_pop$Country.Name <- sub("Egypt, Arab Rep.", "Egypt", df_pop$Country.Name)
df_pop$Country.Name <- sub("Cote d'Ivoire", "Cote dIvoire", df_pop$Country.Name)
df_pop$Country.Name <- sub("Czech Republic", "Czechia", df_pop$Country.Name)
df_pop$Country.Name <- sub("Iran, Islamic Rep.", "Iran", df_pop$Country.Name)
df_pop$Country.Name <- sub("Kyrgyz Republic", "Kyrgyzstan", df_pop$Country.Name)
df_pop$Country.Name <- sub("Venezuela, RB", "Venezuela", df_pop$Country.Name)
df_pop$Country.Name <- sub("Russian Federation", "Russia", df_pop$Country.Name)
#df$country[!(df$country %in% df_pop$Country.Name)]
df <- merge(df, df_pop, by.x="country", by.y="Country.Name", all.x=TRUE)

#EDGAR
edgar_col <- function(df, specie) {
  fname <- sprintf("./EDGAR/v50_%s_1970_2015.xls", specie)
  df3 <- readxl::read_xls(fname, sheet = 3, skip = 9)[,c("Name","2015")]
  cname <- sprintf("total_%s_2015",specie)
  colnames(df3) <- c("Name",cname)
  df3[[cname]] <- as.numeric(df3[[cname]])
  df3$Name <- sub("Cote d'Ivoire", "Cote dIvoire", df3$Name)
  df3$Name <- sub("Czech Republic", "Czechia", df3$Name)
  df3$Name <- sub("Moldova, Republic of", "Moldova", df3$Name)
  df3$Name <- sub("Iran, Islamic Republic of", "Iran", df3$Name)
  df3$Name <- sub("Serbia and Montenegro", "Serbia", df3$Name)
  df3$Name <- sub("Macedonia, the former Yugoslav Republic of", "North Macedonia", df3$Name)
  df3$Name <- sub("Russian Federation", "Russia", df3$Name)
  df3$Name <- sub("Viet Nam", "Vietnam", df3$Name)
  #df$country[!(df$country %in% df3$Name)]
  # missing Andorra     Isle of Man Monaco      Montenegro
  df <- merge(df, df3, by.x="country", by.y="Name", all.x=TRUE)
  df[[sprintf("%s_pc", specie)]] <- df[[cname]]/df$Population_2015
  df
}
for (spc in c("NOx","BC","CO","NH3","NMVOC","OC","PM10","SO2","PM2.5")) {
  df <- edgar_col(df, spc)
}


# IQair data
fname <- "./IQAIR/PM2.5_2019_Countries.csv"
dfi <- read.csv(fname, na.strings = "")[,c("country","PM2.5_2019")]
df <- merge(df, dfi, by.x="country", by.y="country", all.x=TRUE)

# FB data
fname <- "./FB/centralities.tsv"
df_fb <- read.csv(fname, na.strings = "")
df_fb$X <- countrycode(df_fb$X, origin = 'iso2c', destination = 'country.name')
df_fb <- df_fb[complete.cases(df_fb),]
df_fb$X <- sub("Bosnia & Herzegovina", "Bosnia and Herzegovina", df_fb$X)
df_fb$X <- sub("Brunei", "Brunei Darussalam", df_fb$X)
df_fb$X <- sub("Côte d’Ivoire", "Cote dIvoire", df_fb$X)
df_fb$X <- sub("Trinidad & Tobago", "Trinidad and Tobago", df_fb$X)
df <- merge(df, df_fb, by.x="country", by.y="X", all.x=TRUE)


rownames(df) <- df$country
write.csv(df, "final_df.csv")

# Missing vlaues
df <- df[,6:ncol(df)] # careful here, might change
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
orig_form <- 
model <- glm(R0 ~ ., data = df, family = gaussian) %>%
  stepAIC(trace = FALSE, direction="both", k = log(nrow(df)))
# Summarize the final selected model
summary(model)

# Creat ordinary model
lmodel <- lm(formula = model$formula, data=df)
summary(lmodel)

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
model2 <- glm(R0~., data = df, family = gaussian) %>%
  stepAIC(trace = FALSE, direction="both", k=log(nrow(df)))
# Summarize the final selected model
summary(model2)
form2 <- model2$formula
lmodel2 <- lm(formula = form2, data = df)
summary(lmodel2)

# Perform PCR
pcr_model_all <- pcr(R0 ~., data = df_all, scale = TRUE, validation = "CV")
summary(pcr_model_all)
pcr_model_temp <- pcr(R0 ~., data = df, scale = TRUE, validation = "CV")
summary(pcr_model_temp)
pcr_model2 <- pcr(form2, data = df, scale = TRUE, validation = "CV")
summary(pcr_model2)

# Ridge regression
print("-------------------")
print("Ridge regression")
print("-------------------")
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
# stepAIC old
y <- df$R0
x <- df[,c("Share.of.adults.who.are.obese......OWID.", "avg.BMI...OWID.", "RH2M", "T2MDEW", "o3", "no2", "so2", "Weight", "dPol2017", "Tpc1", "CVD_canc_diab_CRD..2016.")]
lambdas <- 10^seq(4, -5, by = -.1)
cv.ridge.old <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=10)
print(cv.ridge.old)
# stepAIC new
y <- df$R0
x <- df[,all.vars(form2[[3]])]
lambdas <- 10^seq(4, -5, by = -.1)
cv.ridge <- cv.glmnet(as.matrix(x), y, alpha = 0, lambda = lambdas, type.measure="mse", nfolds=10)
print(cv.ridge)

# Lasso regression
print("-------------------")
print("Lasso regression")
print("-------------------")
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
# stepAIC old
y <- df$R0
x <- df[,c("Share.of.adults.who.are.obese......OWID.", "avg.BMI...OWID.", "RH2M", "T2MDEW", "o3", "no2", "so2", "Weight", "dPol2017", "Tpc1", "CVD_canc_diab_CRD..2016.")]
lambdas <- 10^seq(4, -5, by = -.1)
cv.lasso.old <- cv.glmnet(as.matrix(x), y, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=10)
print(cv.lasso.old)
# stepAIC new
y <- df$R0
x <- df[,all.vars(form2[[3]])]
lambdas <- 10^seq(4, -5, by = -.1)
cv.lasso <- cv.glmnet(as.matrix(x), y, alpha = 1, lambda = lambdas, type.measure="mse", nfolds=10)
print(cv.lasso)
r2_lasso <- cor(y,predict(cv.lasso, s=cv.lasso$lambda.min, newx=as.matrix(x)))^2

