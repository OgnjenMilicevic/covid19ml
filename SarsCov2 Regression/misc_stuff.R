
# Plotting of means and SDs with arrows

library("e1071")

means <- read.csv("mean_mat_100.csv")
sds <- read.csv("sd_mat_100.csv")

mean_vec <- as.vector(as.matrix(means[,seq(3,13,by=2)]))
sd_vec <- as.vector(as.matrix(sds[,seq(3,13,by=2)]))

plot(mean_vec, ylim=c(0.6,1.2))
arrows(seq(54), mean_vec-sd_vec, seq(54), mean_vec+sd_vec, length=0.05, angle=90, code=3)

mse0 <- 1.156
means[,2:13] <- means[,2:13]/mse0
sds[,2:13] <- sds[,2:13]/mse0

mean_vec <- as.vector(as.matrix(means[,seq(3,13,by=2)]))
sd_vec <- as.vector(as.matrix(sds[,seq(3,13,by=2)]))

plot(mean_vec)
arrows(seq(54), mean_vec-sd_vec, seq(54), mean_vec+sd_vec, length=0.05, angle=90, code=3)


# Plot yearly predictions
library("openxlsx")
fname <- "F:/Code/PythonPlay/Meteorology Scrape/countries_0.1_10year_average_full.xlsx"
df_raw <- read.xlsx(fname)
country <- "Germany"
ind <- which(df_raw$Country==country)
mini_df <- df_raw[ind:(ind+365),4:ncol(df_raw)]
c0 <- 1

for (col in colnames(df)[c0:ncol(df)]){
  if (!(col %in% colnames(mini_df))){
    mini_df[[col]] <- df[country,col]
  }
}
mini_df <- mini_df[,colnames(df)[c0:ncol(df)]]
mns <- lapply(df[,c0:ncol(df)], mean)
sds <- lapply(df[,c0:ncol(df)], sd)
mini_df <- as.data.frame(scale(mini_df, center = mns, scale = sds))
xgbp <- predict(model_list[["xgb"]][["uni"]], mini_df)
olsp <- predict(model_list[["ols"]][["uni"]], mini_df)
svp <- predict(model_list[["sv"]][["uni"]], mini_df)
rfp <- predict(model_list[["rf"]][["uni"]], mini_df)
