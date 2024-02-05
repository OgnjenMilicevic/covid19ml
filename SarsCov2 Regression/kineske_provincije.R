library("MASS")
library("caret")
library("openxlsx")
library("tidyverse")

fname <- "Data/Kineske_provincije_podaci_fin.xlsx"
df <- read.xlsx(fname)

# Missing vlaues
cs <- colSums(is.na(df))
print(cs[cs>0])
df <- df[,5:ncol(df)]
df_full <- df[,which(!colnames(df) %in% c("CLRSKY_SFC_SW_DWN","R0.1"))]

# StepAIC
#############################

# R0
dfs <- df_full[,which(!colnames(df_full) %in% c("IFR.(%)","dIFR.(%)", "CFR.(%)", "dCFR.(%)"))]
model <- glm(R0 ~ ., data = dfs, family = gaussian) %>%
  stepAIC(trace = FALSE)
# Summarize the final selected model
summary(model)

