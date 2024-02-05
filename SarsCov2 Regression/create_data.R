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
