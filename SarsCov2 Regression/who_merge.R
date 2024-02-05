last_year <- function(df, main_col, max_col){
  df[[max_col]] <- as.numeric(df[[max_col]])
  rows <- list()
  for (mval in unique(df[[main_col]])){
    df_small <- df[df[[main_col]]==mval,]
    row <- df_small[which(df_small[[max_col]]==max(df_small[[max_col]]), arr.ind=TRUE),]
    rows <- rbind(rows, row)
  }
  colnames(rows) <- colnames(df)
  rows
}

fname <- "SarsCov2_R0/WHO/BP_04.csv"
csv <- read.csv(fname)
df <- csv[4:nrow(csv),1:2]
colnames(df) <- c("Country","Raised BP")
main <- df

fname <- "SarsCov2_R0/WHO/CHOL_03.csv"
csv <- read.csv(fname)
dfm <- csv[seq(2,nrow(csv),2),c(1,4)]
dff <- csv[seq(3,nrow(csv),2),c(1,4)]
df <- merge(dfm, dff, by.x="X", by.y="X")
colnames(df) <- c("Country","CholesterolM","CholesterolF")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/GHED_CHEGDP_SHA2011.csv"
csv <- read.csv(fname)
df <- csv[2:nrow(csv),1:2]
colnames(df) <- c("Country","CHEpGDP")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/HWF_0001,HWF_0002,HWF_0003,HWF_0004,HWF_0005.csv"
csv <- read.csv(fname)
csv_single <- last_year(csv,1,2)
df <- csv_single[,c(1,3)]
colnames(df) <- c("Country","doc10K")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/HWF_0014,HWF_0015,HWF_0016.csv"
csv <- read.csv(fname)
csv_single <- last_year(csv,1,2)
df <- csv_single[,c(1,3)]
colnames(df) <- c("Country","pharm10K")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

#fname <- "SarsCov2_R0/WHO/HWF_0019,HWF_0020.csv"
#fname <- "SarsCov2_R0/WHO/HWF_0023.csv"
#fname <- "SarsCov2_R0/WHO/HWF_0024.csv"
fname <- "SarsCov2_R0/WHO/M_Est_tob_curr_std,M_Est_tob_curr.csv"
csv <- read.csv(fname)
csv_single <- last_year(csv[2:nrow(csv),],1,2)
df <- csv_single[,c(1,6)]
colnames(df) <- c("Country","tobaccoMFS")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

#fname <- "SarsCov2_R0/WHO/MDG_0000000015,MDG_0000000021.csv"
fname <- "SarsCov2_R0/WHO/MH_12.csv"
csv <- read.csv(fname)
df <- csv[seq(2,nrow(csv),3),c(1,3)]
colnames(df) <- c("Country","suicideMF2016")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/NCD_BMI_30A.csv"
csv <- read.csv(fname)
df <- csv[4:nrow(csv),1:2]
colnames(df) <- c("Country","obesity_prev")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/NCD_BMI_MEAN.csv"
csv <- read.csv(fname)
df <- csv[4:nrow(csv),1:2]
colnames(df) <- c("Country","meanBMI")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/NCD_GLUC_01.csv"
csv <- read.csv(fname)
csv_single <- last_year(csv[2:nrow(csv),],1,2)
df <- csv_single[,c(1,3,4)]
colnames(df) <- c("Country","fast_glucM","fast_glucF")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/NCD_PAC,NCD_PAA.csv"
csv <- read.csv(fname)
df <- csv[2:nrow(csv),c(1,4)]
colnames(df) <- c("Country","inactive")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/NCDMORT3070.csv"
csv <- read.csv(fname)
csv_single <- last_year(csv[2:nrow(csv),],1,2)
df <- csv_single[,c(1,3)]
colnames(df) <- c("Country","prob_death")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/SDGWSHBOD,WSH_1.csv"
csv <- read.csv(fname)
df <- csv[3:nrow(csv),c(1,2)]
df[df[[2]]=="&lt;0.1",2] <- 0.1
colnames(df) <- c("Country","mort_WASH")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/WHOSIS_000011,SA_0000001688.csv"
csv <- read.csv(fname)
csv_single <- last_year(csv,1,2)
df <- csv_single[,c(1,3)]
df[[2]] <- sapply(strsplit(as.character(df[[2]]), " "), function(x)x[1])
colnames(df) <- c("Country","total_alc")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/WHS4_543.csv"
csv <- read.csv(fname)
df <- csv[2:nrow(csv),c(1,2)]
colnames(df) <- c("Country","BCG1")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/WHS6_102.csv"
csv <- read.csv(fname)
csv_single <- last_year(csv,1,2)
df <- csv_single[,c(1,3)]
colnames(df) <- c("Country","hosp_beds10K")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/WSH_HYGIENE_BASIC.csv"
csv <- read.csv(fname)
df <- csv[3:nrow(csv),c(1,3)]
colnames(df) <- c("Country","basic_washU")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/WSH_SANITATION_OD.csv"
csv <- read.csv(fname)
df <- csv[3:nrow(csv),c(1,2)]
colnames(df) <- c("Country","open_defT2017")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/WSH_SANITATION_SAFELY_MANAGED,WSH_SANITATION_BASIC.csv"
csv <- read.csv(fname)
df <- csv[3:nrow(csv),c(1,3)]
colnames(df) <- c("Country","bas_sanU2017")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

fname <- "SarsCov2_R0/WHO/WSH_WATER_SAFELY_MANAGED,WSH_WATER_BASIC.csv"
csv <- read.csv(fname)
df <- csv[3:nrow(csv),c(1,3)]
colnames(df) <- c("Country","bas_watU2017")
main <- merge(main, df, by.x="Country", by.y="Country", all=TRUE)

for (col in colnames(main)[2:(ncol(main))]) {
  if (is.numeric(main[[col]])) {
    next
  }
  if (is.factor(main[[col]])) {
    main[[col]] <- as.character(main[[col]])
  }
  if (is.character(main[[col]])) {
    main[(!is.na(main[[col]]))&(main[[col]]=="No data"),col] <- NA
    main[(!is.na(main[[col]]))&(main[[col]]=="…"),col] <- NA
    main[[col]] <- sapply(strsplit(as.character(main[[col]]), " "), function(x)x[1])
    main[[col]] <- as.numeric(main[[col]])
  }
}

write.csv(main,file = "out_WHO.csv")
