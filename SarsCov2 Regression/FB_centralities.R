library("igraph")
library("CINNA")
set.seed (666)

fname <- "./FB/country_country_aug2020.tsv"
df_fb <- read.csv(fname, sep = "\t", na.strings = "")
colnames(df_fb)[3] <- "weight"

g <- graph_from_data_frame(df_fb, directed = FALSE, vertices = NULL)
#edge_attr(g, "scaled_sci")
proper_centralities(g)
cents <- calculate_centralities(g, include = c("Weighted Vertex Degree","Flow Betweenness Centrality"))
cents <- calculate_centralities(g, include = c("Weighted Vertex Degree"))
df_cents <- as.data.frame(cents)
write.csv(df_cents,"./FB/centralities.tsv" )
