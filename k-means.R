library(dplyr)
library(factoextra)
library(ggplot2)
load("data/products/model_12_11_2026.RDATA")

# Reference article used
# https://www.datanovia.com/learn/machine-learning/clustering/kmeans

set.seed(123)


model_sub <- model_data %>%
  distinct(SITE, .keep_all = TRUE) %>%
  column_to_rownames(var = "SITE")

model_scaled <- model_sub %>%
  select(-c(YearMon, IGBP, IGBP_model, row_id)) %>%
  scale()

fviz_nbclust(model_scaled, kmeans, method = "wss") +
  geom_vline(xintercept = 4, linetype = 2)

km.res <- kmeans(model_scaled, centers = 4, nstart = 25)
model_clusters <- cbind(model_sub, cluster = km.res$cluster)

fviz_cluster(
  km.res, data = model_scaled,
  palette = "jco",            # colourblind-safe journal palette
  ellipse.type = "euclid",    # concentration ellipse around each cluster
  star.plot = TRUE,           # segments from each centroid to its members
  repel = TRUE,               # keep state labels from overlapping
  ggtheme = theme_minimal(),
  
)

model_clusters <- model_clusters %>% rownames_to_column(var="SITE")

model_clusters %>%
  ggplot(aes(TA_F, P_F, color = factor(cluster))) + 
  geom_point() 
