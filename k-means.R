library(dplyr)
library(tibble)
library(factoextra)
library(ggplot2)
library(rnaturalearth)
library(patchwork)
library(rstatix)
load("data/products/model_12_11_2026.RDATA")
load("data/products/model_with_wtd_15_11_2026.RDATA")
load("data/products/vector_basics.RDATA")
# Reference article used
# https://www.datanovia.com/learn/machine-learning/clustering/kmeans

set.seed(123)

# model_sub <- model_data %>%
#   distinct(SITE, .keep_all = TRUE) %>%
#   column_to_rownames(var = "SITE")

model_sub <- model_data_with_wtd %>%
  distinct(SITE, .keep_all = TRUE) %>%
  column_to_rownames(var = "SITE")

# columns used
model_sub %>% select(-c(YearMon, IGBP, IGBP_model, row_id)) %>% colnames()

model_scaled <- model_sub %>%
  select(-c(YearMon, IGBP, IGBP_model)) %>%
  scale()

fviz_nbclust(model_scaled, kmeans, method = "wss") +
  geom_vline(xintercept = 5, linetype = 2)

km.res <- kmeans(model_scaled, centers = 5, nstart = 25)
model_clusters <- cbind(model_sub, cluster = as.factor(km.res$cluster))

cluster_plot <- fviz_cluster(
  km.res, data = model_scaled,
  palette = "jco",            # colourblind-safe journal palette
  ellipse.type = "euclid",    # concentration ellipse around each cluster
  star.plot = TRUE,           # segments from each centroid to its members
  repel = TRUE,               # keep state labels from overlapping
  ggtheme = theme_minimal(),
)
cluster_plot

model_clusters <- model_clusters %>% rownames_to_column(var="SITE")

model_clusters %>%
  ggplot(aes(TA_F, P_F, color = cluster)) + 
  geom_point() 

p2 <- model_clusters %>%
    mutate(
      is_wtd_outlier = is_outlier(wtd),
      is_ch4_outlier = is_outlier(FCH4_F_gC)
    ) %>%
  # filter(!is_wtd_outlier & !is_wtd_outlier) %>%
    ggplot(aes(wtd, FCH4_F_gC, color = cluster)) +
    geom_point() + 
    geom_text(
      data = ~ filter(., is_wtd_outlier | is_ch4_outlier),
      aes(label = SITE),
      color = "black",
      vjust = -0.8,          # Moves text slightly above the point
      check_overlap = TRUE   # Hides overlapping labels automatically
    )

p2

cluster_plot + p2
f_scores <- sapply(as.data.frame(model_scaled), function(col) {
  summary(aov(col ~ as.factor(km.res$cluster)))[[1]][["F value"]][1]
})

### Print ranked list of top drivers
sort(round(f_scores, 2), decreasing = TRUE)


# Mapping
cluster_sub <- model_clusters %>% select(SITE, cluster)
fluxnet_ch4_with_context_cluster <- left_join(
  fluxnet_ch4_with_context,
  cluster_sub,
  by = c("SITE_ID" = "SITE") 
)
  
ggplot() +
  geom_sf(data = world, fill = "gray95", color = "white") +
  # geom_sf(data = fluxnet_ch4_with_context, aes(color = continent), size = 1.8) +
  geom_sf(data = fluxnet_ch4_with_context_cluster, aes(color = cluster), size = 1.8) +
  labs(title = "Global distribution of FLUXNET CH4 towers",
       color = "Cluster",
       # color = "Continent"
       
       )
