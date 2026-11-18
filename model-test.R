library(randomForest)
library(tidyverse)
library(GGally)
library(ggplot2)
library(xgboost)
source("model-func.R")

# load("data/products/model_with_wtd_15_11_2026.RDATA")
load("data/products/model_with_wtd_17_11_2026.RDATA")
# final_model_data <- read.csv("data/products/model_data_11_17_2026.csv")

candidate_formulas <- list(
  climate = FCH4_F_gC ~ P_F + TA_F + VPD_F,
  climate_vegetation = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + EVI,
  climate_vegetation_ecosystem = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + EVI + IGBP_model,
  climate_vegetation_wtd = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + IGBP_model + wtd
  # final_model_formula = FCH4_F_gC ~ IGBP_fixed_model + site_class + TA_F + season_c + season_s + GPP +
  #   gsw_water50_10km + soil_nitrogen
)
model_data_with_wtd <- model_data_with_wtd %>% filter(!SITE == "US-OWC")
split_data <- split_train_test(model_data_with_wtd)
# split_data <- split_train_test(final_model_data)
train <- split_data$train
test <- split_data$test

random_forest <- run_random_forest(train = train, test = test, formulas = candidate_formulas, ntree=500)
xgboost <- run_xgboost(train = train, test = test)

best_candidate_name <-  random_forest$metrics %>% 
  filter(dataset == "test") %>% 
  arrange(rmse) %>%
  slice(1) %>%
  pull(model)

# Diagnosing the best model
best_candidate_formula <- candidate_formulas[[best_candidate_name]]

loso <- rf_leave_one_site_out(formula = best_candidate_formula,
                      model_data = model_data_with_wtd)

loso %>%
  arrange(desc(rmse)) %>%
  head(10)

loso %>%
  summarize(mean_rmse = mean(rmse, na.rm = TRUE),
            median_rmse = median(rmse, na.rm = TRUE),
            mean_mae = mean(mae, na.rm = TRUE),
            median_r2 = median(r2, na.rm = TRUE),
            mean_bias = mean(bias, na.rm = TRUE))

ggplot(loso,
       aes(x = reorder(SITE, rmse), y = rmse)) +
  geom_col() +
  coord_flip() +
  labs(title = "Leave-one-site-out RMSE by held-out site",
       x = "Held-out site",
       y = "RMSE")

# importance leave one site out
xgb.importance(model = xgboost$model) %>% xgb.plot.importance()
