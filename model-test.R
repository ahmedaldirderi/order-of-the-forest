library(randomForest)
library(tidyverse)
library(GGally)
library(ggplot2)
library(xgboost)
source("model-func.R")
source("utility.R")

# load("data/products/model_with_wtd_15_11_2026.RDATA")
# load("data/products/model_with_wtd_17_11_2026.RDATA")
final_model_data <- read.csv("data/products/final_model_data_11_17_2026.csv")
# final_model_data <- final_model_data %>% select(!matches("_5km|_10km|_25km")) 
final_model_data <- final_model_data %>% select(-c(TA_3mo, TA_lag1))
final_model_data %>% nrow()
final_model_data <- final_model_data %>% drop_na()

final_model_data %>% colnames()

candidate_formulas <- list(
  climate = FCH4_F_gC ~ P_F + TA_F + VPD_F,
  climate_vegetation = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + EVI,
  climate_vegetation_ecosystem = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + EVI + IGBP_model,
  climate_vegetation_wtd = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + IGBP_model + globgm_wtd_0.5km,
  final_formula_500m = FCH4_F_gC ~ TA_F + gsw_occ_0.5km + IGBP_model + GPP_lag1 + globgm_wtd_0.5km + soil_ph,
  final_formula_10km = FCH4_F_gC ~ TA_F + gsw_water50_10km + IGBP_fixed_model + GPP + season_s + season_c + soil_nitrogen + site_class
)

# split_data <- split_train_test(model_data_with_wtd)

split_data <- split_train_test(final_model_data)
train <- split_data$train
test <- split_data$test

random_forest <- run_random_forest(train = train, test = test, formulas = candidate_formulas, ntree=500)
xgboost <- run_xgboost(train = train, test = test)

random_forest$metrics %>% 
  filter(dataset == "test") %>% 
  arrange(rmse)

best_candidate_name <-  random_forest$metrics %>% 
  filter(dataset == "test") %>% 
  arrange(rmse) %>%
  slice(1) %>%
  pull(model)

# Diagnosing the best model
best_candidate_formula <- candidate_formulas[[best_candidate_name]]

loso <- rf_leave_one_site_out(formula = best_candidate_formula,
                      model_data = final_model_data)

loso %>%
  arrange(desc(rmse)) %>%
  head(10)


loso %>%
  summarize(mean_rmse = mean(rmse, na.rm = TRUE),
            median_rmse = median(rmse, na.rm = TRUE),
            mean_mae = mean(mae, na.rm = TRUE),
            median_r2 = median(r2, na.rm = TRUE),
            mean_bias = mean(bias, na.rm = TRUE),
            )

ggplot(loso,
       aes(x = reorder(SITE, rmse), y = rmse)) +
  geom_col() +
  coord_flip() +
  labs(title = "Leave-one-site-out RMSE by held-out site",
       x = "Held-out site",
       y = "RMSE")

# importance leave one site out
# xgb.importance(model = xgboost$model) %>% xgb.plot.importance()

## Sensitivity Analysis
best_model <-  random_forest$models[[best_candidate_name]]
importance(best_model)
varImpPlot(best_model)

final_predictors <-  c(
    "TA_F",
    "gsw_water50_10km",
    "IGBP_fixed_model",
    "GPP",
    "season_s",
    "season_c",
    "soil_nitrogen",
    "site_class"
  )

fch4_rf <- best_model
final_formula <- reformulate(final_predictors, response = "FCH4_F_gC")
save(fch4_rf, train, test, file = "data/products/ORDER_OF_THE_FOREST_2026.RDATA")
save(fch4_rf, train, test, final_formula, final_predictors, file = "data/products/order_of_the_forest_sens_2026.RDATA")
