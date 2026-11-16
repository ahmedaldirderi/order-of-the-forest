load("data/products/model_with_wtd_15_11_2026.RDATA")
library(randomForest)
library(tidyverse)
library(GGally)
library(xgboost)


model_data_with_wtd

model_metrics <- function(observed, predicted) {
  tibble(
    rmse = sqrt(mean((observed - predicted)^2, na.rm = TRUE)),
    mae = mean(abs(observed - predicted), na.rm = TRUE),
    r2 = cor(observed, predicted, use = "complete.obs")^2,
    bias = mean(predicted - observed, na.rm = TRUE)
  )
}


# Train/Test split
set.seed(111)

model_data_with_wtd <- model_data_with_wtd %>%
  mutate(row_id = row_number())

train <- model_data_with_wtd %>%
  sample_frac(0.80)

test <- model_data_with_wtd %>%
  anti_join(train %>% select(row_id), by = "row_id")

nrow(train)
nrow(test)


# Candidate Model

# define the canditate formulas
candidate_formulas <- list(
  climate = FCH4_F_gC ~ P_F + TA_F + VPD_F,
  climate_vegetation = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + EVI,
  climate_vegetation_ecosystem = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + EVI + IGBP_model,
  climate_vegetation_wtd = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + IGBP_model + wtd
)

# Run the random forest models for each formula against the training data 
candidate_models <- lapply(candidate_formulas, function(formula) {
  randomForest(formula,
               data = train,
               keep.forest = TRUE,
               importance = TRUE,
               mtry = 2,
               ntree = 300)
})


# run the metrics for train and test data for each model
candidate_metrics <- imap_dfr(candidate_models, function(model, model_name) {
  train_pred <- predict(model, train)
  test_pred <- predict(model, test)
  
  bind_rows(
    model_metrics(train$FCH4_F_gC, train_pred) %>%
      mutate(model = model_name, dataset = "train"),
    model_metrics(test$FCH4_F_gC, test_pred) %>%
      mutate(model = model_name, dataset = "test")
  )
})

# metric table 
candidate_metrics


# visualizing metric table
best_candidate_name <- candidate_metrics %>%
  filter(dataset == "test") %>%
  arrange(rmse) %>%
  slice(1) %>%
  pull(model)

# Diagnosing the best model
best_candidate_model <- candidate_models[[best_candidate_name]]

test$pred_fch4 <- predict(best_candidate_model, test)

# observed vs predicted residual
ggplot(test, aes(x = FCH4_F_gC, y = pred_fch4)) +
  geom_point(alpha = 0.65) +
  geom_abline(slope = 1, intercept = 0, color = "red") +
  labs(title = "Observed vs. predicted methane flux",
       x = "Observed FCH4_F_gC",
       y = "Predicted FCH4_F_gC")

test <- test %>%
  mutate(residual = FCH4_F_gC - pred_fch4)

# residual vs predicted
ggplot(test, aes(x = pred_fch4, y = residual)) +
  geom_point(alpha = 0.65) +
  geom_hline(yintercept = 0, color = "red") +
  labs(title = "Residuals vs. predicted methane flux",
       x = "Predicted FCH4_F_gC",
       y = "Residual")

# residual histogram 
ggplot(test, aes(x = residual)) +
  geom_histogram(color = "black", fill = "white") +
  labs(title = "Residual distribution",
       x = "Residual",
       y = "Count")

# variable importance
# Variable importance tells us which predictors helped this model make predictions,
# given this dataset and the other predictors in the model. It does not prove that a
# predictor causes methane flux to change.

importance(best_candidate_model)

varImpPlot(best_candidate_model)


# Leave-one-site-out assessment
leave_one_site_out <- function(formula, data, ntree = 150, mtry = 2) {
  sites <- sort(unique(data$SITE))
  
  map_dfr(sites, function(site_id) {
    train_site <- data %>% filter(SITE != site_id)
    test_site <- data %>% filter(SITE == site_id)
    
    fit <- randomForest(formula,
                        data = train_site,
                        keep.forest = TRUE,
                        importance = FALSE,
                        mtry = mtry,
                        ntree = ntree)
    
    pred <- predict(fit, test_site)
    
    model_metrics(test_site$FCH4_F_gC, pred) %>%
      mutate(SITE = site_id,
             n_test = nrow(test_site))
  })
}

set.seed(111)

loso_metrics <- leave_one_site_out(candidate_formulas[[best_candidate_name]],
                                   model_data_with_wtd,
                                   ntree = 150,
                                   mtry = 2)
loso_metrics %>%
  arrange(rmse) %>%
  head(10)

loso_metrics %>%
  arrange(desc(rmse)) %>%
  head(10)

loso_metrics %>%
  summarize(mean_rmse = mean(rmse, na.rm = TRUE),
            median_rmse = median(rmse, na.rm = TRUE),
            mean_mae = mean(mae, na.rm = TRUE),
            median_r2 = median(r2, na.rm = TRUE),
            mean_bias = mean(bias, na.rm = TRUE))

ggplot(loso_metrics,
       aes(x = reorder(SITE, rmse), y = rmse)) +
  geom_col() +
  coord_flip() +
  labs(title = "Leave-one-site-out RMSE by held-out site",
       x = "Held-out site",
       y = "RMSE")


## Investigating high RSME sites
high_rsme_sites <- loso_metrics %>%
  arrange(desc(rmse)) %>%
  head(10) %>%
  select(SITE) 


model_data_with_wtd %>%
  filter(SITE %in% high_rsme_sites$SITE) %>%
  ggplot(aes(FCH4_F_gC)) +
  geom_freqpoly(color="red") +
  geom_freqpoly(data = filter(model_data_with_wtd, !(SITE %in% high_rsme_sites$SITE)))

model_data_with_wtd %>%
  filter(SITE %in% high_rsme_sites$SITE) %>%
  group_by(SITE) %>%
  summarise(
    mean_ch4 = mean(FCH4_F_gC),
    min_ch4 = min(FCH4_F_gC),
    max_ch4 = max(FCH4_F_gC),
    range_ch4 = max_ch4 - min_ch4
  ) %>%
  arrange(mean_ch4)
  
## XGBoost identifies variable importance

xgboost_train <- train %>% select(-c(row_id, SITE, P_F, YearMon, NDVI))
xgboost_test <- test %>% select(-c(row_id, pred_fch4, residual, SITE, P_F, YearMon, NDVI))

train_x <- data.matrix(select(xgboost_train, -FCH4_F_gC))
train_y <- xgboost_train$FCH4_F_gC

test_x <- data.matrix(select(xgboost_test, -FCH4_F_gC))
test_y <- xgboost_test$FCH4_F_gC

dtrain <- xgb.DMatrix(data = train_x, label = train_y)
dtest  <- xgb.DMatrix(data = test_x, label = test_y)

# 5. Configure regression parameters
params <- list(
  objective = "reg:squarederror", # Standard loss function for continuous targets
  eval_metric = "rmse",           # Root Mean Square Error
  eta = 0.1,                      # Learning rate (step size shrinkage)
  max_depth = 4                   # Maximum depth of each tree
)

# 6. Train the model using xgb.train with a watchlist
xgb_model <- xgb.train(
  params = params,
  data = dtrain,
  nrounds = 100,
  watchlist = list(train = dtrain, test = dtest),
  early_stopping_rounds = 10,     # Stops if test RMSE doesn't improve for 10 rounds
  verbose = 0
)

# 7. Predict and evaluate performance
preds <- predict(xgb_model, dtest)
rmse <- sqrt(mean((test_y - preds)^2))
print(paste("Test RMSE:", round(rmse, 3)))

# 8. View feature importance
importance <- xgb.importance(model = xgb_model)
# importance
xgb.plot.importance(importance)
