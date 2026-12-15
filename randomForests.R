library(randomForest)
library(tidyverse)
library(GGally)

# Load Data
load("data/RANDOMFOREST_DATASET.RDATA")


glimpse(fluxnet)
summary(fluxnet$FCH4_F_gC)

# Modeling checklist
model_data_org <- fluxnet %>%
  ungroup() %>%
  select(SITE, YearMon, FCH4_F_gC,
         P_F, TA_F, VPD_F,
         NDVI, EVI,
         IGBP) %>%
  drop_na()

summary(model_data_org)

# response variable: FCH4_F_gC;
# climate predictors: P_F, TA_F, VPD_F; the leading _F means filled, so missing data or sampling error has been filled in
# vegetation predictors: NDVI, EVI;
# ecosystem predictor: IGBP;
# grouping variable for site-level assessment: site. 


# Collapsing ecosystem classes

common_igbp <- model_data_org %>%
  distinct(SITE, IGBP) %>%
  count(IGBP, name = "n_sites") %>%
  filter(n_sites >= 3) %>% # Ecosystem classes with 3 or more sites
  pull(IGBP)

# if it has three or more sites keep its IGBP, otherwise classify it as other
model_data <- model_data_org %>%
  mutate(IGBP_model = if_else(IGBP %in% common_igbp, IGBP, "Other"), 
         IGBP_model = as.factor(IGBP_model))

# Check collapsed ecosystem classes
model_data %>%
  distinct(SITE, IGBP_model) %>%
  count(IGBP_model, name = "n_sites") %>%
  arrange(desc(n_sites))


# Explore the predictors
ggpairs(model_data,
        columns = c("FCH4_F_gC", "P_F", "TA_F", "VPD_F", "NDVI", "EVI"))


ggplot(model_data, aes(x = IGBP_model, y = FCH4_F_gC)) +
  geom_boxplot() +
  coord_flip() +
  labs(title = "Monthly methane flux by ecosystem class",
       x = "IGBP",
       y = "FCH4_F_gC")


# Evaluation Metrics
  # RMSE: root mean squared error; lower is better.
  # MAE: mean absolute error; lower is better.
  # R-squared: squared correlation between observed and predicted; higher is better.
  # Bias: mean predicted minus observed; closer to zero is better.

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

model_data <- model_data %>%
  mutate(row_id = row_number())

train <- model_data %>%
  sample_frac(0.80)

test <- model_data %>%
  anti_join(train %>% select(row_id), by = "row_id")

nrow(train)
nrow(test)


# Candidate Model


# define the canditate formulas
candidate_formulas <- list(
  climate = FCH4_F_gC ~ P_F + TA_F + VPD_F,
  climate_vegetation = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + EVI,
  climate_vegetation_ecosystem = FCH4_F_gC ~ P_F + TA_F + VPD_F + NDVI + EVI + IGBP_model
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
candidate_metrics %>%
  pivot_longer(cols = c(rmse, mae, r2, bias),
               names_to = "metric",
               values_to = "value") %>%
  ggplot(aes(x = model, y = value, fill = dataset)) +
  geom_col(position = "dodge") +
  facet_wrap(~ metric, scales = "free_y") +
  coord_flip() +
  labs(title = "Train and test performance for candidate random forest models",
       x = "Model",
       y = "Metric value")


# select the best model
best_candidate_name <- candidate_metrics %>%
  filter(dataset == "test") %>%
  arrange(rmse) %>%
  slice(1) %>%
  pull(model)

best_candidate_name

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
                                   model_data,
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



# Select the best predictor from each category
# For final model development, we will choose one strong predictor from each category:
  # climate: P_F, TA_F, or VPD_F;
  # vegetation: NDVI or EVI;
  # ecosystem: IGBP_model.

screen_predictor <- function(predictor, category) {
  formula <- reformulate(predictor, response = "FCH4_F_gC")
  
  set.seed(111)
  fit <- randomForest(formula,
                      data = train,
                      keep.forest = TRUE,
                      importance = TRUE,
                      mtry = 1,
                      ntree = 300)
  
  pred <- predict(fit, test)
  
  model_metrics(test$FCH4_F_gC, pred) %>%
    mutate(category = category,
           predictor = predictor)
}

predictor_screen <- bind_rows(
  map_dfr(c("P_F", "TA_F", "VPD_F"), screen_predictor, category = "climate"),
  map_dfr(c("NDVI", "EVI"), screen_predictor, category = "vegetation"),
  screen_predictor("IGBP_model", category = "ecosystem")
)

predictor_screen

best_predictors <- predictor_screen %>%
  group_by(category) %>%
  arrange(rmse, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

best_predictors


# fit the final formula
final_predictors <- best_predictors$predictor
final_formula <- reformulate(final_predictors, response = "FCH4_F_gC")

fch4_rf <- randomForest(final_formula,
                        data = train,
                        keep.forest = TRUE,
                        importance = TRUE,
                        mtry = max(1, floor(length(final_predictors) / 3)),
                        ntree = 500,
                        keep.inbag = TRUE)

fch4_rf

# evaluate final model

train$pred_final <- predict(fch4_rf, train)
test$pred_final <- predict(fch4_rf, test)

final_metrics <- bind_rows(
  model_metrics(train$FCH4_F_gC, train$pred_final) %>%
    mutate(dataset = "train"),
  model_metrics(test$FCH4_F_gC, test$pred_final) %>%
    mutate(dataset = "test")
)

final_metrics

# plot final model predictions
ggplot(test, aes(x = FCH4_F_gC, y = pred_final)) +
  geom_point(alpha = 0.65) +
  geom_abline(slope = 1, intercept = 0, color = "red") +
  labs(title = "Final selected random forest model",
       x = "Observed FCH4_F_gC",
       y = "Predicted FCH4_F_gC")


importance(fch4_rf)
varImpPlot(fch4_rf)

format(Sys.Date(), "%d_%m_%Y")
# saving data and model
filename <- paste0("data/products/model_", format(Sys.Date(), "%d_%m_%Y"), ".RDATA")
save(fch4_rf, train, test, final_formula, final_predictors,
	 final_metrics, predictor_screen, loso_metrics, candidate_models, 
	 candidate_metrics, model_data, model_data_org,
	 file = filename) 
