library(dplyr)
library(purrr)
library(randomForest)
library(xgboost)

# Fallback metric helper (use your existing model_metrics() if already defined)
if (!exists("model_metrics")) {
  model_metrics <- function(observed, predicted) {
	  n <- length(observed)
	  p <- ncol(observed) - 1
    tibble(
      rmse = sqrt(mean((observed - predicted)^2, na.rm = TRUE)),
      mae  = mean(abs(observed - predicted), na.rm = TRUE),
      r2   = cor(observed, predicted, use = "complete.obs")^2,
	  # adj_r2 <- 1 - ((1 - cor(observed, predicted, use = "complete.obs")^2) * (n - 1) / (n - p - 1)),
      bias = mean(predicted - observed, na.rm = TRUE)
    )
  }
}

# 1. Function to split model_data into train and test sets
split_train_test <- function(model_data, train_frac = 0.80, seed = 111) {
  set.seed(seed)
  
  indexed_data <- model_data %>%
    mutate(.row_id = row_number())
  
  train <- indexed_data %>%
    sample_frac(train_frac)
  
  test <- indexed_data %>%
    anti_join(train %>% select(.row_id), by = ".row_id") %>%
    select(-.row_id)
  
  train <- train %>%
    select(-.row_id)
  
  list(train = train, test = test)
}

# 2. Function to run Random Forest model(s) and return train/test metrics
run_random_forest <- function(train,
                              test,
                              formulas,
                              target_col = "FCH4_F_gC",
                              mtry = 2,
                              ntree = 300,
                              seed = 111) {
  set.seed(seed)
  
  if (inherits(formulas, "formula")) {
    formulas <- list(random_forest = formulas)
  }
  
  fitted_models <- imap(formulas, function(formula, model_name) {
    randomForest(
      formula,
      data = train,
      keep.forest = TRUE,
      importance = TRUE,
      mtry = mtry,
      ntree = ntree
    )
  })
  
  metrics <- imap_dfr(fitted_models, function(fit, model_name) {
    train_pred <- predict(fit, train)
    test_pred  <- predict(fit, test)
    
    bind_rows(
      model_metrics(train[[target_col]], train_pred) %>%
        mutate(model_type = "random_forest", model = model_name, dataset = "train"),
      model_metrics(test[[target_col]], test_pred) %>%
        mutate(model_type = "random_forest", model = model_name, dataset = "test")
    )
  })
  
  list(
    models = fitted_models,
    metrics = metrics
  )
}

# 3. Function to run XGBoost model and return train/test metrics
run_xgboost <- function(train,
                        test,
                        target_col = "FCH4_F_gC",
                        drop_cols = c("SITE", "P_F", "YearMon", "NDVI"),
                        params = list(
                          objective = "reg:squarederror",
                          eval_metric = "rmse",
                          eta = 0.1,
                          max_depth = 4
                        ),
                        nrounds = 100,
                        early_stopping_rounds = 10,
                        seed = 111) {
  set.seed(seed)
  
  # Prepare predictor matrices and target vectors safely
  xgb_train <- train %>% select(-any_of(drop_cols))
  xgb_test  <- test %>% select(-any_of(drop_cols))
  
  train_x <- data.matrix(select(xgb_train, -all_of(target_col)))
  train_y <- xgb_train[[target_col]]
  
  test_x  <- data.matrix(select(xgb_test, -all_of(target_col)))
  test_y  <- xgb_test[[target_col]]
  
  dtrain <- xgb.DMatrix(data = train_x, label = train_y)
  dtest  <- xgb.DMatrix(data = test_x, label = test_y)
  
  xgb_model <- xgb.train(
    params = params,
    data = dtrain,
    nrounds = nrounds,
    # watchlist = list(train = dtrain, test = dtest),
    evals = list(train = dtrain, test = dtest),
    early_stopping_rounds = early_stopping_rounds,
    verbose = 0
  )
  
  train_pred <- predict(xgb_model, dtrain)
  test_pred  <- predict(xgb_model, dtest)
  
  metrics <- bind_rows(
    model_metrics(train_y, train_pred) %>%
      mutate(model_type = "xgboost", model = "xgboost_default", dataset = "train"),
    model_metrics(test_y, test_pred) %>%
      mutate(model_type = "xgboost", model = "xgboost_default", dataset = "test")
  )

  list(
	   model = xgb_model,
	   metrics = metrics
  )
}


rf_leave_one_site_out <- function(formula,
                                  model_data,
                                  ntree = 150,
                                  mtry = 2,
                                  site_col = "SITE",
                                  seed = 111) {
  set.seed(seed)
  target_col <- all.vars(formula)[1]
  sites <- sort(unique(model_data[[site_col]]))

  map_dfr(
    sites,
    function(site_id) {
      train_site <- model_data %>% filter(.data[[site_col]] != site_id)
      test_site  <- model_data %>% filter(.data[[site_col]] == site_id)

      fit <- randomForest(
        formula,
        data = train_site,
        keep.forest = TRUE,
        importance = FALSE,
        mtry = mtry,
        ntree = ntree
      )

      pred <- predict(fit, test_site)

      model_metrics(test_site[[target_col]], pred) %>%
        mutate(SITE = site_id, n_test = nrow(test_site))
    }
  )
}
