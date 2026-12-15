library(randomForest)
library(tidyverse)
library(knitr)
library(kableExtra)


## Loading in Data
# load("data/products/order_of_the_forest_sens_2026.RDATA")
load("data/products/order_of_the_forest_sens_glwd_2026.RDATA")

### importance table
importance(fch4_rf) %>%
  round(2) %>%
  kable(format = "latex", booktabs = TRUE) %>%
  kable_styling(latex_options = "striped") %>%
  save_kable(file = "my_table.pdf")

## Prep training data
train_data <- train %>%
  as.data.frame() %>%
  drop_na(FCH4_F_gC, all_of(final_predictors))

numeric_predictors <- final_predictors[map_lgl(train_data[final_predictors], is.numeric)]
categorical_predictors <- setdiff(final_predictors, numeric_predictors)

numeric_predictors

## Training domain 
numeric_domain <- train_data %>%
  select(all_of(numeric_predictors)) %>%
  pivot_longer(everything(), names_to = "predictor") %>%
  group_by(predictor) %>%
  summarize(min = min(value),
            q25 = quantile(value, 0.25),
            median = median(value),
            q75 = quantile(value, 0.75),
            max = max(value))


numeric_domain
map(categorical_predictors, ~ count(train_data, .data[[.x]]))

## Reference condition
reference_row <- map(final_predictors, function(predictor) {
  x <- train_data[[predictor]]
  if (is.numeric(x)) {
    median(x)
  } else {
    factor(names(which.max(table(x))), levels = levels(x))
  }
}) %>%
  set_names(final_predictors) %>%
  as_tibble()

reference_row
predict(fch4_rf, newdata = reference_row)
 

## One at a time sensitivity
make_oat_grid <- function(predictor, n = 60) {
  x <- train_data[[predictor]]
  
  reference_row %>%
    select(-all_of(predictor)) %>%
    slice(rep(1, n)) %>%
    mutate(!!predictor := seq(min(x), max(x), length.out = n))
}

oat_predictions <- map_dfr(numeric_predictors, function(predictor) {
  grid <- make_oat_grid(predictor)
  tibble(varied_predictor = predictor,
         varied_value = grid[[predictor]],
         predicted_flux = predict(fch4_rf, newdata = grid))
})

ggplot(oat_predictions, aes(x = varied_value, y = predicted_flux)) +
  geom_line(linewidth = 1) +
  facet_wrap(~ varied_predictor, scales = "free_x") +
  labs(title = "One-at-a-time sensitivity curves",
       x = "Predictor value",
       y = "Predicted methane flux")


oat_sensitivity_summary <- oat_predictions %>%
  group_by(varied_predictor) %>%
  summarize(sensitivity_range = max(predicted_flux) - min(predicted_flux)) %>%
  arrange(desc(sensitivity_range))

oat_sensitivity_summary



## Yale-Myers Scenario

q_value <- function(predictor, probability) {
  quantile(train_data[[predictor]], probability, names = FALSE)
}

scenario_row <- function(name, temperature_q, evi_q, ecosystem, temp_shift = 0) {
  reference_row %>%
    mutate(scenario = name,
           TA_F = q_value("TA_F", temperature_q) + temp_shift,
           EVI = q_value("EVI", evi_q),
           IGBP_model = factor(ecosystem, levels = levels(train_data$IGBP_model)),
           .before = 1)
}

scenario_table <- bind_rows(
  scenario_row("cool, low-greenness wetland", 0.25, 0.25, "WET"),
  scenario_row("warm, high-greenness wetland", 0.75, 0.75, "WET"),
  scenario_row("Yale-Myers-like wetland month", 0.60, 0.75, "WET"),
  scenario_row("warm cropland", 0.75, 0.50, "CRO"),
  scenario_row("outside training stress test", 1.00, 1.00, "WET", temp_shift = 3)
)

scenario_table$predicted_flux <- predict(fch4_rf, newdata = scenario_table)

scenario_table %>%
  mutate(scenario = reorder(scenario, predicted_flux)) %>%
  ggplot(aes(x = scenario, y = predicted_flux)) +
  geom_col() +
  coord_flip() +
  labs(title = "Predicted methane flux under model scenarios",
       x = NULL,
       y = "Predicted methane flux")


## Training-range flags
inside_domain <- function(predictor, values) {
  x <- train_data[[predictor]]
  if (is.numeric(x)) {
    values >= min(x) & values <= max(x)
  } else {
    as.character(values) %in% unique(as.character(x))
  }
}

scenario_range_flags <- scenario_table %>%
  mutate(across(all_of(final_predictors),
                ~ inside_domain(cur_column(), .x),
                .names = "{.col}_ok")) %>%
  mutate(fully_inside_domain = if_all(ends_with("_ok"))) %>%
  select(scenario, predicted_flux, ends_with("_ok"), fully_inside_domain)

scenario_range_flags



## Two-way sensitivity 

two_way_pair <- numeric_predictors[1:2]
facet_predictor <- categorical_predictors[1]

make_two_way_grid <- function(x_predictor, y_predictor, facet_predictor, n = 40) {
  x <- train_data[[x_predictor]]
  y <- train_data[[y_predictor]]
  
  varied_grid <- crossing(
    !!x_predictor := seq(min(x), max(x), length.out = n),
    !!y_predictor := seq(min(y), max(y), length.out = n),
    !!facet_predictor := levels(train_data[[facet_predictor]])
  ) %>%
    mutate(!!facet_predictor := factor(.data[[facet_predictor]],
                                       levels = levels(train_data[[facet_predictor]])))
  
  reference_row %>%
    select(-all_of(c(x_predictor, y_predictor, facet_predictor))) %>%
    slice(rep(1, nrow(varied_grid))) %>%
    bind_cols(varied_grid)
}

two_way_predictions <- make_two_way_grid(two_way_pair[1], two_way_pair[2], facet_predictor)
two_way_predictions$predicted_flux <- predict(fch4_rf, newdata = two_way_predictions)

ggplot(two_way_predictions,
       aes(x = .data[[two_way_pair[1]]], y = .data[[two_way_pair[2]]], fill = predicted_flux)) +
  geom_raster() +
  facet_wrap(vars(.data[[facet_predictor]])) +
  scale_fill_viridis_c() +
  labs(title = "Two-way sensitivity of predicted methane flux",
       subtitle = paste(two_way_pair, collapse = " × "),
       fill = "Predicted flux")


# Compare sensitivity with importance
importance_table <- importance(fch4_rf) %>%
  as.data.frame() %>%
  rownames_to_column("predictor")

importance_table

oat_sensitivity_summary %>%
  left_join(importance_table, by = c("varied_predictor" = "predictor")) %>%
  ggplot(aes(x = sensitivity_range, y = `%IncMSE`, label = varied_predictor)) +
  geom_point(size = 3) +
  geom_text(vjust = -1, check_overlap = TRUE) +
  labs(title = "Sensitivity range compared with random forest importance",
       x = "Prediction range across one-at-a-time sensitivity curve",
       y = "%IncMSE")
