# ModelWars_Mini.R
# Tries every combination of 1 or 2 variables from each ecological group, finds the most promising models quickly, scores those fully, and shows
# the 20 best.

# install.packages(c("tidyverse", "randomForest", "gt"))

library(tidyverse)
library(randomForest)
library(gt)
library(parallel)   # comes with R, nothing to install


# Load the data ----

data <- read_csv("data/processed/all_variables_tried.csv")

# text columns become categories
data <- data %>% mutate(across(where(is.character), as.factor))

# soil moisture: total water in the top 28 cm (mm), from layer 1 (0-7 cm) and layer 2 (7-28 cm)
data$soil_moisture_0_28cm <- data$swvl1_10km * 70 + data$swvl2_10km * 210

# soil temperature of the top layer (0-7 cm)
data$soil_temp_0_7cm <- data$stl1_C_10km


# The ecological groups ----
# Every model takes 1 or 2 variables from every group.
# Season (season_c + season_s) counts as one variable. Water buffers are 0.5 km; soil temperature
# and moisture (ERA5-Land) are 10 km, the smallest ERA5 radius we have.

ecosystem  <- c("IGBP_fixed_model", "site_group", "site_class")
climate    <- c("TA_F", "season_c + season_s", "koppen", "climate_mat")
vegetation <- c("EVI", "GPP")
water      <- c("gsw_water50_0.5km", "globgm_wtd_0.5km")
soil       <- c("soil_temp_0_7cm", "soil_moisture_0_28cm", "soil_carbon", "soil_nitrogen")

# every way to pick 1 or 2 variables from each group
ecosystem_picks  <- c(ecosystem,  combn(ecosystem,  2, paste, collapse = " + "))
climate_picks    <- c(climate,    combn(climate,    2, paste, collapse = " + "))
vegetation_picks <- c(vegetation, combn(vegetation, 2, paste, collapse = " + "))
water_picks      <- c(water,      combn(water,      2, paste, collapse = " + "))
soil_picks       <- c(soil,       combn(soil,       2, paste, collapse = " + "))

combos <- expand.grid(ecosystem = ecosystem_picks, climate = climate_picks, vegetation = vegetation_picks,
                      water = water_picks, soil = soil_picks, stringsAsFactors = FALSE)
cat("Models to train:", nrow(combos), "\n")


# Using every core ----
# A laptop has several processor cores, but R normally uses only one. mclapply() runs
# the same code on several cores at once, each core training different models, so
# everything finishes several times faster. It works like a for loop: the code inside
# function(i) { ... } runs once for every i, and the results come back as a list.
# On Windows mclapply() can only use one core, so there it simply runs one at a time.
cores <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 1)   # all cores but one
cat("Using", cores, "cores\n")


# Step 1: quick score for every model ----
# The sites are split into 5 groups; each group is predicted by a forest trained
# on the other 4 (50 trees). Fast, and good enough to find the best candidates.
# (No progress is printed while the cores work; this step takes the longest.)

set.seed(2026)
all_sites <- unique(data$SITE)
site_fold <- setNames(rep(1:5, length.out = length(all_sites)), sample(all_sites))

start <- Sys.time()

quick <- mclapply(1:nrow(combos), function(i) {
  
  variables <- unlist(strsplit(paste(combos[i, ], collapse = " + "), " + ", fixed = TRUE))
  formula   <- reformulate(variables, response = "FCH4_F_gC")
  mtry      <- max(1, floor(length(variables) / 3))
  
  model_data <- data[complete.cases(data[, c("FCH4_F_gC", variables)]), ]
  fold       <- site_fold[as.character(model_data$SITE)]
  
  predicted <- rep(NA, nrow(model_data))
  for (k in 1:5) {
    test <- fold == k
    set.seed(1)
    forest <- randomForest(formula, data = model_data[!test, ], ntree = 50, mtry = mtry)
    predicted[test] <- predict(forest, model_data[test, ])
  }
  
  data.frame(model      = paste(variables, collapse = " + "),
             quick_rmse = sqrt(mean((predicted - model_data$FCH4_F_gC)^2)))
  
}, mc.cores = cores)

quick <- bind_rows(quick)
cat("Step 1 done in", round(as.numeric(difftime(Sys.time(), start, units = "mins"))), "minutes\n")


# Step 2: full score for the 50 best ----
# Leave one site out (100 trees) and one random 80/20 split, with every metric.
# Also runs on every core, one model per core.

best50 <- head(arrange(quick, quick_rmse), 50)

results <- mclapply(1:nrow(best50), function(i) {
  
  variables <- unlist(strsplit(best50$model[i], " + ", fixed = TRUE))
  formula   <- reformulate(variables, response = "FCH4_F_gC")
  mtry      <- max(1, floor(length(variables) / 3))
  
  model_data <- data[complete.cases(data[, c("FCH4_F_gC", variables)]), ]
  observed   <- model_data$FCH4_F_gC
  
  # leave one site out
  predicted <- rep(NA, nrow(model_data))
  for (site in unique(model_data$SITE)) {
    test <- model_data$SITE == site
    set.seed(1)
    forest <- randomForest(formula, data = model_data[!test, ], ntree = 100, mtry = mtry)
    predicted[test] <- predict(forest, model_data[test, ])
  }
  
  # one random 80/20 split
  set.seed(1)
  test_rows <- sample(nrow(model_data), round(0.2 * nrow(model_data)))
  forest <- randomForest(formula, data = model_data[-test_rows, ], ntree = 100, mtry = mtry)
  split_predicted <- predict(forest, model_data[test_rows, ])
  split_observed  <- observed[test_rows]
  
  # metrics
  n  <- length(observed)
  p  <- length(variables)
  r  <- cor(observed, predicted)
  r2 <- r^2
  
  # RMSE of each left-out site on its own, then the average over sites
  # (every site counts equally, however many months it has)
  site_rmse <- tapply((predicted - observed)^2, model_data$SITE, function(x) sqrt(mean(x)))
  
  data.frame(
    model       = paste(variables, collapse = " + "),
    variables   = p,
    sites       = length(unique(model_data$SITE)),
    rows        = n,
    loso_rmse   = sqrt(mean((predicted - observed)^2)),
    loso_mean_rmse = mean(site_rmse, na.rm = TRUE),
    loso_mae    = mean(abs(predicted - observed)),
    loso_r2     = r2,
    loso_adj_r2 = 1 - (1 - r2) * (n - 1) / (n - p - 1),
    loso_bias   = mean(predicted - observed),
    loso_nse    = 1 - sum((predicted - observed)^2) / sum((observed - mean(observed))^2),
    loso_kge    = 1 - sqrt((r - 1)^2 + (sd(predicted) / sd(observed) - 1)^2 + (mean(predicted) / mean(observed) - 1)^2),
    split_rmse  = sqrt(mean((split_predicted - split_observed)^2)),
    split_r2    = cor(split_observed, split_predicted)^2
  )
  
}, mc.cores = cores)

results <- bind_rows(results)
cat("All done in", round(as.numeric(difftime(Sys.time(), start, units = "mins"))), "minutes\n")


# Table of the 20 best models ----

top20 <- results %>%
  arrange(loso_rmse) %>%
  head(20) %>%
  mutate(rank = row_number(), .before = 1)

# the variables go in the last column, wrapped onto several lines, so the table fits
# the screen; if it is still wider than the window, it scrolls sideways
table <- top20 %>%
  relocate(model, .after = last_col()) %>%
  gt() %>%
  tab_header(title = "Top 20 random forest models",
             subtitle = "Sorted by leave-one-site-out RMSE (lower is better). Water buffers 0.5 km, soil temperature and moisture 10 km.") %>%
  tab_spanner(label = "Leave one site out",
              columns = c(loso_rmse, loso_mean_rmse, loso_mae, loso_r2, loso_adj_r2, loso_bias, loso_nse, loso_kge)) %>%
  tab_spanner(label = "Random 80/20 split", columns = c(split_rmse, split_r2)) %>%
  cols_label(rank = "#", model = "variables", variables = "n vars",
             loso_rmse = "RMSE", loso_mean_rmse = "mean site RMSE", loso_mae = "MAE", loso_r2 = "R2", loso_adj_r2 = "adj. R2",
             loso_bias = "bias", loso_nse = "NSE", loso_kge = "KGE",
             split_rmse = "RMSE", split_r2 = "R2") %>%
  fmt_number(columns = c(loso_rmse, loso_mean_rmse, loso_mae, loso_r2, loso_adj_r2, loso_bias, loso_nse, loso_kge,
                         split_rmse, split_r2), decimals = 3) %>%
  cols_width(model ~ px(320)) %>%
  opt_row_striping() %>%
  tab_style(style = cell_fill(color = "#e8f5e9"), locations = cells_body(rows = 1)) %>%
  tab_options(table.font.size = px(12), container.width = pct(100), container.overflow.x = TRUE) %>%
  tab_source_note("RMSE = error over all left-out months pooled; mean site RMSE = each left-out site's RMSE, averaged over sites.") %>%
  tab_source_note("Models with GPP use 71 sites (no MODIS GPP at UK-LBT and US-ORv); the others use up to 73.")

table
gtsave(table, "data/products/mini_top20.html")