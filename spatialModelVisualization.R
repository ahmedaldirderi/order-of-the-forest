library(randomForest)
library(terra)
library(tidyverse)
library(tidyterra)

# 1. Load the model and list its spatial needs
model_file <- "data/products/order_of_the_forest_glwd_2026.rdata"
load(model_file)


model_vars <- attr(terms(fch4_rf), "term.labels")
model_vars

# Which model predictors can actually be mapped with the data we have?
# The remaining predictors are held at their training median so the model can
# still be used for prediction.
mappable_vars <- c(
  "TA_F",
  "season_s",
  "season_c",
  "soil_nitrogen",
  "main_class_glwd",
  
)

mappability <- tibble(
  variable = model_vars,
  mappable = variable %in% mappable_vars,
  source = case_when(
    variable == "TA_F" ~ "ERA5 monthly mean temperature (2018)",
    variable == "season_s" ~ "derived from calendar month",
    variable == "season_c" ~ "derived from calendar month",
    variable == "soil_nitrogen" ~ "GlobalSoil_grids.tif",
    variable == "main_class_glwd" ~ "GLWD v2.0 main class",
    variable == "GPP" ~ "fixed at training median (no NOLA GPP raster)",
    variable == "gsw_water50_10km" ~ "fixed at training median (no NOLA GSW raster)",
    TRUE ~ "not mapped"
  )
)

mappability

stopifnot(all(model_vars %in% mappability$variable))
stopifnot(all(setdiff(model_vars, mappable_vars) %in% c("GPP", "gsw_water50_10km")))

# 2. Build the NOLA prediction grid
nola_boundary_file <- "data/NOLA_Tower_bounding/NOLA_Towers_Bounding.shp"
stopifnot(file.exists(nola_boundary_file))

nola_boundary <- vect(nola_boundary_file)

# Use the GLWD grid (~460 m) as the common prediction grid.
glwd_main <- rast(
  "data/GLWD_v2_0_combined_classes_tif/GLWD_v2_0_combined_classes/GLWD_v2_0_main_class.tif"
)

nola_grid <- crop(glwd_main, nola_boundary, snap = "out")
nola_grid

plot(nola_grid, main = "NOLA prediction grid (GLWD main class)")
lines(nola_boundary)

# 3. Prepare the mappable predictor layers

# ERA5 monthly air temperature for 2018
era5_tmean <- rast("data/products/era5_tmean_monthly.tif")
ta_2018 <- era5_tmean[[grepl("2018", names(era5_tmean))]]

ta_nola <- crop(ta_2018, nola_grid, snap = "out") %>%
  resample(nola_grid, method = "bilinear")
names(ta_nola) <- month.abb

plot(ta_nola[[c(1, 7)]], main = "NOLA air temperature (Jan and Jul 2018)")

# Soil nitrogen
soil_nitrogen_all <- rast("data/GlobalSoil_grids.tif")[["Nitrogen"]]

soil_nitrogen <- crop(soil_nitrogen_all, nola_grid, snap = "out") %>%
  resample(nola_grid, method = "bilinear")
names(soil_nitrogen) <- "soil_nitrogen"

# Fill soil NAs (water/urban pixels) with the NOLA mean so every valid GLWD
# class can be predicted.
soil_mean <- global(soil_nitrogen, "mean", na.rm = TRUE)[1, 1]
soil_nitrogen <- ifel(is.na(soil_nitrogen), soil_mean, soil_nitrogen)

plot(soil_nitrogen, main = "NOLA soil nitrogen")

# GLWD main wetland class
main_class_glwd <- crop(glwd_main, nola_grid, snap = "out") %>%
  resample(nola_grid, method = "near")
names(main_class_glwd) <- "main_class_glwd"

# GLWD classes that never appear in the training data (e.g., 6, 7 and 27 around
# NOLA) become NA when converted to the model's factor levels below.
plot(main_class_glwd, main = "NOLA GLWD main class")

# 4. Values for model predictors that cannot be mapped here
gpp_ref <- median(train$GPP, na.rm = TRUE)
gsw_ref <- median(train$gsw_water50_10km, na.rm = TRUE)

tibble(
  predictor = c("GPP", "gsw_water50_10km"),
  fixed_value = c(gpp_ref, gsw_ref),
  reason = "held at training median (no NOLA raster available)"
)

# 5. Predict monthly flux density
predict_month <- function(m) {
  newdata <- data.frame(
    TA_F = as.vector(values(ta_nola[[m]], mat = FALSE)),
    gsw_water50_10km = gsw_ref,
    GPP = gpp_ref,
    season_s = sin(2 * pi * (m - 7) / 12),
    season_c = cos(2 * pi * (m - 7) / 12),
    soil_nitrogen = as.vector(values(soil_nitrogen, mat = FALSE)),
    main_class_glwd = factor(
      as.character(values(main_class_glwd, mat = FALSE)),
      levels = levels(train$main_class_glwd)
    )
  )

  # Keep the model's predictor order.
  newdata <- newdata[, model_vars, drop = FALSE]

  complete <- complete.cases(newdata)
  pred <- rep(NA_real_, nrow(newdata))
  pred[complete] <- predict(fch4_rf, newdata[complete, , drop = FALSE])

  out <- nola_grid
  values(out) <- pred
  names(out) <- month.abb[m]
  out
}

flux <- rast(lapply(1:12, predict_month))
names(flux) <- month.abb
units(flux) <- "g C m-2 month-1"

# Mask to the NOLA boundary for display.
flux <- mask(flux, nola_boundary)

plot(flux, main = "Predicted NOLA methane flux (g C m-2 month-1)")
lines(nola_boundary)

# Annual flux density (sum of the 12 monthly flux densities).
annual_flux <- sum(flux, na.rm = TRUE)
names(annual_flux) <- "annual_flux"
units(annual_flux) <- "g C m-2 yr-1"

plot(annual_flux, main = "Predicted annual NOLA methane flux (g C m-2 yr-1)")
lines(nola_boundary)

# A faceted ggplot version of the monthly maps.
ggplot() +
  geom_spatraster(data = flux) +
  geom_spatvector(data = nola_boundary, fill = NA, color = "black") +
  facet_wrap(~lyr, ncol = 4) +
  scale_fill_viridis_c(na.value = "transparent") +
  labs(
    title = "Predicted NOLA wetland methane flux, 2018",
    fill = expression(g~C~m^-2~month^-1)
  ) +
  theme_minimal()

# 6. Optional rough wetland-area budget
# The model predicts flux per m2 of wetland. GLWD area_pct is used only to
# estimate the wetland fraction of each cell; it is not a model predictor.
area_pct_all <- rast(
  "data/GLWD_v2_0_combined_classes_tif/GLWD_v2_0_combined_classes/GLWD_v2_0_area_pct.tif"
)

area_pct <- crop(area_pct_all, nola_grid, snap = "out") %>%
  resample(nola_grid, method = "near")

wetland_fraction <- area_pct / 100
cell_area_m2 <- cellSize(nola_grid, unit = "m")
wetland_area_m2 <- mask(cell_area_m2 * wetland_fraction, nola_boundary)

emissions_g_c <- flux * wetland_area_m2
names(emissions_g_c) <- month.abb

monthly_budget <- tibble(
  month = factor(month.abb, levels = month.abb),
  mean_flux_g_c_m2 = global(flux, "mean", na.rm = TRUE)[, 1],
  wetland_area_km2 = global(wetland_area_m2, "sum", na.rm = TRUE)[, 1] / 1e6,
  emissions_tg_ch4 = global(emissions_g_c, "sum", na.rm = TRUE)[, 1] / 1e12 * (16 / 12)
)

monthly_budget

annual_budget_tg_ch4 <- sum(monthly_budget$emissions_tg_ch4)
annual_budget_tg_ch4

monthly_budget %>%
  pivot_longer(-month) %>%
  ggplot(aes(x = month, y = value, group = name)) +
  geom_line() +
  geom_point() +
  facet_wrap(~name, ncol = 1, scales = "free_y") +
  labs(
    title = "NOLA wetland methane budget, 2018",
    x = NULL,
    y = NULL
  )
