library(sf)
library(terra)
library(tidyverse)
library(ggplot2)
library(tidyterra)
library(rnaturalearth)

load("data/products/vector_basics.RDATA")
final_model_data <- read.csv("data/products/final_model_data_11_17_2026.csv")
#### GLWD combined-classes subset
# Mirrors wtd-extract.R: read the global raster(s), build buffers around the
# FluxNET CH4 sites, then crop/mask the rasters to those buffers.

glwd_dir <- "data/GLWD_v2_0_combined_classes_tif/GLWD_v2_0_combined_classes"
# buffer_m <- 500 # metres; same buffer used in wtd-extract.R
buffer_m <- 10000 # metres; same buffer used in wtd-extract.R

# Read all four GLWD rasters (area_ha_x10, area_pct, main_class_50pct,
# main_class) as a single multi-layer SpatRaster.
glwd_files <- list.files(glwd_dir, pattern = "\\.tif$", full.names = TRUE)
glwd_map <- terra::rast(glwd_files)

# Give the layers informative names based on the source filenames.
names(glwd_map) <- glwd_files %>%
  basename() %>%
  tools::file_path_sans_ext() %>%
  str_remove("^GLWD_v2_0_")

print(glwd_map)

#### Subset boundaries around the towers based on tower lat/lon

fluxnet_sites <- read.csv("data/FluxNet_Sites_2024.csv")

fluxnet_sites_located <- fluxnet_sites %>%
  filter(!is.na(LOCATION_LONG), !is.na(LOCATION_LAT)) %>%
  filter(FLUXNET.CH4 != "")

fluxnet_sites_sf <- st_as_sf(fluxnet_sites_located,
                             coords = c("LOCATION_LONG", "LOCATION_LAT"),
                             crs = 4326,
                             remove = FALSE)

# Subset GLWD data to the FluxNET CH4 sites.
buffers <- st_buffer(fluxnet_sites_sf, dist = buffer_m)
buffers_aligned <- st_transform(buffers, crs(glwd_map))
glwd_subset <- crop(glwd_map, vect(buffers_aligned), mask = TRUE)

# Plot the dominant-class layer with the site locations as a sanity check.
ggplot() +
  geom_sf(data= world, fill = "gray95", color = "white") +
  geom_spatraster(data = glwd_subset[["main_class"]]) +
  geom_sf(data = fluxnet_sites_sf, size = 0.5, color = "black") +
  scale_fill_continuous(na.value = "transparent") +
  theme_minimal()

out_file <- "data/GLWD_v2_0_combined_classes_subset.tif"
writeRaster(glwd_subset,
            out_file,
            datatype = "INT1U",
            NAflag = 255,
            overwrite = TRUE)

message("Saved subset to: ", out_file)

glwd_values <- terra::extract(glwd_subset, vect(fluxnet_sites_sf), bind=TRUE) %>% as.data.frame()

model_data_with_glwd <- final_model_data %>% 
  left_join(
    select(glwd_values, c(SITE_ID, area_ha_x10, area_pct, main_class_50pct, main_class)),
    join_by(SITE == SITE_ID)
  ) %>%
  rename(
    area_ha_x10_glwd = area_ha_x10,
    area_pct_glwd = area_pct,
    main_class_50pct_glwd = main_class_50pct,
    main_class_glwd = main_class
  )

write_csv(model_data_with_glwd, "data/products/final_model_data_12_3_2026.csv")