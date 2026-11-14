library(sf)
library(terra)
library(tidyverse)
library(ggplot2)
library(rnaturalearth)
library(zoo)
library(lubridate)
source("utility.R")


load("data/products/model_12_11_2026.RDATA")
load("data/products/vector_basics.RDATA")
wtd_map <- terra::rast("data/globgm-wtd-ss.tif")

#### subset boundaries around the towers based on towers lat and long. 

plot(wtd_map)

fluxnet_sites <- read.csv("data/FluxNet_Sites_2024.csv")

fluxnet_sites_located <- fluxnet_sites %>%
  filter(!is.na(LOCATION_LONG), !is.na(LOCATION_LAT)) %>%
  filter(FLUXNET.CH4 != "") %>%
  # mutate(site_group = if_else(FLUXNET.CH4 != "",
  #                             "CH4 site",
  #                             "Other FLUXNET site"))

fluxnet_sites_sf <- st_as_sf(fluxnet_sites_located,
                             coords = c("LOCATION_LONG", "LOCATION_LAT"),
                             crs = 4326,
                             remove = FALSE)

plot(fluxnet_sites_sf)


buffers <- st_buffer(fluxnet_sites_sf, dist = 25000)

# 3. Reproject the vector buffers to match the raster's exact CRS
# (Transforming the polygons avoids resampling/altering your original raster pixels)
buffers_aligned <- st_transform(buffers, crs(wtd_map))

# 4. Crop to the outer bounding box and mask everything outside the 25 km circles to NA
r_subset <- crop(wtd_map, vect(buffers_aligned), mask = TRUE)
plot(r_subset)
plot(fluxnet_sites_sf)


# 5. Save the result as a new GeoTIFF
writeRaster(r_subset, "path/to/subset_25km.tif", overwrite = TRUE)