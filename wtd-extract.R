library(sf)
library(terra)
library(tidyverse)
library(ggplot2)
library(rnaturalearth)
library(zoo)
library(lubridate)
library(tidyterra)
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
  mutate(site_group = if_else(FLUXNET.CH4 != "",
                              "CH4 site",
                              "Other FLUXNET site"))

fluxnet_sites_sf <- st_as_sf(fluxnet_sites_located,
                             coords = c("LOCATION_LONG", "LOCATION_LAT"),
                             crs = 4326,
                             remove = FALSE)


# subsetting wtd data to only fluxnet sites
# buffers <- st_buffer(fluxnet_sites_sf, dist = 25000) # 25km buffer
buffers <- st_buffer(fluxnet_sites_sf, dist = 500) # 500m buffer
buffers_aligned <- st_transform(buffers, crs(wtd_map))
r_subset <- crop(wtd_map, vect(buffers_aligned), mask = TRUE)

# plotting wtd data with fluxnet sites
ggplot() +
  geom_sf(data= world, fill = "gray95", color = "white") +
  geom_sf(data = fluxnet_ch4_with_context, aes(color = continent), size = 1.8) +
  geom_spatraster(data = r_subset)+
  scale_fill_continuous(na.value = "transparent") + 
  theme(
    plot.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt")
  )

# extracting wtd data to frame

wtd_values <- terra::extract(r_subset, vect(fluxnet_sites_sf), bind=TRUE) %>% as.data.frame()

model_data_with_wtd <- model_data %>% 
  left_join(
    select(wtd_values, c(SITE_ID, globgm.wtd.ss)),
    join_by(SITE == SITE_ID)
  ) %>%
  select(-c(row_id)) %>%
  rename(wtd = globgm.wtd.ss)

# # exploring wtd data
# model_data_with_wtd %>%
#   ggplot(aes(x= wtd, FCH4_F_gC)) +
#   geom_point()

# writeRaster(r_subset, "data/products/globgm-wtd-subset-25km.tif", overwrite = TRUE)
writeRaster(r_subset, "data/products/globgm-wtd-subset-500m.tif", overwrite = TRUE)
format(Sys.Date(), "%d_%m_%Y")
filename <- paste0("data/products/model_with_wtd_", format(Sys.Date(), "%d_%m_%Y"), ".RDATA")
save(model_data_with_wtd, file = filename)
