library(terra)
library(tidyverse)

# NOLA box and 0.05-degree grid
nola_boundary <- vect("order-of-the-forest/data/NOLA_Tower_bounding/NOLA_Towers_Bounding.shp") %>%
  project("EPSG:4326")

nola_grid     <- rast(ext(nola_boundary), resolution = 0.05, crs = "EPSG:4326")
nola_fraction <- rasterize(nola_boundary, nola_grid, cover = TRUE)
nola_grid     <- mask(rasterize(nola_boundary, nola_grid), nola_fraction)

# WAD2M cropped, layers named YYYY-MM
wad2m_all <- rast("data/WAD2M_wetlands_2000-2020_025deg_Ver2.0.nc") %>%
  crop(ext(-91, -89.5, 29, 30.5))
names(wad2m_all) <- format(time(wad2m_all), "%Y-%m")

years  <- as.integer(substr(names(wad2m_all), 1, 4))
months <- as.integer(substr(names(wad2m_all), 6, 7))

to_nola_grid <- function(r) {
  r %>%
    resample(nola_grid, method = "bilinear") %>%
    clamp(lower = 0, upper = 1, values = TRUE) %>%
    mask(nola_grid)
}

# 2000-2020 climatology fills gaps in single years
wad2m_climatology <- tapp(wad2m_all, index = months, fun = mean, na.rm = TRUE)

# one file per year, 2006-2018
for (y in 2006:2018) {
  wad2m <- cover(wad2m_all[[years == y]], wad2m_climatology) %>% to_nola_grid()
  names(wad2m) <- month.abb
  writeRaster(wad2m, paste0("order-of-the-forest/data/WAD2M_NOLA_tif/wad2m_nola_", y, ".tif"), overwrite = TRUE)
}

# 2006-2018 monthly average
keep <- years %in% 2006:2018
wad2m_avg_0618 <- tapp(wad2m_all[[keep]], index = months[keep], fun = mean, na.rm = TRUE) %>%
  to_nola_grid()
names(wad2m_avg_0618) <- month.abb
writeRaster(wad2m_avg_0618, "order-of-the-forest/data/WAD2M_NOLA_tif/wad2m_nola_avg_2006-2018.tif", overwrite = TRUE)

# cell area inside the box (m2); check it matches the box area (km2)
cell_area_m2 <- (cellSize(nola_grid, unit = "m") * nola_fraction) %>% mask(nola_grid)
c(grid_km2 = global(cell_area_m2, "sum", na.rm = TRUE)[1, 1] / 1e6,
  boundary_km2 = expanse(nola_boundary, unit = "km"))

plot(wad2m_avg_0618[[c(1, 4, 7, 10)]])