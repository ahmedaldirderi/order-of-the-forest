library(terra)

area  <- project(vect("order-of-the-forest/data/NOLA_Tower_bounding/NOLA_Towers_Bounding.shp"), "EPSG:4326")   # match the tiles' CRS
tiles <- list.files("/Users/arianealmeida/Library/CloudStorage/GoogleDrive-aripatrus@gmail.com/My Drive/Student Hub/YSE Fall 2026/EDS730/data/raw/GSW",
                    pattern = "^occurrence_.*\\.tif$", full.names = TRUE)

occ <- crop(vrt(tiles), area, mask = TRUE)   # mask = TRUE blanks pixels outside the polygon
occ[occ > 100] <- NA                         # values above 100 mean "no observations"

water50 <- occ >= 50                         # 1 = water at least half the time, 0 = not
names(water50) <- "gsw_water50"

writeRaster(water50, "order-of-the-forest/data/GSW_tif/gsw_water50_area.tif", datatype = "INT1U", overwrite = TRUE)
plot(water50); lines(area)