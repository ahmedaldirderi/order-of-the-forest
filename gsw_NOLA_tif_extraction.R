library(terra)

area  <- project(vect("data/NOLA_Tower_bounding/NOLA_Towers_Bounding.shp"), "EPSG:4326")   # match the tiles' CRS
tiles <- list.files("/Users/arianealmeida/Library/CloudStorage/GoogleDrive-aripatrus@gmail.com/My\ Drive/Student\ Hub/YSE\ Fall\ 2026/EDS730/data/raw/GSW", pattern = "^occurrence_.*\\.tif$", full.names = TRUE)

occ <- crop(vrt(tiles), area, mask = TRUE)   # mask = TRUE blanks pixels outside the polygon
occ[occ > 100] <- NA                         # values above 100 mean "no observations"

writeRaster(occ, "data/GSW_tif/gsw_occurrence_area.tif", overwrite = TRUE)
plot(occ); lines(area)