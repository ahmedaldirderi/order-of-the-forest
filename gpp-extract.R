library(terra)
library(sf)
library(tidyverse)

#### MODIS GPP subset (MOD17A2HGF.061, 8-day, 500 m, 2006-2018)
# Mirrors glwd-extract.R / wtd-extract.R: crop the product to the NOLA tower
# bounding box, but here the source is ~1200 HDF4 granules (9.4 GB), so the
# script is written to touch as little of each granule as possible.
#
# Speed notes (measured on this machine, 598 granules):
#   windowed crop + per-date GeoTIFF .....  15 s
#   crop only (no write) .................   8 s
#   full-granule read then crop ..........  ~2.3 min  (don't do this)
# Do NOT use mclapply()/fork parallelism with terra + GDAL: it deadlocks.
#
# The archive holds two MODIS tiles, h10v05 (30-40 N) and h10v06 (20-30 N).
# The tower bbox tops out at 29.984 N, so only h10v06 is needed: 598 of 1196
# granules, 1.9 of 9.4 GB. Tiles are detected from the bbox, not hard-coded.

src_dir <- "data/MOD17A2HGF_061-20261210_211808"
out_dir <- "data/MOD17A2HGF_NOLA_subset"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Crop to the exact rotated polygon instead of its bounding rectangle?
mask_to_polygon <- FALSE

#### AOI in the MODIS sinusoidal grid

towers <- st_read("data/NOLA_Tower_bounding/NOLA_Towers_Bounding.shp", quiet = TRUE)

# Projection used by the MOD17 SIN grid (same as the granule's CRS).
modis_crs <- "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs"
aoi_sin <- st_transform(st_as_sfc(st_bbox(towers)), modis_crs)
aoi_ext <- ext(st_bbox(aoi_sin))

#### Keep only the tiles that intersect the AOI

all_hdf <- list.files(src_dir, pattern = "^MOD17A2HGF\\..*[.]hdf$", full.names = TRUE)
tile_of <- str_extract(basename(all_hdf), "h\\d{2}v\\d{2}")
tiles <- unique(tile_of)

# NB: qualify terra::intersect -- lubridate/dplyr mask base::intersect.
tiles_keep <- tiles[vapply(tiles, function(tl) {
  f <- all_hdf[which(tile_of == tl)[1]]
  !is.null(terra::intersect(ext(rast(f)), aoi_ext))
}, logical(1))]

hdf <- sort(all_hdf[tile_of %in% tiles_keep])
message(sprintf(
  "Using %d of %d granules (%.1f of %.1f GB); tiles: %s",
  length(hdf), length(all_hdf),
  sum(file.size(hdf)) / 1e9, sum(file.size(all_hdf)) / 1e9,
  paste(tiles_keep, collapse = ", ")
))

#### Value handling
# GPP/PsnNet scale: 1e-4 kg C/m2/8 days. Codes 32761-32767 are not valid data:
#   32767 uncomputed/off-projection, 32766 water, 32765 barren,
#   32764 snow/ice, 32763 permanent wetland/marsh, 32762 urban, 32761 unclassified.
# Note: MOD17 does not compute GPP over permanent wetlands (32763), which is
# common in this AOI -- masked pixels are real gaps, not missing granules.

scale_factor <- 1e-4
fill_lo <- 32761
fill_hi <- 32767

process_granule <- function(f) {
  # rast() reads the 3 HDF4 subdatasets: Gpp_500m, PsnNet_500m, Psn_QC_500m.
  w <- crop(rast(f), aoi_ext, snap = "out") # windowed read: 147 x 202 px

  # terra applies the HDF scale factor; rescale defensively if it did not.
  if (global(w[[1]], "max", na.rm = TRUE)[1, 1] > 10) {
    w[[1]] <- w[[1]] * scale_factor
    w[[2]] <- w[[2]] * scale_factor
  }
  names(w) <- c("GPP", "PsnNet", "Psn_QC")

  # Mask every "no GPP" fill code in the continuous layers (QC kept raw).
  for (lyr in c("GPP", "PsnNet")) {
    code <- round(w[[lyr]] / scale_factor)
    code[is.na(code)] <- -1
    w[[lyr]][code >= fill_lo & code <= fill_hi] <- NA
  }

  if (mask_to_polygon) {
    w <- mask(w, vect(aoi_sin))
  }

  # Filename day-of-year A2006001 -> 2006-01-01, composite runs 8 days.
  start <- as.Date(str_extract(basename(f), "(?<=\\.A)\\d{7}"), format = "%Y%j")
  path <- file.path(out_dir, sprintf("MOD17A2HGF_NOLA_%s.tif", format(start, "%Y%m%d")))

  writeRaster(
    w, path,
    overwrite = TRUE,
    datatype = "FLT4S",
    gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2")
  )

  data.frame(
    granule = basename(f),
    start = start,
    end = start + 7,
    ncell = ncell(w),
    path = path
  )
}

granules_index <- do.call(rbind, lapply(hdf, process_granule))

out_index <- file.path(out_dir, "index.csv")
write_csv(granules_index, out_index)

message(sprintf(
  "Wrote %d per-date GeoTIFFs (%.1f MB) + %s",
  nrow(granules_index),
  sum(file.size(granules_index$path)) / 1e6,
  out_index
))

#### Optional: collapse to a single time-series file
# s <- rast(granules_index$path)  # virtual stack, 598 files x 3 bands
# writeRaster(s, file.path(out_dir, "MOD17A2HGF_NOLA_stack.nc"),
#             filetype = "NetCDF", overwrite = TRUE)
