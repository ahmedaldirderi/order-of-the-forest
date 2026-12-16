library(terra)

# study area box
area <- project(vect("order-of-the-forest/data/NOLA_Tower_bounding/NOLA_Towers_Bounding.shp"), "EPSG:4326")

# JRC yearly water maps (0 = no data, 1 = not water, 2 = seasonal water, 3 = permanent water)
base  <- "https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GSWE/YearlyClassification/LATEST/tiles"
tiles <- c("0000160000-0000320000", "0000200000-0000320000")   # the two 10-degree tiles covering the box
dir.create("order-of-the-forest/data/GSW_yearly_tif", showWarnings = FALSE)

# read each year from the server, crop to the box + 11 km, save
for (y in 2006:2018) {
  r <- vrt(sprintf("/vsicurl/%s/yearlyClassification%d/yearlyClassification%d-%s.tif", base, y, y, tiles))
  r <- crop(r, buffer(area, 11000))
  writeRaster(r, sprintf("order-of-the-forest/data/GSW_yearly_tif/gsw_yearly_class_%d.tif", y), datatype = "INT1U", overwrite = TRUE)
}

# compare 2006 and 2018
classes <- data.frame(value = 0:3, class = c("No data", "Not water", "Seasonal water", "Permanent water"))
cols    <- c("grey80", "#f2efe6", "#9ecae1", "#08519c")

par(mfrow = c(1, 2))
for (y in c(2006, 2018)) {
  r <- rast(sprintf("order-of-the-forest/data/GSW_yearly_tif/gsw_yearly_class_%d.tif", y))
  levels(r) <- classes                       # show class names in the legend
  plot(r, col = cols, main = y); lines(area, lwd = 2)
}
par(mfrow = c(1, 1))

# map comparing January and July 2006 and 2018 
library(terra)
library(tidyverse)
library(tidyterra)

options(timeout = 300)   # give the server longer to answer

# study area box and the two 10-degree JRC tiles that cover it
area  <- project(vect("order-of-the-forest/data/NOLA_Tower_bounding/NOLA_Towers_Bounding.shp"), "EPSG:4326")
tiles <- c("0000160000-0000320000", "0000200000-0000320000")

# JRC monthly water maps (0 = no data, 1 = not water, 2 = water)
monthly_base <- "https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GSWE/MonthlyHistory/LATEST/tiles"
dir.create("order-of-the-forest/data/GSW_monthly_tif", showWarnings = FALSE)

# download each month of 2006 and 2018, crop to the box + 11 km, save
for (y in c(2006, 2018)) {
  for (mo in 1:12) {
    m <- sprintf("%d_%02d", y, mo)                                  # e.g. "2006_01"
    r <- vrt(sprintf("/vsicurl/%s/%d/%s/%s-%s.tif", monthly_base, y, m, m, tiles))
    r <- crop(r, buffer(area, 11000))
    writeRaster(r, sprintf("order-of-the-forest/data/GSW_monthly_tif/gsw_monthly_%s.tif", m),
                datatype = "INT1U", overwrite = TRUE)
  }
  message(y, " done")
}

# January and July, cut to the study box; water = 1, not water or no data = 0
water <- rast(lapply(c("2006_01", "2006_07", "2018_01", "2018_07"), function(m) {
  r <- rast(sprintf("order-of-the-forest/data/GSW_monthly_tif/gsw_monthly_%s.tif", m))
  mask(crop(r, area), area) == 2
}))
water <- as.int(water)
names(water) <- c("January 2006", "July 2006", "January 2018", "July 2018")
levels(water) <- rep(list(data.frame(id = 0:1, class = c("Not water", "Water"))), nlyr(water))

# FLUXNET-CH4 towers inside the box
sites  <- read.csv("data/FluxNet_Sites_2024.csv") %>% filter(FLUXNET.CH4 != "")
towers <- vect(sites, geom = c("LOCATION_LONG", "LOCATION_LAT"), crs = "EPSG:4326")
towers <- towers[is.related(towers, area, "intersects")]

# January and July, cut to the study box; water = 1, not water or no data = 0
water <- rast(lapply(c("2006_01", "2006_07", "2018_01", "2018_07"), function(m) {
  r <- rast(sprintf("order-of-the-forest/data/GSW_monthly_tif/gsw_monthly_%s.tif", m))
  as.int(mask(crop(r, area), area) == 2)
}))
names(water) <- c("January 2006", "July 2006", "January 2018", "July 2018")

# map
p <- ggplot() +
  geom_spatraster(data = water, maxcell = 2e6) +
  facet_wrap(~lyr, ncol = 2) +
  scale_fill_gradient(low = "#efe9dc", high = "#1f5f8b", limits = c(0, 1), breaks = c(0, 1),
                      labels = c("Not water", "Water"), na.value = "transparent",
                      guide = guide_legend(), name = NULL) +
  geom_spatvector(data = area, fill = NA, colour = "grey20", linewidth = 0.6) +
  geom_spatvector(data = towers, colour = "#d7301f", size = 1.5) +
  coord_sf(expand = FALSE) +
  theme_minimal() +
  theme(legend.position = "bottom", panel.grid = element_blank(),
        axis.text = element_blank(), axis.title = element_blank(),
        strip.text = element_text(face = "bold", size = 11))

p
ggsave("order-of-the-forest/data/gsw_jan_jul_2006_2018.png", p, width = 14, height = 14, dpi = 300, bg = "white")
