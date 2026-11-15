# ModelWars_Master.R
# Tests every option for improving the methane model, then examines the final model with
# every check the prof could run using ONLY the model, train and test.
#
# Outline (open RStudio's outline pane with Ctrl/Cmd + Shift + O):
#   1 Setup        packages and every setting
#   2 Data         one table, `dat`, with every predictor that is available
#   3 Machinery    metrics and cross-validation
#   4 Passes       one question per pass, in order: ecosystem label and site clusters -> air and soil
#                  temperature -> climate/vegetation -> soil -> hydrology -> unusual sites,
#                  then every combination of variables, then a leaderboard
#   5 Exam         the final model, tested only from fch4_rf, train and test
#   6 Leaderboard table   every model and metric in one formatted table
#
# Rules: inside a pass every model uses the same rows and folds; the first model is the
# reference; any model that would leave fewer than 70 sites is dropped.
# Run from your EDS730 working directory (the folder that contains data/).

# 1 Setup ----

## 1.1 Packages ----
suppressPackageStartupMessages({
  library(tidyverse)
  library(randomForest)
  library(zoo)
  library(parallel)
})
options(dplyr.summarise.inform = FALSE, width = 220)
print_all <- function(x) print(as_tibble(x), n = Inf, width = Inf)

## 1.2 Settings ----

### 1.2.1 What to run ----
RUN_PASSES <- c("ecosystem", "site_class", "clusters", "temperature", "soil_temp", "climate", "soil", "wad2m", "fan_wtd",
                "swg", "soil_moisture", "unusual_sites", "combinations")
RUN_EXAM   <- TRUE

### 1.2.2 Models ----
# the workshop's final model; the ecosystem and temperature passes start from it
BASE_TERMS <- c("TA_F", "EVI", "IGBP_model")
# reference for every pass: the class model, "class (reference)" in every table
REF_TERMS  <- BASE_TERMS
# E2 = the class model + MAT; tested in 4.2.1 and examined in section 5
E2_TERMS   <- c("IGBP_model", "EVI", "climate_mat", "TA_F")
# the model examined in section 5; set it after reading the leaderboard
FINAL_TERMS <- E2_TERMS

### 1.2.3 Validation ----
MIN_SITES <- 70     # every model tested must keep at least this many sites
N_REPS    <- 20     # repeated random 80/20 splits
NTREE     <- 300    # trees per forest while comparing
N_CORES   <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 2)

### 1.2.4 Files ----
STATIC_FILE      <- "data/products/methane_model_data.RDATA"  # saved by DataIntegration.R
CORRECTIONS_FILE <- "data/igbp_standard_corrections.csv"      # written by section 2.3.1 (your vetted corrections)
CH4_META_FILE    <- NA     # FLUXNET-CH4 metadata csv; NA = find the csv in CH4_META_DIR that has SITE_ID and SITE_CLASSIFICATION
CH4_META_DIR     <- "data/raw"
WAD2M_NC         <- "data/WAD2M_wetlands_2000-2020_025deg_Ver2.0.nc"  # global monthly inundated fraction (2.4.1)
WAD2M_VAR        <- NA     # NA = detect the inundated-fraction variable in the file
FAN_FILE         <- "data/processed/fan_wtd_site_monthly.csv"  # your Fan et al. extraction (SITE, month, WTD_*_m)
FAN_LOCAL_DIR    <- NA     # only used to re-extract Fan: folder of *_WTD_monthlymeans.nc; NA reads them remotely
ERA5_FILE        <- "data/processed/ERA5_Land/PASS_ERA5_11_site_monthly.csv"  # your ERA5-Land extraction (2.4.4)
SWG_DIR          <- "data/raw"   # folder holding SOIL-WATERGRIDS_<year>.nc
SWG_YEARS        <- 2006:2014
BUFFER_KM        <- c(5, 10, 25)
CACHE_DIR        <- "data/processed"   # extractions are cached here
REEXTRACT        <- FALSE              # TRUE redoes the cached extractions
EXAM_RDATA       <- NA     # e.g. "GROUPNAME_2026.RDATA" to examine a saved submission instead
LEADERBOARD_HTML <- "data/products/leaderboard.html"   # section 6 writes the full record here
SCREEN_ROWS_IN_TABLE <- Inf  # rows of the combination screen in the HTML (Inf = all)
SAVE_SUBMISSION  <- NA     # e.g. "GROUPNAME_2026.RDATA" to save fch4_rf, train, test after the exam

### 1.2.5 Combination search (section 4.7) ----
MAX_GROUPS      <- 3               # most variable groups in one model (groups are listed in 4.7.1)
# rough counts and times with 10 cores: 3 groups ~6,800 models (~20 min); 4 groups ~47,000
# (~2-3 h); 5 groups ~236,000 (~14 h). Raising it reuses every combination already screened.
FORCE_GROUPS    <- character(0)    # groups every model must include, e.g. c("ecosystem", "air_temp")
INCLUDE_FLAGGED <- FALSE           # TRUE also tries NEE (tower-only) and latitude/longitude (site identifiers)
SCREEN_FOLDS    <- 5               # site-grouped folds used to screen every combination
SCREEN_NTREE    <- 100             # trees per forest while screening
MAX_COMBOS      <- 60000           # safety stop; the count is printed before anything runs
TOP_N           <- 15              # best combinations re-scored with the full validation

### 1.2.6 Site clusters (section 2.3.3) ----
CLUSTER_CSV        <- "data/products/site_clusters.csv"       # your clusters: SITE, cluster (see 2.3.3)
CLUSTER_RDATA      <- "data/products/model_12_11_2026.RDATA"  # your model_data; reruns your method if the csv is missing
CLUSTER_K          <- 6                                       # your elbow choice
# predictor-only version: each site's average of these, all with course rasters for mapping
# (TERRA temperature and precipitation, MODIS EVI, GlobalClimate MAT/MAP, Elevation)
CLUSTER_VARS       <- c("TA_F", "P_F", "EVI", "climate_mat", "climate_map", "elevation_m")
SHOW_CLUSTER_PLOTS <- TRUE    # elbow and cluster plots for the predictor version (needs factoextra)

STANDARD_IGBP <- c("ENF", "EBF", "DNF", "DBF", "MF", "CSH", "OSH", "WSA", "SAV",
                   "GRA", "WET", "CRO", "URB", "CVM", "SNO", "BSV", "WAT")

# 2 Data ----

## 2.1 Class table ----
# classes with fewer than 3 sites become "Other" (the workshop rule); NA stays NA
collapse_levels <- function(x, site, min_sites = 3) {
  keep <- tibble(x, site) %>% filter(!is.na(x)) %>% distinct() %>% count(x) %>%
    filter(n >= min_sites) %>% pull(x)
  factor(if_else(is.na(x), NA_character_, if_else(x %in% keep, x, "Other")))
}
wet_flag <- function(igbp) factor(if_else(igbp == "WET", "wetland", "not wetland"),
                                  levels = c("not wetland", "wetland"))

load("data/RANDOMFOREST_DATASET.RDATA")   # creates `fluxnet`

dat <- ungroup(fluxnet) %>%
  mutate(IGBP = as.character(IGBP),
         year = as.integer(format(as.Date(as.yearmon(YearMon)), "%Y")),
         month = as.integer(format(as.Date(as.yearmon(YearMon)), "%m")),
         country = substr(SITE, 1, 2),
         # hemisphere-aware season: phase 7 = mid-summer everywhere
         phase_month = if_else(LOCATION_LAT >= 0, month, ((month + 5L) %% 12L) + 1L),
         season_c = cos(2 * pi * (phase_month - 7) / 12),
         season_s = sin(2 * pi * (phase_month - 7) / 12),
         abs_lat = abs(LOCATION_LAT),
         IGBP_model = collapse_levels(IGBP, SITE),
         is_wet = wet_flag(IGBP))

site_coords <- dat %>% group_by(SITE) %>%
  summarise(lon = ((first(LOCATION_LONG) + 180) %% 360) - 180, lat = first(LOCATION_LAT))

## 2.2 Static site rasters ----
static_cols <- c("climate_mat", "climate_map", "climate_tmin", "climate_tmax",
                 "soil_ph", "soil_nitrogen", "soil_bulk_density", "elevation_m")
if (file.exists(STATIC_FILE)) {
  e <- new.env()
  load(STATIC_FILE, envir = e)
  st <- e$methane_model_data %>% ungroup() %>% group_by(SITE_ID) %>%
    summarise(across(any_of(static_cols), ~ first(.x))) %>% rename(SITE = SITE_ID)
  dat <- left_join(dat, st, by = "SITE")
  if (all(c("climate_tmax", "climate_tmin") %in% names(dat))) {
    dat <- mutate(dat, temp_range = climate_tmax - climate_tmin)   # site-level temperature seasonality
  }
}

## 2.3 Ecosystem labels ----

### 2.3.1 Corrected IGBP (17 standard codes only) ----
# Corrections vetted by the group (Nov 2026). A site is relabeled only where a documented source
# describes cover that contradicts its original label's definition; flux never decides a label.
# Every other site keeps its original IGBP. Running this section writes the table below to
# CORRECTIONS_FILE (the old file, if different, is kept once as a .bak copy).
igbp_corrections <- tribble(
  ~SITE,    ~IGBP_original, ~IGBP_fixed, ~source_url, ~source_says,
  "NZ-Kop", "EBF", "WET", "https://portal.tern.org.au/metadata/135a7c5c-2f84-401a-8f1d-8ba02da080a5 ; https://doi.org/10.5194/bg-14-4563-2017",
  "Raised peat bog dominated by wire rush (Empodisma), sedges and low manuka; not a >2 m forest with >60% cover (EBF).",
  "US-MAC", "WET", "GRA", "https://ameriflux.lbl.gov/sites/siteinfo/US-MAC",
  "AmeriFlux describes the site as improved pasture; no permanent water, so WET does not fit.",
  "SE-Deg", "GRA", "WET", "https://fluxnet.org/sites/siteinfo/SE-Deg ; https://sweden.icos-cp.eu/degero",
  "FLUXNET: mixed acid mire; ICOS: nutrient-poor fen, growing-season water table 10-25 cm below the surface.",
  "US-Uaf", "ENF", "OSH", "https://ameriflux.lbl.gov/sites/siteinfo/US-Uaf",
  "AmeriFlux: open black spruce on discontinuous permafrost; open stand judged below ENF's >60% tree cover.")
stopifnot(all(igbp_corrections$IGBP_fixed %in% STANDARD_IGBP))

# check the original labels still match the class table before applying anything
orig <- distinct(dat, SITE, IGBP)
chk <- left_join(igbp_corrections, orig, by = "SITE")
if (any(is.na(chk$IGBP))) cat("NOTE: not in the class table, ignored:", paste(chk$SITE[is.na(chk$IGBP)], collapse = ", "), "\n")
if (any(!is.na(chk$IGBP) & chk$IGBP != chk$IGBP_original)) {
  cat("WARNING: original IGBP differs from the table for:", paste(chk$SITE[!is.na(chk$IGBP) & chk$IGBP != chk$IGBP_original], collapse = ", "), "\n")
}

# save (overwrites CORRECTIONS_FILE; a different earlier version is kept once as .bak)
dir.create(dirname(CORRECTIONS_FILE), recursive = TRUE, showWarnings = FALSE)
if (file.exists(CORRECTIONS_FILE)) {
  old <- tryCatch(read.csv(CORRECTIONS_FILE, colClasses = "character"), error = function(e) NULL)
  same <- !is.null(old) && identical(names(old), names(igbp_corrections)) &&
    isTRUE(all.equal(as.data.frame(old), as.data.frame(igbp_corrections), check.attributes = FALSE))
  bak <- paste0(CORRECTIONS_FILE, ".bak")
  if (!same && !file.exists(bak)) { file.copy(CORRECTIONS_FILE, bak); cat("Previous worksheet kept as", bak, "\n") }
}
write.csv(igbp_corrections, CORRECTIONS_FILE, row.names = FALSE)

dat <- dat %>%
  left_join(select(igbp_corrections, SITE, IGBP_new = IGBP_fixed), by = "SITE") %>%
  mutate(IGBP_fixed = coalesce(IGBP_new, IGBP)) %>% select(-IGBP_new) %>%
  mutate(IGBP_fixed_model = collapse_levels(IGBP_fixed, SITE), is_wet_fixed = wet_flag(IGBP_fixed))
cat("\n==== Corrected IGBP (saved to", CORRECTIONS_FILE, ") ====\n")
distinct(dat, SITE, IGBP, IGBP_fixed) %>% filter(IGBP != IGBP_fixed) %>% print_all()
cat("Sites per class after correction (classes under 3 sites become Other in IGBP_fixed_model):\n")
distinct(dat, SITE, IGBP_fixed) %>% count(IGBP_fixed, name = "sites") %>% arrange(desc(sites)) %>% print_all()

### 2.3.2 FLUXNET-CH4 site classification ----
# SITE_CLASSIFICATION from the FLUXNET-CH4 metadata (Bog, Fen, Marsh, Swamp, Wet tundra, Salt marsh,
# Mangrove, Rice, Lake, Drained, Upland): a methane-oriented class that IGBP lacks (IGBP lumps bogs,
# marshes and rice together, and calls some wetlands EBF, GRA or ENF). Labels come from the metadata
# only, never from flux. Three versions:
#   site_class  the raw classes; classes with fewer than 3 sites become "Other" (workshop rule)
#   site_group  classes merged by mechanism: Peatland (bog, fen), Marsh_swamp, Coastal (salt marsh,
#               mangrove), Wet_tundra, Rice, Drained, Upland, Lake; groups under 3 sites -> "Other"
#   site_wet    natural wetland (bog, fen, marsh, swamp, wet tundra, salt marsh, mangrove) vs not
find_ch4_meta <- function() {
  if (!is.na(CH4_META_FILE)) return(if (file.exists(CH4_META_FILE)) CH4_META_FILE else NA_character_)
  if (!dir.exists(CH4_META_DIR)) return(NA_character_)
  files <- list.files(CH4_META_DIR, pattern = "\\.csv$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  files <- files[!grepl("__MACOSX|/\\._|_(HH|HR|DD|WW|MM)_", files)]
  for (f in files) {
    hdr <- tryCatch(names(read.csv(f, nrows = 1, check.names = FALSE)), error = function(e) character(0))
    if (all(c("SITE_ID", "SITE_CLASSIFICATION") %in% hdr)) return(f)
  }
  NA_character_
}
meta_path <- find_ch4_meta()
if (is.na(meta_path)) {
  cat("\nFLUXNET-CH4 metadata: no csv with SITE_ID and SITE_CLASSIFICATION found in",
      if (is.na(CH4_META_FILE)) CH4_META_DIR else CH4_META_FILE, "- site-class models will be skipped\n")
} else {
  meta <- read.csv(meta_path, colClasses = "character", check.names = FALSE) %>%
    transmute(SITE = trimws(SITE_ID), SITE_CLASSIFICATION = na_if(trimws(SITE_CLASSIFICATION), "")) %>%
    filter(!is.na(SITE_CLASSIFICATION)) %>% distinct(SITE, .keep_all = TRUE)
  dat <- dat %>%
    left_join(meta, by = "SITE") %>%
    mutate(site_group_raw = case_when(
      SITE_CLASSIFICATION %in% c("Bog", "Fen")              ~ "Peatland",
      SITE_CLASSIFICATION %in% c("Marsh", "Swamp")          ~ "Marsh_swamp",
      SITE_CLASSIFICATION %in% c("Salt marsh", "Mangrove")  ~ "Coastal",
      SITE_CLASSIFICATION == "Wet tundra"                   ~ "Wet_tundra",
      !is.na(SITE_CLASSIFICATION)                           ~ SITE_CLASSIFICATION),
      site_class = collapse_levels(SITE_CLASSIFICATION, SITE),
      site_group = collapse_levels(site_group_raw, SITE),
      site_wet = factor(case_when(
        SITE_CLASSIFICATION %in% c("Bog", "Fen", "Marsh", "Swamp", "Wet tundra", "Salt marsh", "Mangrove") ~ "wetland",
        !is.na(SITE_CLASSIFICATION) ~ "not wetland"), levels = c("not wetland", "wetland")))
  sc <- distinct(dat, SITE, IGBP, SITE_CLASSIFICATION, site_group)
  cat("\n==== FLUXNET-CH4 site classification (", meta_path, ") ====\n",
      "sites matched: ", sum(!is.na(sc$SITE_CLASSIFICATION)), " of ", nrow(sc), "\n", sep = "")
  if (any(is.na(sc$SITE_CLASSIFICATION))) cat("not in the metadata:", paste(sc$SITE[is.na(sc$SITE_CLASSIFICATION)], collapse = ", "), "\n")
  cat("Sites per class and the group it goes into:\n")
  sc %>% count(SITE_CLASSIFICATION, site_group, name = "sites") %>% arrange(desc(sites)) %>% print_all()
  cat("IGBP (rows) against SITE_CLASSIFICATION (columns):\n")
  print(table(sc$IGBP, sc$SITE_CLASSIFICATION, useNA = "ifany"))
}

### 2.3.3 Site clusters (k-means) ----
# Reference: https://www.datanovia.com/learn/machine-learning/clustering/kmeans
# cluster_yours: your clusters as you made them. Add this line to your cluster script, after
#   cluster_sub is created, so the master uses exactly your assignments:
#     write.csv(cluster_sub, "data/products/site_clusters.csv", row.names = FALSE)
#   Without that file, your method is rerun here on CLUSTER_RDATA: first row of each site, every
#   column except YearMon, IGBP, IGBP_model and row_id, k = CLUSTER_K, nstart = 25, seed 123.
#   A rerun can come out slightly different from your script's run, which drew other random
#   numbers (fviz_nbclust) before its kmeans.
# cluster_pred: the same k-means on each site's average of CLUSTER_VARS over all its months,
#   without the methane flux.
# In both, clusters with fewer than 3 sites become "Other" (the workshop rule for IGBP); the
# tables below show the result.
cluster_kmeans <- function(x) {
  set.seed(123)
  paste0("C", kmeans(scale(x), centers = CLUSTER_K, nstart = 25)$cluster)
}
cl_inputs <- NULL
if (file.exists(CLUSTER_RDATA)) {
  e <- new.env(); load(CLUSTER_RDATA, envir = e)
  cl_inputs <- e$model_data %>% ungroup() %>% distinct(SITE, .keep_all = TRUE) %>%
    select(-any_of(c("YearMon", "IGBP", "IGBP_model", "row_id")))
  cat("\nYour clustering uses:", paste(setdiff(names(cl_inputs), "SITE"), collapse = ", "), "\n")
  if (any(str_detect(names(cl_inputs), "FCH4"))) {
    cat("WARNING: these include the methane flux, the variable being predicted. Each site's cluster\n",
        "then carries its own flux, which makes held-out-site scores look better than they really are.\n", sep = "")
  }
}
yours <- if (file.exists(CLUSTER_CSV)) {
  read.csv(CLUSTER_CSV, colClasses = "character") %>% transmute(SITE, cl = paste0("C", cluster))
} else if (!is.null(cl_inputs)) {
  tibble(SITE = cl_inputs$SITE, cl = cluster_kmeans(select(cl_inputs, -SITE)))
}
if (!is.null(yours)) {
  cat("cluster_yours comes from:", if (file.exists(CLUSTER_CSV)) CLUSTER_CSV else "a rerun of your method", "\n")
  dat <- left_join(dat, transmute(distinct(yours, SITE, .keep_all = TRUE), SITE, cluster_yours = cl), by = "SITE")
}
site_means <- dat %>% group_by(SITE) %>%
  summarise(across(all_of(intersect(CLUSTER_VARS, names(dat))), ~ mean(.x, na.rm = TRUE))) %>%
  filter(if_all(-SITE, is.finite))
dat <- left_join(dat, tibble(SITE = site_means$SITE, cluster_pred = cluster_kmeans(select(site_means, -SITE))),
                 by = "SITE")
for (v in intersect(c("cluster_yours", "cluster_pred"), names(dat))) {
  dat[[v]] <- collapse_levels(dat[[v]], dat$SITE)
  st <- distinct(dat, SITE, IGBP, cl = .data[[v]])
  cat("\n==== ", v, " (k = ", CLUSTER_K, "): sites per cluster by IGBP class ====\n", sep = "")
  print(table(cluster = st$cl, IGBP = st$IGBP, useNA = "ifany"))
}
if (SHOW_CLUSTER_PLOTS && requireNamespace("factoextra", quietly = TRUE)) {
  site_scaled <- site_means %>% column_to_rownames("SITE") %>% scale()
  print(factoextra::fviz_nbclust(site_scaled, kmeans, method = "wss") +
          geom_vline(xintercept = CLUSTER_K, linetype = 2) + labs(subtitle = "predictor clusters"))
  set.seed(123)
  print(factoextra::fviz_cluster(kmeans(site_scaled, centers = CLUSTER_K, nstart = 25), data = site_scaled,
                                 palette = "jco", ellipse.type = "euclid", star.plot = TRUE,
                                 repel = TRUE, ggtheme = theme_minimal()))
}

## 2.4 Hydrology ----

# reads one month of a gridded variable for a block of cells, returned as [lon, lat]
LON_NAMES <- c("lon", "longitude", "x"); LAT_NAMES <- c("lat", "latitude", "y")
read_block <- function(nc, variable, ix, iy, t_index = 1) {
  dn <- vapply(nc$var[[variable]]$dim, function(d) d$name, character(1))
  is_lon <- tolower(dn) %in% LON_NAMES; is_lat <- tolower(dn) %in% LAT_NAMES
  start <- rep(1, length(dn)); count <- rep(1, length(dn))
  start[is_lon] <- min(ix); count[is_lon] <- max(ix) - min(ix) + 1
  start[is_lat] <- min(iy); count[is_lat] <- max(iy) - min(iy) + 1
  start[!(is_lon | is_lat)] <- t_index
  x <- ncdf4::ncvar_get(nc, variable, start = start, count = count, collapse_degen = FALSE)
  x <- aperm(x, c(which(is_lon), which(is_lat), which(!(is_lon | is_lat))))
  matrix(x, nrow = count[is_lon], ncol = count[is_lat])
}
haversine_km <- function(lon1, lat1, lon2, lat2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  6371.0088 * 2 * atan2(sqrt(a), sqrt(1 - a))
}
# grid cells within the largest buffer around each tower (at least 1.5 grid cells wide, so the
# nearest cell is always found even on a coarse grid)
cells_near <- function(glon, glat, rmax = max(BUFFER_KM)) {
  step <- 1.5 * max(median(abs(diff(glon))), median(abs(diff(glat))))
  map_dfr(seq_len(nrow(site_coords)), function(s) {
    sc <- site_coords[s, ]
    ix <- which(abs(glon - sc$lon) <= max(step, rmax / (111.32 * max(cos(sc$lat * pi / 180), 0.05))))
    iy <- which(abs(glat - sc$lat) <= max(step, rmax / 110.574))
    if (length(ix) == 0 || length(iy) == 0) return(tibble())
    expand.grid(ix = ix, iy = iy) %>% as_tibble() %>%
      mutate(SITE = sc$SITE, dist_km = haversine_km(sc$lon, sc$lat, glon[ix], glat[iy]))
  })
}
# mean of the valid cells within r km (nearest cell when none fall inside)
buffer_means <- function(vals, dist) {
  out <- c(nearest = vals[which.min(dist)])
  for (r in BUFFER_KM) {
    sel <- dist <= r
    if (!any(sel)) sel <- dist == min(dist)
    out[paste0(r, "km")] <- if (all(is.na(vals[sel]))) NA_real_ else mean(vals[sel], na.rm = TRUE)
  }
  out
}
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

### 2.4.1 WAD2M inundated fraction ----
# WAD2M gives, for each 0.25-degree cell and month, the fraction of the cell's area that is
# inundated wetland. A 5 km buffer is much smaller than a cell (~28 km), so the buffer value is
# area-weighted: the buffer is covered with points 0.5 km apart, each standing for the same
# ground area, and each point takes the fraction of the cell it falls in. Their average is the
# inundated share of the buffer, with every cell weighted by how much of its area lies inside the
# buffer. Inundated area (km2) is that share times pi * r^2; for a fixed radius it carries the same
# information, so only the share enters the models. Points on cells with no data (e.g. sea) are
# left out; wad2m_valid_<r>km in the cache is the share of the buffer that had data.
wad2m_cache <- file.path(CACHE_DIR, "wad2m_site_monthly.csv")

# reads a NetCDF time axis ("days/hours/months/years since ...") as year and month
decode_nc_time <- function(vals, units) {
  m <- regmatches(units, regexec("^\\s*(\\w+) since (\\d{4})-(\\d{1,2})-(\\d{1,2})", units))[[1]]
  if (length(m) == 0) stop("Cannot read the time units: ", units)
  origin <- as.Date(sprintf("%s-%s-%s", m[3], m[4], m[5]))
  ym <- switch(tolower(m[2]),
               days = as.yearmon(origin + vals), hours = as.yearmon(origin + vals / 24),
               seconds = as.yearmon(origin + vals / 86400),
               months = as.yearmon(origin) + round(vals) / 12, years = as.yearmon(origin) + vals,
               stop("Unknown time unit: ", m[2]))
  tibble(t_index = seq_along(vals), year = as.integer(format(as.Date(ym), "%Y")),
         month = as.integer(format(as.Date(ym), "%m")))
}
# points 0.5 km apart covering a circle of radius r km (equal ground area each)
buffer_points <- function(r, step = 0.5) {
  g <- seq(-r, r, by = step); o <- expand.grid(dx = g, dy = g)
  o[o$dx^2 + o$dy^2 <= r^2, ]
}
# for every tower and radius: the grid cell under each buffer point (one row per point, so a cell
# counts in proportion to how much of its area lies inside the buffer)
buffer_index <- function(glon, glat) {
  lon_wrap <- function(x) if (max(glon) > 180) x %% 360 else ((x + 180) %% 360) - 180
  to_index <- function(x, g) round((x - g[1]) / (g[2] - g[1])) + 1
  map(setNames(seq_len(nrow(site_coords)), site_coords$SITE), function(i) {
    sc <- site_coords[i, ]
    map(setNames(BUFFER_KM, paste0(BUFFER_KM, "km")), function(r) {
      o <- buffer_points(r)
      tibble(ix = to_index(lon_wrap(sc$lon + o$dx / (111.32 * cos(sc$lat * pi / 180))), glon),
             iy = to_index(sc$lat + o$dy / 110.574, glat)) %>%
        filter(between(ix, 1, length(glon)), between(iy, 1, length(glat)))
    })
  })
}
# area-weighted mean of one gridded variable over each buffer of one tower, for one time step;
# clean() turns invalid values into NA, and those points are left out ("valid" = share kept)
buffer_values <- function(nc, var, idx, t_index, clean) {
  box <- bind_rows(idx)
  if (nrow(box) == 0) return(NULL)
  blk <- read_block(nc, var, box$ix, box$iy, t_index)
  map(idx, function(p) {
    v <- clean(blk[cbind(p$ix - min(box$ix) + 1, p$iy - min(box$iy) + 1)])
    c(mean = if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE), valid = mean(!is.na(v)))
  })
}

if (any(c("wad2m", "combinations") %in% RUN_PASSES) && file.exists(WAD2M_NC) &&
    (REEXTRACT || !file.exists(wad2m_cache)) && requireNamespace("ncdf4", quietly = TRUE)) {
  nc <- ncdf4::nc_open(WAD2M_NC)
  var <- if (!is.na(WAD2M_VAR)) WAD2M_VAR else {
    three_d <- names(nc$var)[vapply(nc$var, function(v) length(v$dim) == 3, logical(1))]
    c(three_d[tolower(three_d) %in% c("fw", "wad2m_fw", "wetland_fraction")], three_d)[1]
  }
  dn <- vapply(nc$var[[var]]$dim, function(d) d$name, character(1))
  lon_dim <- dn[tolower(dn) %in% LON_NAMES]; lat_dim <- dn[tolower(dn) %in% LAT_NAMES]
  time_dim <- setdiff(dn, c(lon_dim, lat_dim))
  glon <- nc$dim[[lon_dim]]$vals; glat <- nc$dim[[lat_dim]]$vals
  times <- decode_nc_time(nc$dim[[time_dim]]$vals, nc$dim[[time_dim]]$units)
  cat("\nWAD2M variable:", var, "|", ncdf4::ncatt_get(nc, var, "long_name")$value,
      "| units:", ncdf4::ncatt_get(nc, var, "units")$value,
      "\nmonths:", sprintf("%d-%02d", times$year[1], times$month[1]), "to",
      sprintf("%d-%02d", last(times$year), last(times$month)), "| grid step:", abs(glon[2] - glon[1]), "degrees\n")
  idx_all <- buffer_index(glon, glat)
  needed <- dat %>% distinct(SITE, year, month) %>% left_join(times, by = c("year", "month")) %>% filter(!is.na(t_index))
  clean_frac <- function(v) { v[!is.finite(v) | v < 0 | v > 1] <- NA_real_; v }
  wad2m <- map_dfr(seq_len(nrow(needed)), function(k) {
    b <- buffer_values(nc, var, idx_all[[needed$SITE[k]]], needed$t_index[k], clean_frac)
    if (is.null(b)) return(tibble())
    tibble(SITE = needed$SITE[k], year = needed$year[k], month = needed$month[k],
           !!!setNames(map(b, "mean"), paste0("WAD2M_", names(b))),
           !!!setNames(map(b, "valid"), paste0("wad2m_valid_", names(b))))
  })
  ncdf4::nc_close(nc)
  write.csv(wad2m, wad2m_cache, row.names = FALSE)
}
if (file.exists(wad2m_cache)) {
  dat <- left_join(dat, read.csv(wad2m_cache) %>% select(SITE, year, month, starts_with("WAD2M_")),
                   by = c("SITE", "year", "month"))
  for (r in BUFFER_KM) {
    v <- paste0("WAD2M_", r, "km")
    if (!v %in% names(dat)) next
    dat[[paste0("WAD2M_between_", r, "km")]] <- ave(dat[[v]], dat$SITE, FUN = function(x) mean(x, na.rm = TRUE))
    dat[[paste0("WAD2M_between_", r, "km")]][is.nan(dat[[paste0("WAD2M_between_", r, "km")]])] <- NA_real_
    dat[[paste0("WAD2M_within_", r, "km")]] <- dat[[v]] - dat[[paste0("WAD2M_between_", r, "km")]]
    if ("climate_mat" %in% names(dat)) dat[[paste0("WAD2M_x_MAT_", r, "km")]] <- dat[[v]] * dat$climate_mat
  }
}

### 2.4.2 Fan et al. water table depth (12-month climatology) ----
fan_cache <- FAN_FILE
if ("fan_wtd" %in% RUN_PASSES && (REEXTRACT || !file.exists(fan_cache)) &&
    requireNamespace("ncdf4", quietly = TRUE)) {
  urls <- if (!is.na(FAN_LOCAL_DIR)) {
    list.files(FAN_LOCAL_DIR, pattern = "WTD_monthlymeans\\.nc$", full.names = TRUE, ignore.case = TRUE)
  } else tryCatch({
    up <- xml2::xml_attr(xml2::xml_find_all(xml2::read_xml(
      "http://thredds-gfnl.usc.es/thredds/catalog/GLOBALWTDFTP/monthlymeans/catalog.xml"),
      ".//*[local-name()='dataset'][@urlPath]"), "urlPath")
    up <- unique(up[str_detect(up, regex("WTD_monthlymeans\\.nc$", ignore_case = TRUE))])
    paste0("http://thredds-gfnl.usc.es/thredds/dodsC/", str_remove(up, "^/"))
  }, error = function(e) character(0))
  fan <- map_dfr(urls, function(u) {
    nc <- tryCatch(ncdf4::nc_open(u), error = function(e) NULL)
    if (is.null(nc)) return(tibble())
    on.exit(ncdf4::nc_close(nc))
    glon <- nc$dim$lon$vals; glat <- nc$dim$lat$vals
    cells <- cells_near(glon, glat)
    map_dfr(unique(cells$SITE), function(s) {
      cs <- filter(cells, SITE == s)
      mask <- read_block(nc, "mask", cs$ix, cs$iy)[cbind(cs$ix - min(cs$ix) + 1, cs$iy - min(cs$iy) + 1)]
      cs <- cs[which(mask == 1), ]
      if (nrow(cs) == 0) return(tibble())
      map_dfr(1:12, function(m) {
        blk <- read_block(nc, "WTD", cs$ix, cs$iy, m)
        v <- -blk[cbind(cs$ix - min(cs$ix) + 1, cs$iy - min(cs$iy) + 1)]   # stored negative; flip to depth
        v[!is.finite(v)] <- NA_real_; v[abs(v) < 1e-10] <- 0
        b <- buffer_means(v, cs$dist_km)
        tibble(SITE = s, month = m, region = basename(u), nearest_km = min(cs$dist_km),
               WTD_nearest_m = b[["nearest"]], !!!setNames(as.list(b[-1]), paste0("WTD_", names(b)[-1], "_m")))
      })
    })
  })
  if (nrow(fan) > 0) {
    fan <- fan %>% group_by(SITE) %>% filter(nearest_km == min(nearest_km)) %>%   # overlapping regions: closest wins
      filter(region == first(region)) %>% ungroup() %>% select(-region, -nearest_km)
    write.csv(fan, fan_cache, row.names = FALSE)
  }
}
if (file.exists(fan_cache)) {
  dat <- left_join(dat, read.csv(fan_cache) %>%
                     select(SITE, month, any_of(c("WTD_nearest_m", paste0("WTD_", BUFFER_KM, "km_m")))),
                   by = c("SITE", "month"))
}

### 2.4.3 SOIL-WATERGRIDS saturation and water table ----
# Annual files (1970-2014), 12 monthly layers each, read for SWG_YEARS. Same area-weighted 5, 10 and
# 25 km buffers as WAD2M. Sl_0_30, Sl_30_60, Sl_60_100 = soil water saturation (0-1) by depth;
# WTDH, WTDL = water table depth. Two forms enter the data:
#   <var>_<r>km      the average for that calendar month over SWG_YEARS, so every methane month has a
#                    value, including 2015-2018, which SOIL-WATERGRIDS does not cover
#   <var>_<r>km_obs  the value for the actual month, only for methane months inside SWG_YEARS
swg_cache <- file.path(CACHE_DIR, "swg_site_monthly.csv")
swg_vars <- c("Sl_0_30", "Sl_30_60", "Sl_60_100", "WTDH", "WTDL")
clean_swg <- function(v, var) {
  if (startsWith(var, "Sl_")) v[!is.finite(v) | v < 0 | v > 1] <- NA_real_
  else v[!is.finite(v) | v %in% c(-1, -2, 100)] <- NA_real_
  v
}
if (any(c("swg", "combinations") %in% RUN_PASSES) && (REEXTRACT || !file.exists(swg_cache)) &&
    requireNamespace("ncdf4", quietly = TRUE)) {
  files <- list.files(SWG_DIR, pattern = "^SOIL-WATERGRIDS_[0-9]{4}\\.nc$", recursive = TRUE, full.names = TRUE)
  files <- files[as.integer(str_extract(basename(files), "[0-9]{4}")) %in% SWG_YEARS]
  files <- files[!duplicated(basename(files))]
  if (length(files) == 0) {
    cat("\nSOIL-WATERGRIDS: no SOIL-WATERGRIDS_<year>.nc for", min(SWG_YEARS), "to", max(SWG_YEARS), "in", SWG_DIR, "\n")
  } else {
    nc0 <- ncdf4::nc_open(files[1])
    dn <- vapply(nc0$var[[intersect(swg_vars, names(nc0$var))[1]]]$dim, function(d) d$name, character(1))
    glon <- nc0$dim[[dn[tolower(dn) %in% LON_NAMES]]]$vals; glat <- nc0$dim[[dn[tolower(dn) %in% LAT_NAMES]]]$vals
    ncdf4::nc_close(nc0)
    idx_all <- buffer_index(glon, glat)
    swg <- map_dfr(files, function(f) {
      yy <- as.integer(str_extract(basename(f), "[0-9]{4}"))
      message("SOIL-WATERGRIDS: ", yy)
      nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
      vars <- intersect(swg_vars, names(nc$var))
      map_dfr(names(idx_all), function(s) map_dfr(1:12, function(m) {   # layer m = calendar month m
        out <- tibble(SITE = s, year = yy, month = m)
        for (v in vars) {
          b <- buffer_values(nc, v, idx_all[[s]], m, function(x) clean_swg(x, v))
          if (!is.null(b)) for (r in names(b)) out[[paste0(v, "_", r)]] <- b[[r]][["mean"]]
        }
        out
      }))
    })
    write.csv(swg, swg_cache, row.names = FALSE)
  }
}
if (file.exists(swg_cache)) {
  swg <- read.csv(swg_cache)
  swg_cols <- setdiff(names(swg), c("SITE", "year", "month"))
  swg_clim <- swg %>% group_by(SITE, month) %>% summarise(across(all_of(swg_cols), ~ mean(.x, na.rm = TRUE))) %>%
    ungroup() %>% mutate(across(all_of(swg_cols), ~ replace(.x, is.nan(.x), NA)))
  dat <- dat %>%
    left_join(swg_clim, by = c("SITE", "month")) %>%
    left_join(rename_with(swg, ~ paste0(.x, "_obs"), all_of(swg_cols)), by = c("SITE", "year", "month"))
}

### 2.4.4 ERA5-Land soil temperature and moisture ----
# Monthly means of hourly ERA5-Land, averaged over the grid cells within 10 and 25 km of each
# tower. Layers 1-4 = 0-7, 7-28, 28-100 and 100-289 cm. stl = soil temperature (deg C),
# swvl = volumetric soil water (m3/m3).

#### Extraction (commented out) ----
# WARNING: THIS TOOK ABOUT 1.5 HOURS. You already have its output (ERA5_FILE), which the join
# below reads. Only rerun it if that file is lost or you need new sites, months or radii.
# It needs Python through reticulate and your CDS API key saved as CDSAPI_KEY in ~/.Renviron.
# It saves after every site, so you can stop and restart it. Before rerunning, delete the old
# PASS_ERA5_11_site_monthly_in_progress.csv: the old version wrote it without a header.
# To run: select from "library(reticulate)" to the closing ")" and uncomment (Ctrl/Cmd + Shift + C).
#
# library(reticulate)
# if (!virtualenv_exists("era5-r-env")) {
#   virtualenv_create("era5-r-env")
#   py_install(c("xarray", "zarr<3", "fsspec", "aiohttp", "dask", "numpy", "pandas"),
#              envname = "era5-r-env", pip = TRUE)
# }
# use_virtualenv("era5-r-env", required = TRUE)
# stopifnot(nzchar(Sys.getenv("CDSAPI_KEY")))
# era5_dir <- dirname(ERA5_FILE)
# dir.create(era5_dir, recursive = TRUE, showWarnings = FALSE)
# write.csv(transmute(site_coords, SITE, longitude = lon, latitude = lat),
#           file.path(era5_dir, "site_coordinates.csv"), row.names = FALSE)
# write.csv(data.frame(era5_month = sort(unique(sprintf("%04d-%02d", dat$year, dat$month)))),
#           file.path(era5_dir, "required_months.csv"), row.names = FALSE)
# py_run_string("
# import os
# import numpy as np
# import pandas as pd
# import xarray as xr
#
# out_dir = 'data/processed/ERA5_Land'
# progress_path = os.path.join(out_dir, 'PASS_ERA5_11_site_monthly_in_progress.csv')
# final_path = os.path.join(out_dir, 'PASS_ERA5_11_site_monthly.csv')
# opts = {'headers': {'Authorization': 'Bearer ' + os.environ['CDSAPI_KEY']}}
# base = 'https://arco.datastores.ecmwf.int/'
# ds = xr.merge([
#     xr.open_zarr(base + 'cadl-arco-geo-006/arco/reanalysis_era5_land/sfc-soil-temperature/geoChunked.zarr',
#                  consolidated=True, storage_options=opts, chunks='auto'),
#     xr.open_zarr(base + 'cadl-arco-geo-005/arco/reanalysis_era5_land/sfc-soil-water/geoChunked.zarr',
#                  consolidated=True, storage_options=opts, chunks='auto')])
# variables = ['stl1', 'stl2', 'stl3', 'stl4', 'swvl1', 'swvl2', 'swvl3', 'swvl4']
# names = {v: (v + '_C' if v.startswith('stl') else v) for v in variables}
# columns = ['SITE', 'month', 'radius_km', 'n_grid_cells'] + [names[v] for v in variables]
# sites = pd.read_csv(os.path.join(out_dir, 'site_coordinates.csv'))
# months = pd.read_csv(os.path.join(out_dir, 'required_months.csv'))['era5_month'].astype(str).tolist()
# month_dates = pd.to_datetime(months)
# radii = [10, 25]
# per_site = len(months) * len(radii)
#
# # resume: keep only the sites that finished completely
# done = set()
# if os.path.exists(progress_path) and os.path.getsize(progress_path) > 0:
#     prev = pd.read_csv(progress_path)
#     counts = prev.groupby('SITE').size()
#     done = set(counts[counts == per_site].index.astype(str))
#     prev[prev['SITE'].astype(str).isin(done)].to_csv(progress_path, index=False)
# else:
#     pd.DataFrame(columns=columns).to_csv(progress_path, index=False)
#
# lat_all = ds.latitude.values
# lon_all = ds.longitude.values
# for k, site in enumerate(sites.itertuples(), start=1):
#     sid = str(site.SITE)
#     if sid in done:
#         continue
#     lat0, lon0 = float(site.latitude), float(site.longitude)
#     print(k, '/', len(sites), sid)
#     dlat = max(radii) / 110.574 + 0.1
#     dlon = min(180.0, max(radii) / (111.32 * max(abs(np.cos(np.radians(lat0))), 0.01)) + 0.1)
#     iy = np.where(np.abs(lat_all - lat0) <= dlat)[0]
#     ix = np.where(np.abs(((lon_all - lon0 + 180) % 360) - 180) <= dlon)[0]
#     monthly = (ds[variables].isel(latitude=iy, longitude=ix)
#                .sel(time=slice('2006-01-01', '2018-12-31T23:00:00'))
#                .resample(time='MS').mean().sel(time=month_dates))
#     la, lo = np.meshgrid(monthly.latitude.values, monthly.longitude.values, indexing='ij')
#     a = (np.sin(np.radians(la - lat0) / 2) ** 2 + np.cos(np.radians(lat0)) * np.cos(np.radians(la))
#          * np.sin(np.radians(((lo - lon0 + 180) % 360) - 180) / 2) ** 2)
#     dist_km = 2 * 6371.0088 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))
#     rows = []
#     for r in radii:
#         mask = dist_km <= r
#         sm = monthly.where(xr.DataArray(mask, dims=('latitude', 'longitude'),
#                                         coords={'latitude': monthly.latitude, 'longitude': monthly.longitude})
#                            ).mean(dim=('latitude', 'longitude'), skipna=True).compute()
#         for i, m in enumerate(months):
#             row = {'SITE': sid, 'month': m, 'radius_km': r, 'n_grid_cells': int(mask.sum())}
#             for v in variables:
#                 val = float(sm[v].isel(time=i).values) if mask.sum() > 0 else np.nan
#                 row[names[v]] = val - 273.15 if v.startswith('stl') else val
#             rows.append(row)
#     pd.DataFrame(rows, columns=columns).to_csv(progress_path, mode='a', header=False, index=False)
#     done.add(sid)
#
# res = pd.read_csv(progress_path)
# assert res['SITE'].nunique() == len(sites)
# assert len(res) == len(sites) * per_site
# assert not res.duplicated(['SITE', 'month', 'radius_km']).any()
# res.to_csv(final_path, index=False)
# print('ERA5-Land extraction complete:', len(res), 'rows')
# ")

#### Join ----
if (file.exists(ERA5_FILE)) {
  era5 <- read.csv(ERA5_FILE) %>%
    mutate(SITE = as.character(SITE), era5_month = as.character(month)) %>%
    pivot_wider(id_cols = c(SITE, era5_month), names_from = radius_km,
                values_from = c(stl1_C, stl2_C, stl3_C, stl4_C, swvl1, swvl2, swvl3, swvl4),
                names_glue = "{.value}_{radius_km}km")
  dat <- dat %>%
    mutate(era5_month = sprintf("%04d-%02d", year, month)) %>%
    left_join(era5, by = c("SITE", "era5_month"))
}

## 2.5 Coordinate reference check ----
# Every buffer is a great-circle distance (km) from the tower's latitude/longitude (FLUXNET
# coordinates are WGS84 decimal degrees). So every product must sit on a plain latitude/longitude
# grid (WGS84 geographic, EPSG:4326); a projected grid (metres) would put towers in the wrong cells.
# This checks every product file present; anything flagged CHECK must be looked at before trusting it.
nc_coord_info <- function(product, f) {
  nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
  d <- names(nc$dim)
  lo <- d[tolower(d) %in% LON_NAMES][1]; la <- d[tolower(d) %in% LAT_NAMES][1]
  if (is.na(lo) || is.na(la)) return(tibble(product, file = basename(f), coordinates = paste(d, collapse = ", "),
                                            units = NA, lon_range = NA, lat_range = NA, status = "CHECK: no lon/lat axes"))
  u <- paste(nc$dim[[lo]]$units, "/", nc$dim[[la]]$units)
  gm <- unlist(map(nc$var, ~ .x$attrib$grid_mapping_name)) %||% character(0)   # projection, if declared
  lon_r <- range(nc$dim[[lo]]$vals); lat_r <- range(nc$dim[[la]]$vals)
  fits <- lon_r[1] >= -180 && lon_r[2] <= 360 && lat_r[1] >= -90 && lat_r[2] <= 90
  status <- if (any(!gm %in% "latitude_longitude")) paste("CHECK: declared projection", paste(gm, collapse = ", "))
  else if (grepl("degree|deg|\u00b0", u, ignore.case = TRUE) && fits) "OK: lat/lon degrees"
  else if (fits) "OK: ranges fit lat/lon degrees (units not stated as degrees)"
  else "CHECK: coordinates outside lat/lon ranges (projected?)"
  tibble(product, file = basename(f), coordinates = paste(lo, la), units = u,
         lon_range = paste(round(lon_r, 2), collapse = " to "), lat_range = paste(round(lat_r, 2), collapse = " to "),
         status = status)
}
tif_coord_info <- function(product, f) {
  r <- terra::rast(f)
  e <- as.vector(terra::ext(r))
  tibble(product, file = basename(f), coordinates = "raster", units = terra::linearUnits(r) %>% { if (. == 0) "degrees" else paste(., "m") },
         lon_range = paste(round(e[1:2], 2), collapse = " to "), lat_range = paste(round(e[3:4], 2), collapse = " to "),
         status = if (terra::is.lonlat(r)) paste0("OK: lat/lon (", terra::crs(r, describe = TRUE)$code, ")") else "CHECK: projected")
}
coord_rows <- list(tibble(product = "tower coordinates", file = "RANDOMFOREST_DATASET.RDATA",
                          coordinates = "LOCATION_LONG LOCATION_LAT", units = "decimal degrees",
                          lon_range = paste(round(range(dat$LOCATION_LONG), 2), collapse = " to "),
                          lat_range = paste(round(range(dat$LOCATION_LAT), 2), collapse = " to "),
                          status = "OK: WGS84 (FLUXNET standard)"))
if (requireNamespace("ncdf4", quietly = TRUE)) {
  if (file.exists(WAD2M_NC)) coord_rows <- c(coord_rows, list(nc_coord_info("WAD2M", WAD2M_NC)))
  swg_f <- list.files(SWG_DIR, pattern = "SOIL-WATERGRIDS_[0-9]{4}\\.nc$", recursive = TRUE, full.names = TRUE)
  if (length(swg_f)) coord_rows <- c(coord_rows, list(nc_coord_info("SOIL-WATERGRIDS", swg_f[1])))
  if (!is.na(FAN_LOCAL_DIR)) {
    fan_f <- list.files(FAN_LOCAL_DIR, pattern = "WTD_monthlymeans\\.nc$", full.names = TRUE, ignore.case = TRUE)
    coord_rows <- c(coord_rows, map(fan_f, ~ nc_coord_info("Fan et al. WTD", .x)))
  }
}
if (requireNamespace("terra", quietly = TRUE)) {
  for (f in c("data/GlobalClimate.tif", "data/GlobalSoil_grids.tif", "data/Elevation.tif",
              "data/MODIS_IGBP_2001-2022_CT.tif")) {
    if (file.exists(f)) coord_rows <- c(coord_rows, list(tif_coord_info("course raster", f)))
  }
}
coord_check <- bind_rows(coord_rows)
cat("\n==== COORDINATE REFERENCE CHECK ====\n")
print_all(coord_check)
cat("Not checkable from files here: Fan et al. read remotely (the extraction itself requires lon/lat axes),\n",
    "ERA5-Land (ECMWF's regular lat/lon grid; extracted in Python by lat/lon and great-circle distance).\n", sep = "")
if (any(startsWith(coord_check$status, "CHECK"))) {
  cat("WARNING: at least one product is not on a lat/lon grid; its buffers would be wrong. See the rows marked CHECK.\n")
}

## 2.6 What is available ----
avail <- function(cols) {
  ok <- all(cols %in% names(dat))
  if (!ok) return("not available")
  paste(n_distinct(dat$SITE[complete.cases(dat[cols])]), "sites")
}
cat("\n==== DATA ====\nrows:", nrow(dat), "| sites:", n_distinct(dat$SITE), "\n")
print_all(tibble(source = c("static rasters (MAT)", "corrected IGBP", "site classification", "WAD2M (10 km)",
                            "Fan water table (5 km)", "SOIL-WATERGRIDS (5 km saturation)",
                            "ERA5-Land soil temperature (10 km)", "ERA5-Land soil moisture (10 km)",
                            "your site clusters", "predictor site clusters"),
                 coverage = c(avail("climate_mat"),
                              paste(n_distinct(dat$SITE[dat$IGBP_fixed != dat$IGBP]), "sites relabeled"),
                              avail("site_class"), avail("WAD2M_10km"), avail("WTD_5km_m"), avail("Sl_0_30_5km"),
                              avail("stl1_C_10km"), avail("swvl1_10km"),
                              avail("cluster_yours"), avail("cluster_pred"))))

# 3 Machinery ----

## 3.1 Metrics ----
# Everything here needs only observed and predicted values. The first four are the prof's.
metrics_all <- function(obs, pred, n_pred = NA) {
  ok <- is.finite(obs) & is.finite(pred); o <- obs[ok]; p <- pred[ok]; n <- length(o); e <- p - o
  mo <- mean(o); mp <- mean(p); r <- suppressWarnings(cor(o, p))
  sse <- sum(e^2); sst <- sum((o - mo)^2); rmse <- sqrt(mean(e^2))
  adj <- function(x) if (!is.na(n_pred) && n - n_pred - 1 > 0) 1 - (1 - x) * (n - 1) / (n - n_pred - 1) else NA_real_
  cal <- if (sd(p) > 0) coef(lm(o ~ p)) else c(NA_real_, NA_real_)
  tibble(n = n,
         rmse = rmse, mae = mean(abs(e)), r2 = r^2, bias = mean(e),             # the prof's four
         adj_r2 = adj(r^2),                                                     # r2 penalised for predictors
         nse = 1 - sse / sst, adj_nse = adj(1 - sse / sst),                     # 1 - SSE/SST (Nash-Sutcliffe)
         kge = 1 - sqrt((r - 1)^2 + (sd(p) / sd(o) - 1)^2 + (mp / mo - 1)^2),   # Kling-Gupta efficiency
         ccc = 2 * mean((o - mo) * (p - mp)) / (mean((o - mo)^2) + mean((p - mp)^2) + (mo - mp)^2),  # Lin
         willmott_d = 1 - sse / sum((abs(p - mo) + abs(o - mo))^2),             # index of agreement
         pearson_r = r, spearman_rho = suppressWarnings(cor(o, p, method = "spearman")),
         mse = mean(e^2), median_ae = median(abs(e)), max_ae = max(abs(e)),
         pbias_pct = 100 * sum(e) / sum(o),                                     # percent bias
         rsr = rmse / sd(o), nrmse_mean = rmse / mo,                            # normalised errors
         rpd = sd(o) / rmse, rpiq = IQR(o) / rmse,
         sd_ratio = sd(p) / sd(o), mean_ratio = mp / mo,
         calib_intercept = cal[[1]], calib_slope = cal[[2]])                    # obs ~ pred; ideal 0 and 1
}
CORE <- c("rmse", "mae", "r2", "bias", "adj_r2", "nse", "kge", "ccc")

## 3.2 Cross-validation ----
mk <- function(...) reformulate(c(...), response = "FCH4_F_gC")

build_folds <- function(data) {
  n <- nrow(data); idx <- seq_len(n)
  rand <- map(seq_len(N_REPS), function(r) {
    set.seed(1000 + r); te <- sample.int(n, round(0.2 * n))
    list(scheme = "rand80_20", fold = paste0("rep", r), train = setdiff(idx, te), test = te)
  })
  by_group <- function(g, scheme) map(sort(unique(g)), function(v) {
    te <- which(g == v); list(scheme = scheme, fold = v, train = setdiff(idx, te), test = te)
  })
  cut <- floor(quantile(data$year, 0.8))
  tm <- list(scheme = "time", fold = paste0("<=", cut), train = which(data$year <= cut), test = which(data$year > cut))
  c(rand, by_group(data$SITE, "LOSO"), by_group(data$country, "LOCO"),
    if (length(tm$test) > 20) list(tm) else list())
}

run_folds <- function(formula, data, folds) {
  p <- length(all.vars(formula)) - 1
  res <- mclapply(seq_along(folds), function(i) {
    f <- folds[[i]]; set.seed(5000 + i)
    fit <- randomForest(formula, data = data[f$train, ], mtry = max(1, floor(p / 2)), ntree = NTREE)
    tibble(scheme = f$scheme, fold = f$fold, obs = data$FCH4_F_gC[f$test],
           pred = as.numeric(predict(fit, data[f$test, ])))
  }, mc.cores = N_CORES)
  bad <- vapply(res, inherits, logical(1), what = "try-error")
  if (any(bad)) stop("A fold failed: ", as.character(res[[which(bad)[1]]]))
  bind_rows(res)
}

# random splits: metrics averaged over splits; LOSO, LOCO, time: all held-out rows pooled
score_scheme <- function(pr, p) {
  rand <- pr %>% filter(scheme == "rand80_20") %>% group_by(fold) %>%
    group_modify(~ metrics_all(.x$obs, .x$pred, p)) %>% ungroup() %>%
    summarise(across(all_of(CORE), mean)) %>% mutate(scheme = "rand80_20")
  pooled <- pr %>% filter(scheme != "rand80_20") %>% group_by(scheme) %>%
    group_modify(~ metrics_all(.x$obs, .x$pred, p)) %>% ungroup() %>% select(scheme, all_of(CORE))
  site_mean <- pr %>% filter(scheme == "LOSO") %>% group_by(fold) %>%
    summarise(r = sqrt(mean((obs - pred)^2))) %>% pull(r) %>% mean()
  bind_rows(rand, pooled) %>% mutate(loso_site_mean_rmse = if_else(scheme == "LOSO", site_mean, NA_real_))
}

results <- list()
tried <- list()
ref_label <- paste(REF_TERMS, collapse = " + ")

# One pass: the first model is the reference. Models missing a column, or that would keep
# fewer than MIN_SITES sites, are dropped; the rest share the same complete rows.
run_pass <- function(id, title, data, cands, min_models = 2) {
  cat("\n\n####", id, "|", title, "####\n")
  status <- map_chr(names(cands), function(nm) {
    v <- all.vars(cands[[nm]])
    if (!all(v %in% names(data))) return(paste("dropped: no data for", paste(setdiff(v, names(data)), collapse = ", ")))
    s <- n_distinct(data$SITE[complete.cases(data[v])])
    if (s < MIN_SITES) return(paste0("dropped: only ", s, " sites (fewer than ", MIN_SITES, ")"))
    "run"
  })
  for (k in which(status != "run")) cat(status[k], "|", names(cands)[k], "\n")
  # every model tried is recorded, run or not, for the leaderboard in section 6
  record <- function(st) {
    tried[[id]] <<- tibble(pass = id, model = names(cands), p = map_int(cands, ~ length(all.vars(.x)) - 1L),
                           status = st, reference = ref_label, run_date = as.character(Sys.Date()))
  }
  record(status)
  keep <- status == "run"
  if (sum(keep) < min_models) {
    cat("Skipped: nothing left to compare (see the lines above).\n")
    record(if_else(keep, "skipped: nothing left to compare it with", status)); return(invisible(NULL))
  }
  cands <- cands[keep]
  data <- data[complete.cases(data[unique(unlist(lapply(cands, all.vars)))]), ]
  if (n_distinct(data$SITE) < MIN_SITES) {
    cat("Skipped: the models together leave only", n_distinct(data$SITE), "sites.\n")
    record(if_else(keep, paste("skipped: the pass's models together leave only", n_distinct(data$SITE), "sites"), status))
    return(invisible(NULL))
  }
  folds <- build_folds(data)
  cat("rows:", nrow(data), "| sites:", n_distinct(data$SITE), "|", length(folds), "fits per model\n")
  out <- imap_dfr(cands, function(f, nm) {
    t0 <- Sys.time()
    s <- score_scheme(run_folds(f, data, folds), length(all.vars(f)) - 1)
    cat(sprintf("  done: %-40s %4.0f s\n", nm, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    s %>% mutate(pass = id, model = nm, p = length(all.vars(f)) - 1,
                 n_rows = nrow(data), n_sites = n_distinct(data$SITE), .before = 1) %>%
      mutate(reference = ref_label, run_date = as.character(Sys.Date()))
  })
  cat("\nMetrics by validation scheme (random splits averaged; other schemes pooled):\n")
  out %>% select(scheme, model, p, all_of(CORE), loso_site_mean_rmse) %>%
    mutate(across(where(is.double), ~ round(.x, 3))) %>% arrange(scheme, model) %>% print_all()
  if (length(cands) > 1) {
    ref <- names(cands)[1]
    cat("\nChange vs reference (", ref, "): negative RMSE % = better; positive r2/kge = better\n", sep = "")
    out %>% left_join(filter(out, model == ref) %>% select(scheme, ref_rmse = rmse, ref_r2 = r2, ref_kge = kge),
                      by = "scheme") %>%
      filter(model != ref) %>%
      transmute(model, scheme, rmse_change_pct = round(100 * (rmse / ref_rmse - 1), 1),
                r2_change = round(r2 - ref_r2, 3), kge_change = round(kge - ref_kge, 3)) %>%
      pivot_wider(names_from = scheme, values_from = c(rmse_change_pct, r2_change, kge_change)) %>% print_all()
  }
  results[[id]] <<- out
  invisible(out)
}

# 4 Passes ----

## 4.1 Site type ----

### 4.1.1 Ecosystem label ----
if ("ecosystem" %in% RUN_PASSES) {
  run_pass("4.1.1", "which ecosystem label?", dat, list(
    "class (reference)"          = mk(REF_TERMS),
    "wetland vs not wetland"     = mk("TA_F", "EVI", "is_wet"),
    "corrected IGBP"             = mk("TA_F", "EVI", "IGBP_fixed_model"),
    "corrected wetland vs not"   = mk("TA_F", "EVI", "is_wet_fixed"),
    "no ecosystem label"         = mk("TA_F", "EVI")))
}

### 4.1.2 FLUXNET-CH4 site classification ----
# instead of IGBP (does it describe methane better?) and alongside IGBP (does it add to it?)
if ("site_class" %in% RUN_PASSES) {
  no_igbp <- setdiff(REF_TERMS, "IGBP_model")
  run_pass("4.1.2", "FLUXNET-CH4 site classification, instead of or alongside IGBP", dat, list(
    "class (reference)"                   = mk(REF_TERMS),
    "site class instead of IGBP"          = mk(no_igbp, "site_class"),
    "site group instead of IGBP"          = mk(no_igbp, "site_group"),
    "wetland (metadata) instead of IGBP"  = mk(no_igbp, "site_wet"),
    "+ site class"                        = mk(REF_TERMS, "site_class"),
    "+ site group"                        = mk(REF_TERMS, "site_group"),
    "+ wetland (metadata)"                = mk(REF_TERMS, "site_wet"),
    "site group + MAT instead of IGBP"    = mk(no_igbp, "site_group", "climate_mat"),
    "site group + season instead of IGBP" = mk(no_igbp, "site_group", "season_c", "season_s")))
}

### 4.1.3 Site clusters (k-means) ----
if ("clusters" %in% RUN_PASSES) {
  run_pass("4.1.3", "k-means site clusters, alongside or instead of IGBP", dat, list(
    "class (reference)"                      = mk(REF_TERMS),
    "+ your clusters"                     = mk(REF_TERMS, "cluster_yours"),
    "your clusters instead of IGBP"       = mk(setdiff(REF_TERMS, "IGBP_model"), "cluster_yours"),
    "+ predictor clusters"                = mk(REF_TERMS, "cluster_pred"),
    "predictor clusters instead of IGBP"  = mk(setdiff(REF_TERMS, "IGBP_model"), "cluster_pred")))
}

## 4.2 Temperature ----

### 4.2.1 Air temperature, MAT and seasonality ----
if ("temperature" %in% RUN_PASSES) {
  run_pass("4.2.1", "monthly TA, annual MAT, or both? plus seasonality", dat, list(
    "class (reference)"      = mk(REF_TERMS),
    "MAT instead of TA_F"    = mk("IGBP_model", "EVI", "climate_mat"),
    "TA_F + MAT (E2)"        = mk(E2_TERMS),
    "TA_F + season"          = mk(BASE_TERMS, "season_c", "season_s"),
    "TA_F + MAT + season"    = mk(E2_TERMS, "season_c", "season_s"),
    "TA_F + temp range"      = mk(BASE_TERMS, "temp_range"),
    "TA_F + MAT + temp range"= mk(E2_TERMS, "temp_range")))
}

### 4.2.2 Soil temperature (ERA5-Land) ----
if ("soil_temp" %in% RUN_PASSES) {
  no_ta <- setdiff(REF_TERMS, "TA_F")
  run_pass("4.2.2", "ERA5-Land soil temperature, instead of or on top of air temperature", dat, list(
    "class (reference)"                              = mk(REF_TERMS),
    "0-7 cm soil temp instead of TA_F, 10 km"     = mk(no_ta, "stl1_C_10km"),
    "0-7 cm soil temp instead of TA_F, 25 km"     = mk(no_ta, "stl1_C_25km"),
    "+ 0-7 cm soil temp, 10 km"                   = mk(REF_TERMS, "stl1_C_10km"),
    "+ 7-28 cm soil temp, 10 km"                  = mk(REF_TERMS, "stl2_C_10km"),
    "+ all 4 layers, 10 km"                       = mk(REF_TERMS, paste0("stl", 1:4, "_C_10km")),
    "+ all 4 layers, 25 km"                       = mk(REF_TERMS, paste0("stl", 1:4, "_C_25km")),
    "+ 100-289 cm soil temp, 10 km"               = mk(REF_TERMS, "stl4_C_10km")))
}

## 4.3 Climate, vegetation and location ----
if ("climate" %in% RUN_PASSES) {
  run_pass("4.3", "other climate, vegetation and location variables, on top of the class model", dat, list(
    "class (reference)"         = mk(REF_TERMS),
    "+ precipitation"        = mk(REF_TERMS, "P_F"),
    "+ VPD"                  = mk(REF_TERMS, "VPD_F"),
    "+ MAP"                  = mk(REF_TERMS, "climate_map"),
    "NDVI instead of EVI"    = mk(setdiff(REF_TERMS, "EVI"), "NDVI"),
    "without EVI"            = mk(setdiff(REF_TERMS, "EVI")),
    "+ NEE [tower-only]"     = mk(REF_TERMS, "NEE_F_gC"),
    "+ |latitude|"           = mk(REF_TERMS, "abs_lat"),
    "+ lat + long [site-ID]" = mk(REF_TERMS, "LOCATION_LAT", "LOCATION_LONG")))
  cat("[tower-only] NEE cannot be mapped; [site-ID] lat/long identify each tower rather than explain flux.\n")
}

## 4.4 Soil and terrain ----
if ("soil" %in% RUN_PASSES) {
  run_pass("4.4", "soil and terrain, on top of the class model", dat, list(
    "class (reference)"   = mk(REF_TERMS),
    "+ soil pH"        = mk(REF_TERMS, "soil_ph"),
    "+ soil nitrogen"  = mk(REF_TERMS, "soil_nitrogen"),
    "+ bulk density"   = mk(REF_TERMS, "soil_bulk_density"),
    "+ all three soil" = mk(REF_TERMS, "soil_ph", "soil_nitrogen", "soil_bulk_density"),
    "+ elevation"      = mk(REF_TERMS, "elevation_m")))
}

## 4.5 Hydrology ----

### 4.5.1 WAD2M inundation ----
if ("wad2m" %in% RUN_PASSES) {
  wad2m_models <- list("class (reference)" = mk(REF_TERMS))
  for (r in BUFFER_KM) {
    wad2m_models[[paste0("+ WAD2M, ", r, " km")]] <- mk(REF_TERMS, paste0("WAD2M_", r, "km"))
    wad2m_models[[paste0("+ WAD2M between + within site, ", r, " km")]] <-
      mk(REF_TERMS, paste0(c("WAD2M_between_", "WAD2M_within_"), r, "km"))
    wad2m_models[[paste0("+ WAD2M + WAD2M x MAT, ", r, " km")]] <- mk(REF_TERMS, paste0(c("WAD2M_", "WAD2M_x_MAT_"), r, "km"))
  }
  run_pass("4.5.1", "WAD2M inundated share of the tower buffer, on top of the class model", dat, wad2m_models)
}

### 4.5.2 Water table depth (Fan et al.) ----
if ("fan_wtd" %in% RUN_PASSES) {
  run_pass("4.5.2", "Fan et al. water table depth, on top of the class model", dat,
           c(list("class (reference)" = mk(REF_TERMS), "+ WTD nearest cell" = mk(REF_TERMS, "WTD_nearest_m")),
             setNames(map(BUFFER_KM, ~ mk(REF_TERMS, paste0("WTD_", .x, "km_m"))), paste0("+ WTD ", BUFFER_KM, " km"))))
}

### 4.5.3 Soil saturation and water table (SOIL-WATERGRIDS) ----
# "monthly average" = that calendar month averaged over SWG_YEARS (covers every methane month);
# "actual month" = only methane months inside SWG_YEARS, so it may fall under the 70-site rule
if ("swg" %in% RUN_PASSES) {
  swg_models <- list("class (reference)" = mk(REF_TERMS))
  for (r in BUFFER_KM) {
    swg_models[[paste0("+ saturation 0-30 cm, ", r, " km")]] <- mk(REF_TERMS, paste0("Sl_0_30_", r, "km"))
    swg_models[[paste0("+ saturation, 3 layers, ", r, " km")]] <- mk(REF_TERMS, paste0(c("Sl_0_30_", "Sl_30_60_", "Sl_60_100_"), r, "km"))
    swg_models[[paste0("+ water table H + L, ", r, " km")]] <- mk(REF_TERMS, paste0(c("WTDH_", "WTDL_"), r, "km"))
    swg_models[[paste0("+ saturation 0-30 cm, actual month, ", r, " km")]] <- mk(REF_TERMS, paste0("Sl_0_30_", r, "km_obs"))
  }
  run_pass("4.5.3", "SOIL-WATERGRIDS (monthly average unless marked), on top of the class model", dat, swg_models)
}

### 4.5.4 Soil moisture (ERA5-Land) ----
if ("soil_moisture" %in% RUN_PASSES) {
  run_pass("4.5.4", "ERA5-Land soil moisture, on top of the class model", dat, list(
    "class (reference)"                          = mk(REF_TERMS),
    "+ 0-7 cm moisture, 10 km"                = mk(REF_TERMS, "swvl1_10km"),
    "+ 0-7 cm moisture, 25 km"                = mk(REF_TERMS, "swvl1_25km"),
    "+ 0-28 cm moisture, 10 km"               = mk(REF_TERMS, "swvl1_10km", "swvl2_10km"),
    "+ all 4 layers, 10 km"                   = mk(REF_TERMS, paste0("swvl", 1:4, "_10km")),
    "+ all 4 layers, 25 km"                   = mk(REF_TERMS, paste0("swvl", 1:4, "_25km")),
    "+ 0-7 cm moisture and soil temp, 10 km"  = mk(REF_TERMS, "swvl1_10km", "stl1_C_10km")))
}

## 4.6 Unusual sites ----
# does the reference (and the final model) depend on two unusual towers?
if ("unusual_sites" %in% RUN_PASSES) {
  sens_models <- unique(list(mk(REF_TERMS), mk(FINAL_TERMS)))
  names(sens_models) <- c("class (reference)", "final model")[seq_along(sens_models)]
  for (drop in list("UK-LBT", "JP-SwL", c("UK-LBT", "JP-SwL"))) {
    run_pass(paste0("4.6 without ", paste(drop, collapse = " + ")), "sensitivity to unusual sites",
             filter(dat, !SITE %in% drop), sens_models, min_models = 1)
  }
}

## 4.7 Every combination of variables ----
# Each group holds alternatives (other buffers or layer sets of the same thing), so a model takes
# at most one option per group, or none. Every combination of up to MAX_GROUPS groups is screened
# with fast site-grouped cross-validation on one common set of rows. The best TOP_N are then
# scored with the full validation, like any other pass.
if ("combinations" %in% RUN_PASSES) {
  
  ### 4.7.1 Groups and options ----
  combo_groups <- list(
    ecosystem      = list("IGBP_model", "is_wet", "IGBP_fixed_model", "is_wet_fixed", "site_class", "site_group", "site_wet"),
    site_cluster   = list("cluster_yours", "cluster_pred"),
    air_temp       = list("TA_F"),
    annual_climate = list("climate_mat", "temp_range", c("climate_mat", "temp_range")),
    season         = list(c("season_c", "season_s")),
    vegetation     = list("EVI", "NDVI"),
    precipitation  = list("P_F"),
    vpd            = list("VPD_F"),
    map            = list("climate_map"),
    soil_props     = list("soil_ph", "soil_nitrogen", "soil_bulk_density",
                          c("soil_ph", "soil_nitrogen", "soil_bulk_density")),
    elevation      = list("elevation_m"),
    soil_temp      = list("stl1_C_10km", "stl1_C_25km", paste0("stl", 1:4, "_C_10km"), paste0("stl", 1:4, "_C_25km")),
    soil_moisture  = list("swvl1_10km", "swvl1_25km", paste0("swvl", 1:4, "_10km"), paste0("swvl", 1:4, "_25km")),
    water_table    = list("WTD_nearest_m", "WTD_5km_m", "WTD_10km_m", "WTD_25km_m"),
    wad2m          = c(map(BUFFER_KM, ~ paste0("WAD2M_", .x, "km")),
                       map(BUFFER_KM, ~ paste0(c("WAD2M_between_", "WAD2M_within_"), .x, "km"))),
    swg            = c(map(BUFFER_KM, ~ paste0("Sl_0_30_", .x, "km")),
                       map(BUFFER_KM, ~ paste0(c("WTDH_", "WTDL_"), .x, "km"))))
  if (INCLUDE_FLAGGED) combo_groups$flagged <- list("NEE_F_gC", c("LOCATION_LAT", "LOCATION_LONG"))
  if (all(dat$IGBP_fixed == dat$IGBP)) {   # corrected labels only count if the worksheet changed a site
    combo_groups$ecosystem <- Filter(function(o) !all(o %in% c("IGBP_fixed_model", "is_wet_fixed")), combo_groups$ecosystem)
  }
  # keep options whose columns exist and cover at least MIN_SITES sites
  sites_with <- function(cols) n_distinct(dat$SITE[complete.cases(dat[cols])])
  prune <- function(groups, keep) {
    groups <- map(groups, ~ Filter(keep, .x))
    groups[lengths(groups) > 0]
  }
  combo_groups <- prune(combo_groups, function(o) all(o %in% names(dat)) && sites_with(o) >= MIN_SITES)
  # one common set of rows for every combination; if all variables together leave fewer than
  # MIN_SITES sites, drop the column with the lowest coverage until enough sites remain
  repeat {
    all_cols <- unique(unlist(combo_groups))
    cd <- dat[complete.cases(dat[c("FCH4_F_gC", all_cols)]), ]
    if (n_distinct(cd$SITE) >= MIN_SITES) break
    worst <- all_cols[which.min(map_int(all_cols, sites_with))]
    cat("dropped from the search so the common rows keep", MIN_SITES, "sites:", worst, "\n")
    combo_groups <- prune(combo_groups, function(o) !(worst %in% o))
  }
  cat("\n\n#### 4.7 Every combination | rows:", nrow(cd), "| sites:", n_distinct(cd$SITE), "####\n")
  print_all(tibble(group = rep(names(combo_groups), lengths(combo_groups)),
                   option = unlist(map(combo_groups, ~ map_chr(.x, paste, collapse = " + ")))))
  
  ### 4.7.2 Enumerate ----
  forced <- intersect(FORCE_GROUPS, names(combo_groups))
  free <- setdiff(names(combo_groups), forced)
  max_free <- max(0, min(MAX_GROUPS - length(forced), length(free)))
  subsets <- unlist(map(0:max_free, function(k) if (k == 0) list(character(0)) else combn(free, k, simplify = FALSE)),
                    recursive = FALSE)
  subsets <- Filter(length, map(subsets, ~ c(forced, .x)))
  n_per_subset <- map_dbl(subsets, ~ prod(lengths(combo_groups[.x])))
  cat("\nCombinations with up to", MAX_GROUPS, "groups:", format(sum(n_per_subset), big.mark = ","), "\n")
  if (sum(n_per_subset) > MAX_COMBOS) {
    stop("More than MAX_COMBOS. Lower MAX_GROUPS, add FORCE_GROUPS, or raise MAX_COMBOS.")
  }
  combos <- unlist(map(subsets, function(s) {
    idx <- expand.grid(map(combo_groups[s], seq_along))
    map(seq_len(nrow(idx)), function(i) unlist(map2(combo_groups[s], unlist(idx[i, ]), ~ .x[[.y]]), use.names = FALSE))
  }), recursive = FALSE)
  combo_key <- map_chr(combos, paste, collapse = " + ")
  combo_info <- tibble(combo = combo_key, n_groups = rep(lengths(subsets), n_per_subset))
  
  ### 4.7.3 Screen ----
  # every combination: 5 site-grouped folds (whole sites held out) plus one random 80/20 split
  set.seed(2026)
  site_ids <- sample(unique(cd$SITE))
  cd$screen_fold <- setNames(rep_len(seq_len(SCREEN_FOLDS), length(site_ids)), site_ids)[cd$SITE]
  set.seed(111)
  rand_test <- sample(nrow(cd), round(0.2 * nrow(cd)))
  quick <- function(o, p) {
    e <- p - o; r <- suppressWarnings(cor(o, p))
    c(rmse = sqrt(mean(e^2)), r2 = r^2, kge = 1 - sqrt((r - 1)^2 + (sd(p) / sd(o) - 1)^2 + (mean(p) / mean(o) - 1)^2))
  }
  screen_one <- function(cols) {
    f <- mk(cols); mtry <- max(1, floor(length(cols) / 2)); set.seed(1)
    cv <- numeric(nrow(cd))
    for (k in seq_len(SCREEN_FOLDS)) {
      te <- cd$screen_fold == k
      cv[te] <- predict(randomForest(f, data = cd[!te, ], mtry = mtry, ntree = SCREEN_NTREE), cd[te, ])
    }
    rf <- randomForest(f, data = cd[-rand_test, ], mtry = mtry, ntree = SCREEN_NTREE)
    a <- quick(cd$FCH4_F_gC, cv); b <- quick(cd$FCH4_F_gC[rand_test], predict(rf, cd[rand_test, ]))
    tibble(combo = paste(cols, collapse = " + "), p = length(cols), site_cv_rmse = a[["rmse"]],
           site_cv_r2 = a[["r2"]], site_cv_kge = a[["kge"]], rand_rmse = b[["rmse"]], rand_r2 = b[["r2"]])
  }
  # results are cached as they come in, so an interrupted run picks up where it stopped
  combo_cache <- file.path(CACHE_DIR, "combination_screen.csv")
  run_stamp <- paste(nrow(cd), n_distinct(cd$SITE), SCREEN_FOLDS, SCREEN_NTREE, sep = "_")
  done <- if (file.exists(combo_cache)) {
    read.csv(combo_cache, colClasses = c(combo = "character", stamp = "character")) %>% filter(stamp == run_stamp)
  } else tibble(combo = character())
  todo <- which(!combo_key %in% done$combo)
  cat("already screened:", length(combo_key) - length(todo), "| to screen:", length(todo), "\n")
  t0 <- Sys.time(); n_new <- 0
  for (b in split(todo, ceiling(seq_along(todo) / 500))) {
    res <- mclapply(combos[b], screen_one, mc.cores = N_CORES)
    res <- bind_rows(res[!vapply(res, inherits, logical(1), what = "try-error")]) %>% mutate(stamp = run_stamp)
    write.table(res, combo_cache, sep = ",", row.names = FALSE,
                col.names = !file.exists(combo_cache), append = file.exists(combo_cache))
    done <- bind_rows(done, res); n_new <- n_new + length(b)
    mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("  screened %d of %d | %.1f min so far, about %.0f min left\n",
                n_new, length(todo), mins, mins / n_new * (length(todo) - n_new)))
  }
  
  ### 4.7.4 Results ----
  scr <- done %>% filter(combo %in% combo_key) %>% distinct(combo, .keep_all = TRUE) %>%
    left_join(combo_info, by = "combo") %>% arrange(site_cv_rmse) %>% mutate(rank = row_number(), .before = 1)
  show <- function(x) x %>% select(rank, combo, n_groups, p, site_cv_rmse, site_cv_r2, site_cv_kge, rand_rmse, rand_r2) %>%
    mutate(across(where(is.double), ~ round(.x, 3))) %>% print_all()
  cat("\nTop 30 of", nrow(scr), "combinations by site-grouped CV RMSE (whole sites held out):\n")
  saveRDS(scr, "data/products/master_screen.rds")   # every screened combination, for section 6
  show(head(scr, 30))
  cat("\nBest combination at each size (fewer groups = easier to explain, smaller adjusted-R2 penalty):\n")
  show(scr %>% group_by(n_groups) %>% slice(1) %>% ungroup())
  cat("\nBest combination by random 80/20 RMSE, for contrast (rewards site memorising):\n")
  show(scr %>% arrange(rand_rmse) %>% head(5))
  col_group <- tibble(group = rep(names(combo_groups), map_int(combo_groups, ~ length(unlist(.x)))),
                      col = unlist(combo_groups, use.names = FALSE)) %>% distinct(col, .keep_all = TRUE)
  cat("\nShare of the top 50 combinations that use each group:\n")
  head(scr, 50) %>% mutate(col = str_split(combo, " \\+ ")) %>% unnest(col) %>%
    left_join(col_group, by = "col") %>% distinct(rank, group) %>% count(group, name = "n_of_top50") %>%
    mutate(share = round(n_of_top50 / min(50, nrow(scr)), 2)) %>% arrange(desc(n_of_top50)) %>% print_all()
  cat("\nCaution: picking the best of thousands of scores flatters the winner. Trust the full validation\n",
      "in 4.7.5 more than the screen, and prefer the simplest model whose score is within noise of the best.\n", sep = "")
  
  ### 4.7.5 Full validation of the best ----
  top <- head(scr, TOP_N)
  run_pass("4.7.5", "best screened combinations, fully validated", cd,
           c(list("class (reference)" = mk(REF_TERMS)),
             setNames(map(str_split(top$combo, " \\+ "), ~ mk(.x)), paste0("#", top$rank, " ", top$combo))))
}

## 4.8 Leaderboard ----
cat("\n\n#### LEADERBOARD: every model, sorted by leave-one-site-out RMSE within each pass ####\n",
    "Compare inside a pass (same rows). Across passes the rows can differ.\n", sep = "")
if (length(results) > 0) {
  board <- bind_rows(results) %>%
    select(pass, model, p, n_sites, scheme, rmse, r2, kge) %>%
    pivot_wider(names_from = scheme, values_from = c(rmse, r2, kge)) %>%
    select(pass, model, p, n_sites, ends_with("rand80_20"), ends_with("LOSO"), ends_with("LOCO"), ends_with("time")) %>%
    arrange(pass, rmse_LOSO) %>% mutate(across(where(is.double), ~ round(.x, 3)))
  print_all(board)
}
# Saved results accumulate across runs: a pass run again replaces its old entry; passes not run this
# time stay. Entries made with a different reference model are removed, since they no longer compare.
merge_saved <- function(new, file) {
  old <- if (file.exists(file)) readRDS(file) else list()
  stale <- names(old)[!map_lgl(old, ~ "reference" %in% names(.x) && all(.x$reference == ref_label))]
  if (length(stale)) cat("Removed from", file, "(made with another reference model):", paste(stale, collapse = ", "), "\n")
  merged <- c(old[setdiff(names(old), c(stale, names(new)))], new)
  saveRDS(merged, file)
  invisible(merged)
}
merge_saved(results, "data/products/master_results.rds")
merge_saved(tried, "data/products/master_tried.rds")

# 5 Exam ----
# Everything below uses ONLY fch4_rf, train and test, as the prof will.

## 5.1 Final model, train and test ----
if (RUN_EXAM) {
  if (!is.na(EXAM_RDATA)) {
    ex <- new.env(); load(EXAM_RDATA, envir = ex)
    fch4_rf <- ex$fch4_rf; train <- ex$train; test <- ex$test
  } else {
    # built exactly like the workshop: seed 111, random 80/20, mtry = p/3, 500 trees
    ex_data <- dat[complete.cases(dat[c("FCH4_F_gC", FINAL_TERMS)]), ]
    if (n_distinct(ex_data$SITE) < MIN_SITES) stop("FINAL_TERMS leaves fewer than ", MIN_SITES, " sites.")
    set.seed(111)
    ex_data <- mutate(ex_data, row_id = row_number())
    train <- ex_data %>% sample_frac(0.80)
    test <- ex_data %>% anti_join(select(train, row_id), by = "row_id")
    fch4_rf <- randomForest(mk(FINAL_TERMS), data = train, keep.forest = TRUE, importance = TRUE,
                            mtry = max(1, floor(length(FINAL_TERMS) / 3)), ntree = 500, keep.inbag = TRUE)
  }
  preds <- setdiff(all.vars(fch4_rf$terms), "FCH4_F_gC")
  add_cols <- function(d) d %>% mutate(year = as.integer(format(as.Date(as.yearmon(YearMon)), "%Y")),
                                       month = as.integer(format(as.Date(as.yearmon(YearMon)), "%m")),
                                       country = substr(SITE, 1, 2))
  train <- add_cols(train); test <- add_cols(test)
  train$pred <- predict(fch4_rf, train); test$pred <- predict(fch4_rf, test)
  test$resid <- test$pred - test$FCH4_F_gC
  cat("\n\n#### EXAM:", deparse(fch4_rf$terms[[3]]), "|", n_distinct(bind_rows(train, test)$SITE), "sites ####\n")
  
  ## 5.2 Accuracy ----
  
  ### 5.2.1 Train, out-of-bag and test ----
  cat("\n5.2.1 Every metric on train (in-sample), out-of-bag (train rows each tree did not see) and test\n")
  bind_rows(metrics_all(train$FCH4_F_gC, train$pred, length(preds)) %>% mutate(set = "train"),
            metrics_all(train$FCH4_F_gC, fch4_rf$predicted, length(preds)) %>% mutate(set = "out-of-bag"),
            metrics_all(test$FCH4_F_gC, test$pred, length(preds)) %>% mutate(set = "test")) %>%
    pivot_longer(-set, names_to = "metric") %>% pivot_wider(names_from = set) %>%
    mutate(across(where(is.double), ~ round(.x, 3))) %>% print_all()
  
  ### 5.2.2 Overfitting gap ----
  cat("\n5.2.2 Overfitting gap: test minus train, and test minus out-of-bag\n")
  m_tr <- metrics_all(train$FCH4_F_gC, train$pred); m_oob <- metrics_all(train$FCH4_F_gC, fch4_rf$predicted)
  m_te <- metrics_all(test$FCH4_F_gC, test$pred)
  print_all(tibble(metric = c("rmse", "mae", "r2", "kge"),
                   test_minus_train = map_dbl(metric, ~ m_te[[.x]] - m_tr[[.x]]),
                   test_minus_oob = map_dbl(metric, ~ m_te[[.x]] - m_oob[[.x]])) %>%
              mutate(across(where(is.double), ~ round(.x, 3))))
  
  ### 5.2.3 Skill over simple baselines ----
  cat("\n5.2.3 Skill vs simple predictions (skill = 1 - MSE_model / MSE_baseline; > 0 means the model adds something)\n")
  site_m <- train %>% group_by(SITE) %>% summarise(site_mean = mean(FCH4_F_gC))
  class_m <- train %>% group_by(IGBP) %>% summarise(class_mean = mean(FCH4_F_gC))
  month_m <- train %>% group_by(month) %>% summarise(month_mean = mean(FCH4_F_gC))
  tb <- test %>% left_join(site_m, by = "SITE") %>% left_join(class_m, by = "IGBP") %>% left_join(month_m, by = "month")
  mse <- function(p) mean((tb$FCH4_F_gC - p)^2, na.rm = TRUE)
  print_all(tibble(baseline = c("train mean", "train mean of the IGBP class", "train mean of the calendar month",
                                "train mean of the same site"),
                   baseline_rmse = sqrt(c(mse(mean(train$FCH4_F_gC)), mse(tb$class_mean), mse(tb$month_mean), mse(tb$site_mean)))) %>%
              mutate(model_rmse = sqrt(mse(tb$pred)), skill = 1 - model_rmse^2 / baseline_rmse^2) %>%
              mutate(across(where(is.double), ~ round(.x, 3))))
  
  ### 5.2.4 Uncertainty of the test scores ----
  cat("\n5.2.4 95% intervals for the test metrics (1000 bootstrap resamples of test rows, and of test sites)\n")
  set.seed(1)
  boot_rows <- map_dfr(1:1000, function(b) { i <- sample(nrow(test), replace = TRUE)
  metrics_all(test$FCH4_F_gC[i], test$pred[i]) %>% select(rmse, mae, r2, bias, kge) })
  test_sites <- unique(test$SITE)
  boot_sites <- map_dfr(1:1000, function(b) {
    d <- map_dfr(sample(test_sites, replace = TRUE), ~ filter(test, SITE == .x))
    metrics_all(d$FCH4_F_gC, d$pred) %>% select(rmse, mae, r2, bias, kge) })
  ci <- function(b, label) b %>% pivot_longer(everything(), names_to = "metric") %>% group_by(metric) %>%
    summarise(low = quantile(value, 0.025), high = quantile(value, 0.975)) %>% mutate(resampling = label)
  bind_rows(ci(boot_rows, "rows"), ci(boot_sites, "sites")) %>%
    mutate(across(where(is.double), ~ round(.x, 3))) %>% arrange(metric) %>% print_all()
  
  ## 5.3 Error structure ----
  
  ### 5.3.1 Calibration ----
  cat("\n5.3.1 Calibration: observed ~ predicted on test (ideal intercept 0, slope 1)\n")
  print(round(cbind(estimate = coef(lm(FCH4_F_gC ~ pred, test)), confint(lm(FCH4_F_gC ~ pred, test))), 3))
  
  ### 5.3.2 Residuals ----
  cat("\n5.3.2 Residuals on test (prediction minus observation)\n")
  lag1 <- test %>% arrange(SITE, YearMon) %>% group_by(SITE) %>%
    summarise(r = if (n() > 3) suppressWarnings(cor(resid[-1], resid[-n()])) else NA_real_)
  print_all(tibble(mean = mean(test$resid), sd = sd(test$resid),
                   skewness = mean((test$resid - mean(test$resid))^3) / sd(test$resid)^3,
                   cor_resid_vs_pred = cor(test$resid, test$pred),               # trend left in the errors
                   cor_abs_resid_vs_pred = cor(abs(test$resid), test$pred),      # errors growing with size
                   median_within_site_lag1 = median(lag1$r, na.rm = TRUE)) %>%   # errors repeating month to month
              mutate(across(everything(), ~ round(.x, 3))))
  
  ### 5.3.3 Breakdowns ----
  by_group <- function(g, label) {
    cat("\n5.3.3 Test metrics by", label, "\n")
    test %>% group_by(.data[[g]]) %>% filter(n() >= 3) %>%
      group_modify(~ metrics_all(.x$FCH4_F_gC, .x$pred) %>% select(n, rmse, mae, r2, bias)) %>%
      ungroup() %>% mutate(across(where(is.double), ~ round(.x, 3))) %>% arrange(desc(rmse)) %>% print_all()
  }
  
  #### By site ----
  by_group("SITE", "site (worst first)")
  
  #### By ecosystem class ----
  by_group("IGBP", "IGBP class")
  
  #### By season and year ----
  test <- test %>% mutate(season = c("winter", "winter", "spring", "spring", "spring", "summer", "summer",
                                     "summer", "autumn", "autumn", "autumn", "winter")[
                                       if_else(LOCATION_LAT >= 0, month, ((month + 5L) %% 12L) + 1L)])
  by_group("season", "local season")
  by_group("year", "year")
  
  #### By flux size ----
  test <- test %>% mutate(flux_size = cut(FCH4_F_gC, unique(quantile(FCH4_F_gC, c(0, 0.25, 0.5, 0.75, 0.95, 1))),
                                          include.lowest = TRUE, labels = FALSE),
                          flux_size = c("lowest 25%", "25-50%", "50-75%", "75-95%", "top 5%")[flux_size])
  by_group("flux_size", "observed flux size")
  
  ## 5.4 Extremes and sign ----
  cat("\n5.4 Extremes and sign on test\n")
  top <- test$FCH4_F_gC >= quantile(test$FCH4_F_gC, 0.95)
  neg <- test$FCH4_F_gC < 0
  print_all(tibble(top5_mean_obs = mean(test$FCH4_F_gC[top]), top5_mean_pred = mean(test$pred[top]),
                   max_obs = max(test$FCH4_F_gC), max_pred = max(test$pred),
                   min_obs = min(test$FCH4_F_gC), min_pred = min(test$pred),
                   n_negative_obs = sum(neg), share_negative_predicted_negative = mean(test$pred[neg] < 0),
                   sign_agreement = mean(sign(test$pred) == sign(test$FCH4_F_gC))) %>%
              mutate(across(where(is.double), ~ round(.x, 3))))
  
  ## 5.5 Prediction intervals ----
  cat("\n5.5 Prediction intervals from the spread of the trees (share of test rows inside; width)\n")
  trees <- predict(fch4_rf, test, predict.all = TRUE)$individual
  print_all(map_dfr(c(0.5, 0.8, 0.9), function(lv) {
    q <- t(apply(trees, 1, quantile, c((1 - lv) / 2, 1 - (1 - lv) / 2)))
    tibble(nominal = lv, coverage = mean(test$FCH4_F_gC >= q[, 1] & test$FCH4_F_gC <= q[, 2]),
           mean_width = mean(q[, 2] - q[, 1]))
  }) %>% mutate(across(where(is.double), ~ round(.x, 3))))
  
  ## 5.6 Model behaviour ----
  
  ### 5.6.1 Variable importance ----
  cat("\n5.6.1 Importance: built-in (%IncMSE, node purity) and test-set permutation (RMSE increase when shuffled)\n")
  set.seed(1)
  perm <- map_dbl(preds, function(v) mean(map_dbl(1:20, function(k) {
    d <- test; d[[v]] <- sample(d[[v]]); sqrt(mean((predict(fch4_rf, d) - d$FCH4_F_gC)^2))
  })) - sqrt(mean(test$resid^2)))
  print_all(as_tibble(importance(fch4_rf), rownames = "predictor") %>%
              left_join(tibble(predictor = preds, test_permutation_rmse_increase = perm), by = "predictor") %>%
              mutate(across(where(is.double), ~ round(.x, 3))))
  
  ### 5.6.2 Partial dependence ----
  cat("\n5.6.2 Partial dependence (average prediction as one predictor varies)\n")
  for (v in preds) {
    pd <- do.call(partialPlot, list(fch4_rf, as.data.frame(train), v, plot = FALSE))
    if (is.numeric(train[[v]])) {
      cat(sprintf("  %-14s from %.2f to %.2f: prediction %.2f -> %.2f (cor with x = %.2f)\n",
                  v, min(pd$x), max(pd$x), first(pd$y), last(pd$y), cor(pd$x, pd$y)))
    } else {
      cat(" ", v, ":", paste0(pd$x, " = ", round(pd$y, 2), collapse = "; "), "\n")
    }
  }
  
  ### 5.6.3 Tree convergence and size ----
  cat("\n5.6.3 Out-of-bag RMSE as trees are added, and model size\n")
  nt <- unique(pmin(c(50, 100, 250, 500, fch4_rf$ntree), fch4_rf$ntree))
  print_all(tibble(trees = nt, oob_rmse = round(sqrt(fch4_rf$mse[nt]), 3)))
  print_all(tibble(predictors = length(preds), mtry = fch4_rf$mtry, ntree = fch4_rf$ntree,
                   mean_nodes_per_tree = round(mean(treesize(fch4_rf))),
                   pct_var_explained_oob = round(100 * last(fch4_rf$rsq), 1)))
  
  ## 5.7 Design checks ----
  cat("\n5.7 Design checks on train and test\n")
  num_preds <- preds[vapply(preds, function(v) is.numeric(train[[v]]), logical(1))]
  print_all(tibble(sites_in_train = n_distinct(train$SITE), sites_in_test = n_distinct(test$SITE),
                   test_sites_also_in_train = sum(unique(test$SITE) %in% train$SITE),
                   site_months_in_both = nrow(semi_join(test, train, by = c("SITE", "YearMon"))),
                   missing_values = sum(!complete.cases(test[c("FCH4_F_gC", preds)])),
                   test_rows_outside_train_range = sum(rowSums(sapply(num_preds, function(v)
                     test[[v]] < min(train[[v]]) | test[[v]] > max(train[[v]]))) > 0)))
  
  ## 5.8 Refit tests ----
  # refits with the model's own formula, mtry and ntree on train + test combined
  cat("\n5.8 Refit tests with the same formula and settings\n")
  all_ex <- bind_rows(train, test)
  refit <- function(tr, te, seed = 111) {
    set.seed(seed)
    m <- randomForest(fch4_rf$terms, data = tr, mtry = fch4_rf$mtry, ntree = fch4_rf$ntree)
    tibble(obs = te$FCH4_F_gC, pred = predict(m, te))
  }
  group_cv <- function(g) bind_rows(mclapply(sort(unique(all_ex[[g]])), function(v)
    refit(all_ex[all_ex[[g]] != v, ], all_ex[all_ex[[g]] == v, ]), mc.cores = N_CORES))
  cut <- floor(quantile(all_ex$year, 0.8))
  rep_split <- bind_rows(mclapply(1:10, function(r) { set.seed(r); i <- sample(nrow(all_ex), round(0.8 * nrow(all_ex)))
  refit(all_ex[i, ], all_ex[-i, ], r) %>% mutate(rep = r) }, mc.cores = N_CORES))
  seeds <- map_dbl(1:5, function(s) { p <- refit(train, test, s); sqrt(mean((p$pred - p$obs)^2)) })
  bind_rows(metrics_all(test$FCH4_F_gC, test$pred, length(preds)) %>% mutate(test = "submitted split"),
            rep_split %>% group_by(rep) %>% group_modify(~ metrics_all(.x$obs, .x$pred, length(preds))) %>%
              ungroup() %>% summarise(across(-rep, mean)) %>% mutate(test = "10 new random 80/20 splits (mean)"),
            group_cv("SITE") %>% { metrics_all(.$obs, .$pred, length(preds)) } %>% mutate(test = "leave one site out"),
            group_cv("country") %>% { metrics_all(.$obs, .$pred, length(preds)) } %>% mutate(test = "leave one country out"),
            refit(filter(all_ex, year <= cut), filter(all_ex, year > cut)) %>%
              { metrics_all(.$obs, .$pred, length(preds)) } %>% mutate(test = paste0("train <= ", cut, ", test later"))) %>%
    select(test, n, all_of(CORE)) %>% mutate(across(where(is.double), ~ round(.x, 3))) %>% print_all()
  cat("Test RMSE when refitting on train with 5 different seeds: ",
      paste(round(seeds, 3), collapse = ", "), " (spread ", round(diff(range(seeds)), 3), ")\n", sep = "")
  
  ## 5.9 Save the submission ----
  if (!is.na(SAVE_SUBMISSION)) {
    train <- select(train, -pred); test <- select(test, -pred, -resid, -season, -flux_size)
    save(fch4_rf, train, test, file = SAVE_SUBMISSION)
    check <- new.env(); load(SAVE_SUBMISSION, envir = check); print(ls(check))
  }
}
# 6 Leaderboard table ----
# Every model tried with the current reference, across all runs, with every metric under each
# validation test. Models that could not be run are listed with the reason, in grey. Green = best
# in its pass. The full combination screen (4.7) follows as a second table. Saved to LEADERBOARD_HTML.

if (!requireNamespace("gt", quietly = TRUE)) install.packages("gt")
if (requireNamespace("gt", quietly = TRUE) && file.exists("data/products/master_tried.rds")) {
  library(gt)
  metrics <- c("rmse", "mae", "r2", "bias", "adj_r2", "nse", "kge", "ccc")
  scheme_names <- c(rand80_20 = "Random 80/20", LOSO = "Leave one site out",
                    LOCO = "Leave one country out", time = "Train early, test late")
  scored <- if (file.exists("data/products/master_results.rds")) bind_rows(readRDS("data/products/master_results.rds")) else tibble()
  wide <- if (nrow(scored) > 0) {
    scored %>%
      filter(scheme %in% names(scheme_names)) %>%
      mutate(scheme = scheme_names[scheme]) %>%
      select(pass, model, n_sites, scheme, all_of(metrics)) %>%
      pivot_wider(names_from = scheme, values_from = all_of(metrics), names_glue = "{scheme}__{.value}")
  } else tibble(pass = character(), model = character())
  metric_cols <- intersect(unlist(map(scheme_names, ~ paste0(.x, "__", metrics)), use.names = FALSE), names(wide))
  lb <- bind_rows(readRDS("data/products/master_tried.rds")) %>%
    select(pass, model, status, p, run_date) %>%
    left_join(wide, by = c("pass", "model")) %>%
    arrange(pass, status != "run", pick(any_of("Leave one site out__rmse"))) %>%
    select(pass, model, status, p, any_of("n_sites"), all_of(metric_cols), run_date)
  
  tbl <- lb %>%
    gt(groupname_col = "pass", rowname_col = "model") %>%
    tab_spanner_delim(delim = "__") %>%
    fmt_number(columns = all_of(metric_cols), decimals = 3) %>%
    sub_missing(missing_text = "") %>%
    cols_label(p = "predictors", run_date = "run on") %>%
    tab_header(title = "Model wars leaderboard: every model tried",
               subtitle = paste0("Reference: ", ref_label, ". Sorted by leave-one-site-out RMSE within each pass. ",
                                 "Compare models within a pass only; green = best in that pass; grey = not run.")) %>%
    tab_style(style = cell_text(color = "#888888"), locations = cells_body(rows = status != "run")) %>%
    tab_options(table.font.size = px(12), row_group.font.weight = "bold")
  if ("n_sites" %in% names(lb)) tbl <- cols_label(tbl, n_sites = "sites")
  
  # highlight the best model in each pass for every column
  # (lowest RMSE, MAE and |bias|; highest R2, adjusted R2, NSE, KGE and CCC)
  higher_better <- c("r2", "adj_r2", "nse", "kge", "ccc")
  for (cl in metric_cols) {
    m <- sub(".*__", "", cl)
    v <- lb[[cl]]
    score <- if (m %in% higher_better) v else if (m == "bias") -abs(v) else -v
    best_rows <- which(ave(score, lb$pass,
                           FUN = function(x) suppressWarnings(x == max(x, na.rm = TRUE))) == 1)
    tbl <- tbl %>%
      tab_style(style = list(cell_fill(color = "#d9f2d9"), cell_text(weight = "bold")),
                locations = cells_body(columns = all_of(cl), rows = best_rows))
  }
  
  # the combination screen, if 4.7 has been run
  screen_html <- NULL
  if (file.exists("data/products/master_screen.rds")) {
    screen_tbl <- readRDS("data/products/master_screen.rds") %>%
      select(rank, combo, n_groups, p, site_cv_rmse, site_cv_r2, site_cv_kge, rand_rmse, rand_r2) %>%
      head(SCREEN_ROWS_IN_TABLE) %>%
      gt() %>%
      fmt_number(columns = c(site_cv_rmse, site_cv_r2, site_cv_kge, rand_rmse, rand_r2), decimals = 3) %>%
      cols_label(combo = "variables", n_groups = "groups", p = "predictors", site_cv_rmse = "RMSE",
                 site_cv_r2 = "R2", site_cv_kge = "KGE", rand_rmse = "RMSE ", rand_r2 = "R2 ") %>%
      tab_spanner(label = "Whole sites held out (5 groups)", columns = c(site_cv_rmse, site_cv_r2, site_cv_kge)) %>%
      tab_spanner(label = "Random 80/20", columns = c(rand_rmse, rand_r2)) %>%
      tab_header(title = "Combination screen (section 4.7): every combination tried",
                 subtitle = "Quick scores (fewer trees, fewer folds), ranked by the site-held-out RMSE. The best were then fully validated in pass 4.7.5, above.") %>%
      tab_options(table.font.size = px(12))
    screen_html <- as_raw_html(screen_tbl, inline_css = FALSE)
  }
  
  writeLines(c("<!DOCTYPE html>", "<html><head><meta charset='utf-8'><title>Model wars leaderboard</title></head><body>",
               as_raw_html(tbl, inline_css = FALSE), "<br><br>", screen_html, "</body></html>"), LEADERBOARD_HTML)
  cat("\nLeaderboard saved to", LEADERBOARD_HTML, "(open it in a web browser)\n")
  print(tbl)                                       # also opens in the RStudio Viewer
} else {
  cat("\nLeaderboard table skipped: install the gt package, and run at least one pass first.\n")
}

cat("\n==== done ====\n")

# 7 Ari's manual testing of arbitrarily chosen variables based on the html table :)  ----------------------------------------------------------------
# Try one model
# To drop a variable, put # at the start of its line. To add one, copy a line and
# change the name. Every line needs its comma; the final NULL keeps that working.

my_vars <- c(
  "EVI",
  "TA_F",
  "climate_mat",        # MAT
  "site_class",         # FLUXNET-CH4 class (swap for "site_group" or "site_wet")
  "IGBP_fixed_model",   # corrected IGBP (swap for "IGBP_model" = original)
  "cluster_pred",       # clusters made in the script (swap for "cluster_yours" = from your CSV)
  "temp_range",
  "soil_nitrogen",
  "WAD2M_25km",
  "stl1_C_10km",        # soil temperature 0-7 cm, 10 km
  "stl2_C_10km",        # soil temperature 7-28 cm, 10 km
  "swvl1_10km",         # soil moisture 0-7 cm, 10 km
  "elevation_m",
  "WTD_10km_m",         # Fan et al. water table depth, 10 km
  "WTD_nearest_m",       # Fan et al. water table depth, nearest to tower
  NULL)

# which of these exist, and how many sites each keeps (rule: at least 70)
sites_with <- function(v) {
  if (!(v %in% names(dat))) return(0L)
  n_distinct(dat$SITE[!is.na(dat[[v]])])
}
tibble(variable = my_vars,
       in_data  = my_vars %in% names(dat),
       sites    = map_int(my_vars, sites_with)) %>%
  print_all()

# which variables the forest leans on (fitted on every complete row)
d <- dat[complete.cases(dat[c("FCH4_F_gC", my_vars)]), ]

rf <- randomForest(mk(my_vars), data = d, ntree = 500, importance = TRUE,
                   mtry = max(1, floor(length(my_vars) / 3)))
round(importance(rf)[order(-importance(rf)[, "%IncMSE"]), ], 1)

# scored against the class reference on the same rows, with every validation test
try_out <- run_pass("try", "my model vs the class reference", dat, list(
  "class (reference)" = mk(REF_TERMS),
  "my model"          = mk(my_vars)))

## Table for the model just tried ----
library(gt)

scheme_names <- c(rand80_20 = "Random 80/20", LOSO = "Leave one site out",
                  LOCO = "Leave one country out", time = "Train early, test late")

tbl_data <- try_out %>%
  filter(scheme %in% names(scheme_names)) %>%
  mutate(scheme = scheme_names[scheme]) %>%
  select(model, p, n_sites, scheme, all_of(CORE)) %>%
  pivot_wider(names_from = scheme, values_from = all_of(CORE), names_glue = "{scheme}__{.value}")
metric_cols <- intersect(unlist(map(scheme_names, ~ paste0(.x, "__", CORE)), use.names = FALSE), names(tbl_data))
tbl_data <- select(tbl_data, model, p, n_sites, all_of(metric_cols))

try_tbl <- tbl_data %>%
  gt(rowname_col = "model") %>%
  tab_spanner_delim(delim = "__") %>%
  fmt_number(columns = all_of(metric_cols), decimals = 3) %>%
  cols_label(p = "predictors", n_sites = "sites") %>%
  tab_header(title = "My model vs the class reference",
             subtitle = paste("My model:", paste(my_vars, collapse = " + "))) %>%
  tab_options(table.font.size = px(12))

# green = the better of the two models in each column
# (lower RMSE, MAE and |bias|; higher R2, adjusted R2, NSE, KGE and CCC)
for (cl in metric_cols) {
  m <- sub(".*__", "", cl)
  v <- tbl_data[[cl]]
  score <- if (m %in% c("r2", "adj_r2", "nse", "kge", "ccc")) v else if (m == "bias") -abs(v) else -v
  try_tbl <- tab_style(try_tbl, style = list(cell_fill(color = "#d9f2d9"), cell_text(weight = "bold")),
                       locations = cells_body(columns = all_of(cl), rows = which(score == max(score, na.rm = TRUE))))
}

try_tbl                                                    # opens in the Viewer
# gtsave(try_tbl, "data/products/my_model_table.html")     # uncomment to save it