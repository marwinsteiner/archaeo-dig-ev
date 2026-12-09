# 03 - Environmental, effort and cost covariates on a 30 m lattice.
# Terrain operations run in British National Grid (true metres). The results are
# then resampled onto the *model grid*: a Web Mercator (EPSG:3857) lattice whose
# cells are ~30 m on the ground, so model cells map 1:1 onto web-map pixels.

source("R/utils.R")
set.seed(cfg$model$seed)

dem <- rast(path_raw("dem_bng30.tif"))
res_m <- cfg$study_area$res_m

read_layers <- function(f, layers) {
  cols <- c("osm_id", "natural", "landuse", "water", "waterway", "highway")
  out <- lapply(intersect(layers, st_layers(f)$name), function(l) {
    x <- st_read(f, l, quiet = TRUE)
    names(x)[names(x) == attr(x, "sf_column")] <- "geom"; st_geometry(x) <- "geom"
    for (n in cols) if (!n %in% names(x)) x[[n]] <- NA_character_
    x[, cols]
  })
  do.call(rbind, out)
}
burn <- function(v, template, touches = FALSE) {
  if (is.null(v) || nrow(v) == 0) return(setValues(rast(template), 0))
  r <- rasterize(vect(v), template, field = 1, background = 0, touches = touches)
  r
}

# ---- Land, sea and fresh water ----------------------------------------------------
logf("land / sea / lochs")
sea0 <- classify(dem <= 0, cbind(0, NA))
pt   <- patches(sea0, directions = 8)
fr   <- freq(pt)
big  <- fr$value[fr$count >= 500]
sea  <- classify(pt, rcl = cbind(big, 1), others = 0); sea[is.na(sea)] <- 0

nat   <- read_layers(path_raw("osm_natural.gpkg"), c("polygons", "multipolygons"))
lochs <- nat[nat$natural %in% "water" & !(nat$water %in% c("reservoir", "basin", "wastewater")), ]
loch  <- burn(lochs, dem)
land  <- (sea == 0) & (loch == 0)
names(land) <- "land"

# ---- Terrain -------------------------------------------------------------------------
logf("terrain")
tr <- terrain(dem, c("slope", "aspect"), unit = "degrees")
asp <- tr$aspect * pi / 180
northness <- cos(asp); eastness <- sin(asp)
northness[tr$slope < 1] <- 0; eastness[tr$slope < 1] <- 0
tpi <- function(r) dem - focal(dem, focalMat(dem, r, "circle"), fun = "sum", na.rm = TRUE)
tpi300  <- tpi(300)
tpi1000 <- tpi(1000)

# ---- Tobler walking time (isotropic) -------------------------------------------------------
# speed (km/h) = 6 exp(-3.5 |tan(slope) + 0.05|); friction in minutes per metre.
slope_rad <- tr$slope * pi / 180
friction  <- 60 / (6 * exp(-3.5 * (tan(slope_rad) + 0.05)) * 1000)
friction[sea == 1]  <- 60 / (1 * 1000)         # sea: boat logistics, ~1 km/h equivalent (keeps islands reachable)
friction[loch == 1] <- 60 / (2 * 1000)         # lochs crossable slowly (shore paths)

walk_minutes_to <- function(target) {
  f <- friction
  f[target == 1] <- 0
  cd <- costDist(f, target = 0, maxiter = 200)
  cd[is.infinite(cd)] <- NA
  cd
}

ww <- st_read(path_raw("osm_waterway.gpkg"), "lines", quiet = TRUE)
ww <- ww[ww$waterway %in% c("river", "stream"), ]
springs <- tryCatch({ p <- st_read(path_raw("osm_natural.gpkg"), "points", quiet = TRUE); p[p$natural %in% "spring", ] }, error = function(e) NULL)
water_t <- max(burn(ww, dem, touches = TRUE), loch, if (!is.null(springs) && nrow(springs)) burn(st_buffer(springs, 1), dem, TRUE) else loch * 0)
logf("cost-distance to fresh water")
water_min <- walk_minutes_to(water_t)

dcoast <- distance(classify(sea, cbind(0, NA)))

# ---- Cumulative viewshed (visibility index) ------------------------------------------------------
logf("cumulative viewshed from %d observers", cfg$model$viewshed_observers)
dem90  <- aggregate(dem, fact = cfg$model$viewshed_res_m / res_m, fun = "mean")
land90 <- aggregate(land, fact = cfg$model$viewshed_res_m / res_m, fun = "modal")
cand   <- which(values(land90)[, 1] == 1)
obs    <- xyFromCell(dem90, sample(cand, cfg$model$viewshed_observers))
vis90  <- dem90 * 0
t0 <- Sys.time()
for (i in seq_len(nrow(obs))) {
  v <- viewshed(dem90, obs[i, ], observer = 1.7, target = 1.7, curvcoef = 6 / 7, output = "yes/no")
  vis90 <- vis90 + v
}
logf("  viewsheds took %.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs")))
vis <- resample(vis90 / nrow(obs), dem, method = "bilinear")

# ---- Soils (SoilGrids 250 m) -----------------------------------------------------------------
# SoilGrids leaves no-data holes (rock, urban, coastal pixels): fill them from
# neighbouring pixels before resampling so no land cell is lost.
fill_na <- function(r, max_iter = 50) {
  for (i in seq_len(max_iter)) {
    if (!any(is.na(values(r)))) break
    r <- focal(r, w = 3, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  r
}
soil <- lapply(c("soc", "phh2o", "clay"), function(v) resample(fill_na(rast(path_raw(sprintf("soil_%s.tif", v)))), dem, method = "bilinear"))

# ---- Effort and access -----------------------------------------------------------------------
logf("roads, forest, access")
hw <- st_read(path_raw("osm_highway.gpkg"), "lines", quiet = TRUE)
vehicle <- c("motorway", "trunk", "primary", "secondary", "tertiary", "unclassified", "residential", "service",
             "track", "living_street", "motorway_link", "trunk_link", "primary_link", "secondary_link", "tertiary_link")
roads <- hw[hw$highway %in% vehicle, ]
road_r <- burn(roads, dem, touches = TRUE)
droad  <- distance(classify(road_r, cbind(0, NA)))
access_min <- walk_minutes_to(road_r)

lu <- read_layers(path_raw("osm_landuse.gpkg"), c("polygons", "multipolygons"))
forest  <- max(burn(lu[lu$landuse %in% "forest", ], dem), burn(nat[nat$natural %in% "wood", ], dem))
wetland <- burn(nat[nat$natural %in% "wetland", ], dem)

cov <- c(dem, tr$slope, northness, eastness, tpi300, tpi1000, water_min, dcoast, vis,
         soil[[1]], soil[[2]], soil[[3]], droad, access_min, forest, wetland, land, sea, loch)
names(cov) <- c("elev", "slope", "northness", "eastness", "tpi300", "tpi1000", "water_min", "dcoast", "vis",
                "soc", "ph", "clay", "droad", "access_min", "forest", "wetland", "land", "sea", "loch")
writeRaster(cov, path_derived("cov_bng.tif"), overwrite = TRUE)
writeRaster(shade(slope_rad, asp, angle = 40, direction = 315), path_derived("hillshade_bng.tif"), overwrite = TRUE)

# ---- Model grid (EPSG:3857, ~30 m ground cells) ---------------------------------------------------
core_ll <- st_bbox(study_poly(0, 4326))
lat_c <- mean(core_ll[c("ymin", "ymax")])
s <- res_m / cos(lat_c * pi / 180)                 # Mercator metres per 30 ground metres
core_m <- st_bbox(study_poly(0, 3857))
buf_m  <- st_bbox(study_poly(3000, 3857))
x0 <- core_m[["xmin"]]; y1 <- core_m[["ymax"]]
nx_core <- ceiling((core_m[["xmax"]] - x0) / s); ny_core <- ceiling((y1 - core_m[["ymin"]]) / s)
pad_l <- ceiling((x0 - buf_m[["xmin"]]) / s); pad_r <- ceiling((buf_m[["xmax"]] - (x0 + nx_core * s)) / s)
pad_t <- ceiling((buf_m[["ymax"]] - y1) / s);  pad_b <- ceiling(((y1 - ny_core * s) - buf_m[["ymin"]]) / s)
grid <- rast(ext(x0 - pad_l * s, x0 + (nx_core + pad_r) * s, y1 - (ny_core + pad_b) * s, y1 + pad_t * s),
             res = s, crs = "EPSG:3857")
core_win <- list(col0 = pad_l, row0 = pad_t, ncol = nx_core, nrow = ny_core, cell_m = s, lat_c = lat_c)
logf("model grid %d x %d (core %d x %d), cell %.2f Mercator m", ncol(grid), nrow(grid), nx_core, ny_core, s)

cont <- c("elev", "slope", "northness", "eastness", "tpi300", "tpi1000", "water_min", "dcoast", "vis", "soc", "ph", "clay", "droad", "access_min")
disc <- c("forest", "wetland", "land", "sea", "loch")
gc <- c(project(cov[[cont]], grid, method = "bilinear"), project(cov[[disc]], grid, method = "near"))
writeRaster(gc, path_derived("cov_grid.tif"), overwrite = TRUE)

hs_grid <- rast(ext(grid), res = s / 2, crs = "EPSG:3857")
writeRaster(project(rast(path_derived("hillshade_bng.tif")), hs_grid, method = "bilinear"), path_derived("hillshade_grid.tif"), overwrite = TRUE)
writeRaster(project(dem, hs_grid, method = "bilinear"), path_derived("dem_grid_fine.tif"), overwrite = TRUE)

# ---- Cell table ------------------------------------------------------------------------------------
df <- as.data.frame(gc, cells = TRUE, na.rm = FALSE)
rc <- rowColFromCell(grid, df$cell)
df$row <- rc[, 1]; df$col <- rc[, 2]
df$core <- df$row > pad_t & df$row <= pad_t + ny_core & df$col > pad_l & df$col <= pad_l + nx_core
xy <- xyFromCell(grid, df$cell)
bng <- sf_project("EPSG:3857", "EPSG:27700", xy)
df$e <- bng[, 1]; df$n <- bng[, 2]
df <- df[df$land %in% 1 & !is.na(df$elev) & !is.na(df$water_min) & !is.na(df$access_min) & !is.na(df$soc), ]

# Site labels: highest-priority class per cell; sites mapped into water snap to the nearest land cell <= 150 m.
sites <- st_read(path_derived("sites.gpkg"), quiet = TRUE)
keys <- vapply(cfg$classes, `[[`, "", "key"); prio <- vapply(cfg$classes, function(k) as.numeric(k$priority), 0)
tr_sites <- sites[!is.na(sites$class) & sites$accuracy_m <= cfg$max_accuracy_m, ]
pxy <- st_coordinates(st_transform(tr_sites, 3857))
cell <- cellFromXY(grid, pxy)
outside <- is.na(cell)
landcells <- df$cell
off <- which(!(cell %in% landcells))
if (length(off)) {
  rmax <- ceiling(150 / res_m)
  for (i in off) {
    if (is.na(cell[i])) next
    rc0 <- rowColFromCell(grid, cell[i])
    nb <- expand.grid(r = rc0[1] + (-rmax:rmax), c = rc0[2] + (-rmax:rmax))
    nb <- nb[nb$r >= 1 & nb$c >= 1 & nb$r <= nrow(grid) & nb$c <= ncol(grid), ]
    cand <- cellFromRowCol(grid, nb$r, nb$c)
    ok <- cand %in% landcells
    if (!any(ok)) { cell[i] <- NA; next }
    d <- (nb$r[ok] - rc0[1])^2 + (nb$c[ok] - rc0[2])^2
    cell[i] <- cand[ok][which.min(d)]
  }
}
lab <- data.frame(cell = cell, class = tr_sites$class, p = prio[match(tr_sites$class, keys)])
lab <- lab[!is.na(lab$cell), ]
lab <- lab[order(lab$cell, -lab$p), ]; lab <- lab[!duplicated(lab$cell), ]
df$y <- 0L
df$y[match(lab$cell, df$cell)] <- match(lab$class, keys)
logf("labelled cells: %s", paste(names(table(df$y)), table(df$y), sep = "=", collapse = " "))
logf("training sites: %d; outside grid: %d; no land cell within 150 m: %d; snapped from water: %d",
     length(cell), sum(outside), sum(is.na(cell) & !outside), length(off) - sum(is.na(cell[off]) & !outside[off]))

# Spatial blocks for cross-validation
bk <- cfg$cv$block_km * 1000
df$block <- paste(floor(df$e / bk), floor(df$n / bk))
ub <- unique(df$block)
fold_of <- setNames(sample(rep_len(seq_len(cfg$cv$folds), length(ub))), ub)
df$fold <- fold_of[df$block]

saveRDS(list(df = df, grid_ext = as.vector(ext(grid)), grid_dim = dim(grid)[1:2], cell_m = s,
             core = core_win, crs = "EPSG:3857"), path_derived("cells.rds"))
logf("cells: %d land cells (%d in core)", nrow(df), sum(df$core))
