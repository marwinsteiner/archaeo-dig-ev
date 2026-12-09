# 07 - Package everything the web map needs into docs/:
#   docs/data.js       model surfaces (quantised, deflate-compressed, base64), vectors, evidence
#   docs/basemap.png   hillshade basemap rendered from the Copernicus DEM + OSM land cover
#   docs/index.html    copied from web/index.html (static app)

source("R/utils.R")
source("R/model.R")

pr   <- readRDS(path_derived("pred.rds"))
cvm  <- readRDS(path_derived("cv.rds"))
fr   <- readRDS(path_derived("fit.rds")); fit <- fr$fit
cl   <- readRDS(path_derived("cells.rds"))
core <- pr$core; nx <- pr$nx; ny <- pr$ny; cw <- pr$cw; s <- cw$cell_m
dir.create("docs", showWarnings = FALSE)

# ---- Geometry of the core window -------------------------------------------------------------------
ge <- pr$grid_ext                                   # xmin, xmax, ymin, ymax (EPSG:3857)
x0 <- ge[1] + cw$col0 * s; x1 <- x0 + nx * s
y1 <- ge[4] - cw$row0 * s; y0 <- y1 - ny * s
ll <- sf_project("EPSG:3857", "EPSG:4326", rbind(c(x0, y0), c(x1, y1)))
bounds <- list(south = ll[1, 2], west = ll[1, 1], north = ll[2, 2], east = ll[2, 1])
core_ext <- ext(x0, x1, y0, y1)
win <- function(v, fill = 0) { a <- rep(fill, nx * ny); a[core$j] <- v; a }
clamp8 <- function(v) as.integer(pmin(255, pmax(0, round(v))))

# ---- Raster layers: one Uint8 plane each ----------------------------------------------------------------
Pmax <- apply(pr$Pm, 2, max)
planes <- list()
for (k in seq_len(K1)) planes[[paste0("p_", class_keys[k])]] <- clamp8(win(255 * sqrt(pr$Pm[, k] / Pmax[k])))
cmin <- min(core$cost); cmax <- max(core$cost)
planes$cost   <- clamp8(win(255 * log(core$cost / cmin) / log(cmax / cmin)))
planes$mask   <- clamp8(win(core$mask, 3))
planes$pnet   <- clamp8(win(255 * core$pnet))
planes$elev   <- clamp8(win(pmax(0, core$elev) / 2))
planes$slope  <- clamp8(win(core$slope))
planes$water  <- clamp8(win(core$water_min))
planes$access <- clamp8(win(core$access_min))
peat <- (core$soc >= cfg$cost$peat_soc_threshold) | (core$wetland == 1)
planes$flags  <- clamp8(win(1 * (core$forest == 1) + 2 * peat))
raw <- as.raw(unlist(planes, use.names = FALSE))
packed <- base64enc::base64encode(memCompress(raw, type = "gzip"))
logf("raster planes: %d x %.0f KB raw -> %.0f KB packed", length(planes), nx * ny / 1024, nchar(packed) / 1024)

# ---- Basemap: hillshade x hypsometric tint, sea, lochs, forest ---------------------------------------------
fine <- rast(core_ext, res = s / 2, crs = "EPSG:3857")
hs   <- project(rast(path_derived("hillshade_bng.tif")), fine, method = "bilinear")
dem  <- project(rast(path_raw("dem_bng30.tif")), fine, method = "bilinear")
cov  <- rast(path_derived("cov_bng.tif"))
wet  <- project(cov[[c("sea", "loch", "forest")]], fine, method = "near")
h  <- values(hs)[, 1]; h[is.na(h)] <- 1
e  <- pmin(1, pmax(0, values(dem)[, 1] / 450))
sh <- 0.62 + 0.38 * pmin(1, pmax(0, h))
lo <- c(236, 236, 226); hi <- c(214, 205, 190)                # low ground -> upland, warm greys
rgbv <- sapply(1:3, function(i) (lo[i] + (hi[i] - lo[i]) * e) * sh)
fo <- values(wet$forest)[, 1] %in% 1
rgbv[fo, ] <- rgbv[fo, ] * 0.88 + outer(sh[fo], c(170, 196, 160) * 0.12)
sea  <- values(wet$sea)[, 1] %in% 1;  rgbv[sea, ]  <- matrix(c(214, 226, 233), sum(sea), 3, byrow = TRUE)
loch <- values(wet$loch)[, 1] %in% 1; rgbv[loch, ] <- matrix(c(196, 216, 228), sum(loch), 3, byrow = TRUE)
bm <- rast(fine, nlyrs = 3); values(bm) <- round(pmin(255, pmax(0, rgbv)))
writeRaster(bm, "docs/basemap.png", datatype = "INT1U", filetype = "PNG", overwrite = TRUE, gdal = c("WORLDFILE=NO"))
unlink(list.files("docs", "basemap\\.png\\.aux\\.xml$", full.names = TRUE))

# ---- Vectors (WGS84, rounded) ----------------------------------------------------------------------------
clip_poly <- study_poly(500, 27700)
to_geo <- function(x, props, tol = 0) {
  x <- st_intersection(st_make_valid(x), clip_poly)
  if (tol > 0) x <- st_simplify(x, dTolerance = tol, preserveTopology = TRUE)
  x <- x[!st_is_empty(x), ]
  x <- st_transform(x, 4326)
  x <- x[, intersect(props, names(x))]
  tmp <- tempfile(fileext = ".geojson")
  st_write(x, tmp, driver = "GeoJSON", layer_options = c("COORDINATE_PRECISION=5", "RFC7946=YES"), quiet = TRUE)
  jsonlite::read_json(tmp)
}
hw <- st_read(path_raw("osm_highway.gpkg"), "lines", quiet = TRUE)
hw$cls <- ifelse(hw$highway %in% c("trunk", "primary", "secondary", "trunk_link", "primary_link", "secondary_link"), "major",
          ifelse(hw$highway %in% c("tertiary", "unclassified", "residential", "living_street", "service"), "minor",
          ifelse(hw$highway %in% "track", "track", ifelse(hw$highway %in% c("path", "footway", "bridleway"), "path", NA))))
roads <- to_geo(hw[!is.na(hw$cls), ], c("cls", "name"), tol = 6)
ww <- st_read(path_raw("osm_waterway.gpkg"), "lines", quiet = TRUE)
ww <- ww[ww$waterway %in% c("river", "stream", "canal"), ]; ww$cls <- ww$waterway
water <- to_geo(ww, c("cls", "name"), tol = 6)
pl <- st_read(path_raw("osm_place.gpkg"), "points", quiet = TRUE)
pl <- pl[pl$place %in% c("town", "village", "hamlet") & !is.na(pl$name), ]
places <- to_geo(pl, c("name", "place"))

sm <- st_transform(st_read(path_raw("scheduled_monuments.geojson"), quiet = TRUE), 27700)
scheduled <- to_geo(sm, c("DES_REF", "DES_TITLE", "LINK"), tol = 2)

sites <- st_read(path_derived("sites.gpkg"), quiet = TRUE)
sites <- sites[!is.na(sites$class), ]
sites <- sites[st_intersects(sites, study_poly(200, 27700), sparse = FALSE)[, 1], ]
in_sm <- lengths(st_intersects(sites, st_buffer(sm, 5))) > 0
sites$status <- ifelse(sites$excavated, "excavated", ifelse(in_sm, "scheduled", "recorded"))
sites$name <- tools::toTitleCase(tolower(sites$NMRSNAME))
sites$type <- sapply(strsplit(sites$SITETYPE, ",\\s*(?![^()]*\\))", perl = TRUE), function(z) paste(head(z, 2), collapse = "; "))
sites$acc <- sites$accuracy_m
sites$id <- sites$CANMOREID
known <- to_geo(sites, c("id", "name", "class", "type", "status", "acc", "URL"))

inv <- st_read(path_derived("investigated.gpkg"), quiet = TRUE)
inv <- inv[st_intersects(inv, study_poly(200, 27700), sparse = FALSE)[, 1], ]
inv$name <- tools::toTitleCase(tolower(inv$name))
investigated <- to_geo(inv, c("name", "source", "url"))

# ---- Candidate blocks --------------------------------------------------------------------------------------------
pl_bng <- st_read(path_raw("osm_place.gpkg"), "points", quiet = TRUE)
pl_bng <- pl_bng[pl_bng$place %in% c("town", "village", "hamlet", "locality", "farm") & !is.na(pl_bng$name), ]
tr_sites <- st_read(path_derived("sites.gpkg"), quiet = TRUE); tr_sites <- tr_sites[!is.na(tr_sites$class), ]
hb <- cfg$zones$block_cells %/% 2
S_exp <- min(200, cfg$model$n_draws)
blocks <- lapply(pr$blocks, function(b) {
  cells <- core[b$cells, ]
  bx0 <- x0 + (b$c - hb - 1) * s; bx1 <- x0 + (b$c + hb) * s
  by1 <- y1 - (b$r - hb - 1) * s; by0 <- y1 - (b$r + hb) * s
  corners <- sf_project("EPSG:3857", "EPSG:4326", rbind(c(bx0, by0), c(bx1, by1)))
  ctr_m <- c((bx0 + bx1) / 2, (by0 + by1) / 2)
  ctr_bng <- sf_project("EPSG:3857", "EPSG:27700", rbind(ctr_m))
  ctr_ll <- sf_project("EPSG:3857", "EPSG:4326", rbind(ctr_m))
  pt <- st_sfc(st_point(ctr_bng[1, ]), crs = 27700)
  d <- as.numeric(st_distance(pt, pl_bng)); near <- which.min(d)
  nb <- tr_sites[as.numeric(st_distance(tr_sites, pt)) <= 300, ]
  list(rank = b$rank, gridref = os_gridref(ctr_bng[1, 1], ctr_bng[1, 2], 4),
       lat = ctr_ll[1, 2], lng = ctr_ll[1, 1],
       sw = c(corners[1, 2], corners[1, 1]), ne = c(corners[2, 2], corners[2, 1]),
       place = pl_bng$name[near], place_km = round(d[near] / 1000, 1),
       open_ha = round(nrow(cells) * cfg$study_area$res_m^2 / 1e4, 2),
       cost = round(sum(cells$cost)), n_cells = nrow(cells),
       elev = round(mean(cells$elev)), slope = round(mean(cells$slope), 1),
       water_min = round(mean(cells$water_min), 1), access_min = round(mean(cells$access_min), 1),
       forest = round(mean(cells$forest), 2), peat = round(mean(peat[b$cells]), 2),
       known_nearby = as.list(table(factor(nb$class, levels = class_keys))), known_in = as.list(b$known_in),
       totals = round(b$totals[seq_len(S_exp), , drop = FALSE], 4))
})

# ---- Evidence for the model card ------------------------------------------------------------------------------------
dfv_core <- prep_vars(cl$df[cl$df$core, ])
med <- as.data.frame(lapply(dfv_core, median))
Vp <- vcov(fit, unconditional = TRUE)
effect_vars <- list(elev = list(lab = "Elevation", unit = "m", f = identity),
                    slope = list(lab = "Slope", unit = "°", f = identity),
                    tpi300 = list(lab = "Local prominence", unit = "m", f = identity),
                    log_water = list(lab = "Walk to fresh water", unit = "min", f = function(v) exp(v) - 1),
                    log_dcoast = list(lab = "Distance to coast", unit = "km", f = function(v) exp(v) - 0.03),
                    vis = list(lab = "Visibility", unit = "% of landscape", f = function(v) 100 * v^2))
effects <- lapply(names(effect_vars), function(v) {
  xs <- seq(quantile(dfv_core[[v]], 0.02), quantile(dfv_core[[v]], 0.98), length.out = 40)
  nd <- med[rep(1, 40), ]; nd[[v]] <- xs
  X <- predict(fit, set_effort(nd, fr$effort_ref), type = "lpmatrix")
  base <- predict(fit, set_effort(med, fr$effort_ref), type = "lpmatrix")
  curves <- lapply(seq_len(K1), function(k) {
    lab <- if (k == 1) sprintf("s(%s)", v) else sprintf("s.%d(%s)", k - 1, v)
    sm <- fit$smooth[[which(vapply(fit$smooth, `[[`, "", "label") == lab)]]
    idx <- sm$first.para:sm$last.para
    D <- sweep(X[, idx, drop = FALSE], 2, base[1, idx])
    f <- as.vector(D %*% coef(fit)[idx]); se <- sqrt(pmax(0, rowSums((D %*% Vp[idx, idx]) * D)))
    list(f = round(f, 3), se = round(se, 3))
  })
  list(var = v, label = effect_vars[[v]]$lab, unit = effect_vars[[v]]$unit, x = round(effect_vars[[v]]$f(xs), 3), classes = curves)
})

cf <- coef(fit); se_all <- sqrt(diag(Vp)); nms <- names(cf)
pick <- function(term, k) { nm <- if (k == 1) term else sprintf("%s.%d", term, k - 1); i <- match(nm, nms); c(est = unname(cf[i]), se = unname(se_all[i])) }
effort <- lapply(seq_len(K1), function(k) {
  f <- pick("forest", k); r <- pick("log_droad", k)
  list(key = class_keys[k],
       forest_hidden = round(1 - exp(f[["est"]]), 3), forest_lo = round(1 - exp(f[["est"]] + 1.96 * f[["se"]]), 3), forest_hi = round(1 - exp(f[["est"]] - 1.96 * f[["se"]]), 3),
       road_doubling = round(exp(r[["est"]] * log(2)), 3))
})

y_core <- cl$df$y[cl$df$core]
recorded <- vapply(seq_len(K1), function(k) sum(y_core == k), 0)
expected <- colSums(pr$Pm)
classes <- lapply(seq_len(K1), function(k) {
  c(cfg$classes[[k]][c("key", "label", "note")],
    list(V = round(pr$V[[k]]), ahp = round(pr$ahp$w[k], 4), pmax = Pmax[[k]],
         n_train = sum(cl$df$y == k), recorded_core = recorded[k], expected_core = round(expected[k], 1)))
})

open <- core$mask == 0
summary <- list(
  study_area = cfg$study_area$name, generated = format(Sys.Date()),
  land_ha = round(nrow(core) * 0.09), open_ha = round(sum(open) * 0.09),
  scheduled_ha = round(sum(core$mask == 1) * 0.09), investigated_ha = round(sum(core$mask == 2) * 0.09),
  n_records = nrow(st_read(path_derived("sites.gpkg"), quiet = TRUE)), n_train = sum(cl$df$y > 0),
  zone_area = as.list(round(pr$zone_area, 4)), capture = cfg$zones$capture,
  dev_expl = round(summary(fit)$dev.expl, 4), log_f = fr$log_f,
  effort_reference = list(dist_road_m = round(exp(fr$effort_ref$log_droad) - 30), forest = fr$effort_ref$forest),
  ahp_cr = round(pr$ahp$CR, 3), anchor = cfg$value$anchor_gbp,
  cost = cfg$cost, block = list(cells = cfg$zones$block_cells, m = cfg$zones$block_cells * cfg$study_area$res_m),
  default_budget = cfg$zones$default_budget_gbp, draws = S_exp,
  cmin = cmin, cmax = cmax, cell_m = cfg$study_area$res_m, repo = "https://github.com/marwinsteiner/archaeo-dig-ev"
)

out <- list(summary = summary, bounds = bounds, nx = nx, ny = ny, planes = names(planes), packed = packed,
            classes = classes, blocks = blocks, cv = cvm, effects = effects, effort = effort,
            roads = roads, water = water, places = places, scheduled = scheduled, known = known, investigated = investigated)
js <- paste0("window.DIG=", jsonlite::toJSON(out, auto_unbox = TRUE, digits = NA, null = "null", na = "null"), ";\n")
writeLines(js, "docs/data.js", useBytes = TRUE)
file.copy("web/index.html", "docs/index.html", overwrite = TRUE)
logf("docs/data.js %.1f MB, docs/basemap.png %.1f MB", file.size("docs/data.js") / 2^20, file.size("docs/basemap.png") / 2^20)
