# 01 - Download every input from public, openly licensed sources.
#   Canmore points + Scottish Radiocarbon Index + Scheduled Monuments  (Historic Environment Scotland, OGL v3)
#   Copernicus GLO-30 DEM                                               (ESA/Copernicus, free licence, AWS Open Data)
#   OpenStreetMap roads, water, forest, buildings, places               (ODbL, via Overpass)
#   SoilGrids 2.0 topsoil properties                                     (ISRIC, CC-BY 4.0)
# Everything is cached in data/raw; re-running only fetches what is missing.

source("R/utils.R")
suppressPackageStartupMessages(library(osmdata))

bb  <- study_bbox()
bbw <- study_bbox(buffer = 3000)   # wider frame for terrain operations and distances

# ---- Historic Environment Scotland -------------------------------------------
hes <- "https://inspire.hes.scot/arcgis/rest/services"
if (!file.exists(path_raw("canmore_points.csv"))) {
  logf("Canmore points ...")
  cm <- arcgis_query_tiled(paste0(hes, "/CANMORE/Canmore_Points/MapServer/0"), bbw, tile = 6000,
                           fields = "CANMOREID,SITENUMBER,NMRSNAME,BROADCLASS,SITETYPE,FORM,ACCURACY,XCOORD,YCOORD,URL,LICENCE")
  data.table::fwrite(cm, path_raw("canmore_points.csv"))
}
if (!file.exists(path_raw("radiocarbon_index.csv"))) {
  logf("Scottish Radiocarbon Index ...")
  rc <- arcgis_query_tiled(paste0(hes, "/CANMORE/Scottish_Radiocarbon_Index/MapServer/0"), bbw, tile = 12000,
                           fields = "CANMOREID,NMRSNAME,SITETYPE,ACCURACY,X,Y,URL,URL_C14")
  data.table::fwrite(rc, path_raw("radiocarbon_index.csv"))
}
if (!file.exists(path_raw("scheduled_monuments.geojson"))) {
  logf("Scheduled monuments ...")
  fetch_once(paste0(hes, "/HES/Scheduled_Monuments/MapServer/0/query"), path_raw("scheduled_monuments.geojson"),
             query = list(where = "1=1", geometry = paste(bbw, collapse = ","), geometryType = "esriGeometryEnvelope",
                          inSR = "27700", spatialRel = "esriSpatialRelIntersects",
                          outFields = "DES_REF,DES_TITLE,LINK,CATEGORY", returnGeometry = "true", f = "geojson"))
  sm <- st_read(path_raw("scheduled_monuments.geojson"), quiet = TRUE)
  logf("  %d scheduled monuments", nrow(sm))
}

# ---- Copernicus GLO-30 DEM -----------------------------------------------------
if (!file.exists(path_raw("dem_bng30.tif"))) {
  logf("Copernicus GLO-30 DEM ...")
  ll <- st_bbox(study_poly(buffer = 4000, crs = 4326))
  tiles <- expand.grid(lat = floor(ll["ymin"]):floor(ll["ymax"]), lon = floor(ll["xmin"]):floor(ll["xmax"]))
  srcs <- apply(tiles, 1, function(t) {
    lat <- t[["lat"]]; lon <- t[["lon"]]
    nm <- sprintf("Copernicus_DSM_COG_10_%s%02d_00_%s%03d_00_DEM", ifelse(lat >= 0, "N", "S"), abs(lat), ifelse(lon >= 0, "E", "W"), abs(lon))
    sprintf("/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/%s/%s.tif", nm, nm)
  })
  win <- ext(ll["xmin"], ll["xmax"], ll["ymin"], ll["ymax"])
  parts <- lapply(srcs, function(s) crop(rast(s), win))
  dem_ll <- if (length(parts) == 1) parts[[1]] else do.call(mosaic, parts)
  tmpl <- rast(ext(bbw[["xmin"]], bbw[["xmax"]], bbw[["ymin"]], bbw[["ymax"]]), res = cfg$study_area$res_m, crs = "EPSG:27700")
  dem <- project(dem_ll, tmpl, method = "bilinear")
  names(dem) <- "elev"
  writeRaster(dem, path_raw("dem_bng30.tif"), overwrite = TRUE)
}

# ---- OpenStreetMap -------------------------------------------------------------
osm_bb <- as.numeric(st_bbox(study_poly(buffer = 3000, crs = 4326)))
osm_get <- function(key, value = NULL, file) {
  dest <- path_raw(file)
  if (file.exists(dest)) return(invisible(dest))
  logf("OSM %s=%s ...", key, paste(value, collapse = "|"))
  for (attempt in 1:4) {
    res <- tryCatch({
      q <- opq(osm_bb, timeout = 180) |> add_osm_feature(key = key, value = value)
      osmdata_sf(q)
    }, error = function(e) { message("  retry: ", conditionMessage(e)); NULL })
    if (!is.null(res)) break
    Sys.sleep(15 * attempt)
  }
  if (is.null(res)) stop("Overpass query failed for ", key)
  keep <- c("osm_id", "name", key, "highway", "waterway", "natural", "landuse", "water", "place", "intermittent", "tracktype")
  grab <- function(x) { if (is.null(x) || nrow(x) == 0) return(NULL); x <- x[, intersect(keep, names(x))]; st_transform(x, 27700) }
  layers <- list(points = grab(res$osm_points[!is.na(res$osm_points[[key]]), ]), lines = grab(res$osm_lines),
                 polygons = grab(res$osm_polygons), multipolygons = grab(res$osm_multipolygons),
                 multilines = grab(res$osm_multilines))
  first <- TRUE
  for (nm in names(layers)) if (!is.null(layers[[nm]])) {
    st_write(layers[[nm]], dest, layer = nm, quiet = TRUE, append = !first, delete_dsn = first)
    first <- FALSE
  }
  if (first) st_write(st_sf(geometry = st_sfc(crs = 27700)), dest, layer = "empty", quiet = TRUE)
  Sys.sleep(5)  # be polite to the public Overpass instance
  invisible(dest)
}
osm_get("highway", NULL, "osm_highway.gpkg")
osm_get("waterway", c("river", "stream", "canal", "ditch", "drain"), "osm_waterway.gpkg")
osm_get("natural", c("water", "wetland", "wood", "spring", "coastline", "bare_rock", "scrub", "heath"), "osm_natural.gpkg")
osm_get("landuse", c("forest", "farmland", "meadow", "grass", "residential", "quarry"), "osm_landuse.gpkg")
osm_get("building", NULL, "osm_building.gpkg")
osm_get("place", c("town", "village", "hamlet", "isolated_dwelling", "locality", "farm"), "osm_place.gpkg")

# ---- SoilGrids 2.0 -------------------------------------------------------------
for (v in c("soc", "phh2o", "clay")) {
  dest <- path_raw(sprintf("soil_%s.tif", v))
  if (file.exists(dest)) next
  logf("SoilGrids %s ...", v)
  r <- rast(sprintf("/vsicurl/https://files.isric.org/soilgrids/latest/data/%s/%s_0-5cm_mean.vrt", v, v))
  win <- ext(project(ext(bbw[["xmin"]] - 2000, bbw[["xmax"]] + 2000, bbw[["ymin"]] - 2000, bbw[["ymax"]] + 2000), "EPSG:27700", crs(r)))
  rc <- crop(r, win)
  out <- project(rc, rast(ext(bbw[["xmin"]], bbw[["xmax"]], bbw[["ymin"]], bbw[["ymax"]]), res = 250, crs = "EPSG:27700"), method = "bilinear")
  names(out) <- v
  writeRaster(out, dest, overwrite = TRUE)
}

logf("fetch complete")
