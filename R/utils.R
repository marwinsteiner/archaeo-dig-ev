# Shared helpers: configuration, paths, logging, public-data clients.

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(yaml)
  library(jsonlite)
})

cfg <- yaml::read_yaml("config.yml")

path_raw     <- function(...) file.path("data", "raw", ...)
path_derived <- function(...) file.path("data", "derived", ...)
path_out     <- function(...) file.path("outputs", ...)
for (d in c(path_raw(), path_derived(), path_out())) dir.create(d, recursive = TRUE, showWarnings = FALSE)

logf <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n")

`%||%` <- function(a, b) if (is.null(a)) b else a

study_bbox <- function(buffer = 0) {
  b <- cfg$study_area$bbox_bng
  c(xmin = b[1] - buffer, ymin = b[2] - buffer, xmax = b[3] + buffer, ymax = b[4] + buffer)
}

study_poly <- function(buffer = 0, crs = 27700) {
  b <- study_bbox(buffer)
  p <- st_as_sfc(st_bbox(b, crs = st_crs(27700)))
  if (crs != 27700) p <- st_transform(p, crs)
  p
}

# Download a URL once; reuse the cached copy on later runs.
fetch_once <- function(url, dest, query = NULL, quiet = TRUE) {
  if (file.exists(dest) && file.size(dest) > 0) return(dest)
  if (!is.null(query)) url <- paste0(url, "?", paste(names(query), vapply(query, URLencode, "", reserved = TRUE), sep = "=", collapse = "&"))
  tmp <- paste0(dest, ".part")
  ok <- tryCatch({ utils::download.file(url, tmp, mode = "wb", quiet = quiet); TRUE }, error = function(e) { message(e$message); FALSE })
  if (!ok) stop("download failed: ", url)
  file.rename(tmp, dest)
  dest
}

# ---------------------------------------------------------------------------
# ArcGIS REST (Historic Environment Scotland). These services cap each response
# at 1000 records and do not paginate, so the envelope is split recursively until
# every tile returns under the cap.
# ---------------------------------------------------------------------------
arcgis_query_envelope <- function(base, env, fields = "*", depth = 0) {
  q <- list(where = "1=1", geometry = paste(env, collapse = ","), geometryType = "esriGeometryEnvelope",
            inSR = "27700", spatialRel = "esriSpatialRelIntersects", outFields = fields,
            returnGeometry = "false", f = "json")
  url <- paste0(base, "/query?", paste(names(q), vapply(q, URLencode, "", reserved = TRUE), sep = "=", collapse = "&"))
  tmp <- tempfile(fileext = ".json")
  for (attempt in 1:4) {
    ok <- tryCatch({ utils::download.file(url, tmp, mode = "wb", quiet = TRUE); TRUE }, error = function(e) FALSE)
    if (ok) break
    Sys.sleep(2 * attempt)
  }
  if (!ok) stop("ArcGIS query failed: ", url)
  x <- jsonlite::read_json(tmp)
  if (!is.null(x$error)) stop("ArcGIS error: ", x$error$message)
  if (isTRUE(x$exceededTransferLimit)) {
    mx <- (env[1] + env[3]) / 2; my <- (env[2] + env[4]) / 2
    subs <- list(c(env[1], env[2], mx, my), c(mx, env[2], env[3], my),
                 c(env[1], my, mx, env[4]), c(mx, my, env[3], env[4]))
    return(do.call(rbind, lapply(subs, arcgis_query_envelope, base = base, fields = fields, depth = depth + 1)))
  }
  if (length(x$features) == 0) return(NULL)
  rows <- lapply(x$features, function(f) lapply(f$attributes, function(v) if (is.null(v)) NA else v))
  as.data.frame(data.table::rbindlist(rows, fill = TRUE))
}

arcgis_query_tiled <- function(base, bbox, tile = 6000, fields = "*") {
  xs <- seq(bbox[["xmin"]], bbox[["xmax"]], by = tile); if (tail(xs, 1) < bbox[["xmax"]]) xs <- c(xs, bbox[["xmax"]])
  ys <- seq(bbox[["ymin"]], bbox[["ymax"]], by = tile); if (tail(ys, 1) < bbox[["ymax"]]) ys <- c(ys, bbox[["ymax"]])
  out <- list()
  for (i in seq_len(length(xs) - 1)) for (j in seq_len(length(ys) - 1)) {
    out[[length(out) + 1]] <- arcgis_query_envelope(base, c(xs[i], ys[j], xs[i + 1], ys[j + 1]), fields)
  }
  d <- as.data.frame(data.table::rbindlist(out, fill = TRUE))
  # Envelope intersects are inclusive on shared edges: drop duplicates.
  id <- intersect(c("CANMOREID", "FID", "OBJECTID"), names(d))[1]
  d[!duplicated(d[[id]]), , drop = FALSE]
}

# ---------------------------------------------------------------------------
# Ordnance Survey grid reference ("NR 8351 9772") from BNG eastings/northings.
# ---------------------------------------------------------------------------
os_gridref <- function(e, n, digits = 4) {
  letters25 <- c(LETTERS[1:8], LETTERS[10:26])            # no "I"
  vapply(seq_along(e), function(i) {
    E <- e[i]; N <- n[i]
    e100k <- floor(E / 1e5); n100k <- floor(N / 1e5)
    l1 <- (19 - n100k) - (19 - n100k) %% 5 + floor((e100k + 10) / 5)
    l2 <- ((19 - n100k) * 5) %% 25 + e100k %% 5
    sq <- paste0(letters25[l1 + 1], letters25[l2 + 1])
    div <- 10^(5 - digits)
    sprintf("%s %0*d %0*d", sq, digits, as.integer(floor((E %% 1e5) / div)), digits, as.integer(floor((N %% 1e5) / div)))
  }, "")
}
