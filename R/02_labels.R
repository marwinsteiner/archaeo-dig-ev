# 02 - Turn Canmore records into mutually exclusive archaeological classes,
#      and assemble the set of locations that have already been dug or evaluated.

source("R/utils.R")

cls  <- cfg$classes
keys <- vapply(cls, `[[`, "", "key")
prio <- vapply(cls, function(k) as.numeric(k$priority), 0)

# Split "CAIRN (BRONZE AGE), CIST(S) (BRONZE AGE)(POSSIBLE)" into components at
# top-level commas, then each component into a type name and a period string.
parse_sitetype <- function(s) {
  comp <- trimws(strsplit(s, ",\\s*(?![^()]*\\))", perl = TRUE)[[1]])
  typ  <- trimws(sub("\\s*\\(.*$", "", comp))
  par  <- regmatches(comp, gregexpr("\\(([^()]*)\\)", comp))
  per  <- vapply(par, function(p) { p <- setdiff(p, c("(S)", "(POSSIBLE)", "(PROBABLE)")); trimws(gsub("[()]", " ", paste(p, collapse = " "))) }, "")
  data.frame(type = typ, period = gsub("\\s+", " ", per), stringsAsFactors = FALSE)
}

classify_component <- function(type, period) {
  hits <- vapply(cls, function(k) {
    m <- grepl(paste0(k$types, "\\b"), type) && grepl(k$periods, period)
    if (!m && !is.null(k$extra_types)) m <- grepl(paste0(k$extra_types, "\\b"), type) && grepl(k$extra_periods, period)
    if (m && !is.null(k$exclude_types)) m <- !grepl(k$exclude_types, type)
    m
  }, TRUE)
  if (!any(hits)) return(NA_character_)
  keys[hits][which.max(prio[hits])]
}

classify_record <- function(s) {
  if (is.na(s) || s == "") return(NA_character_)
  p <- parse_sitetype(s)
  k <- mapply(classify_component, p$type, p$period, USE.NAMES = FALSE)
  k <- k[!is.na(k)]
  if (!length(k)) return(NA_character_)
  k[which.max(prio[match(k, keys)])]
}

acc_m <- function(a) {
  out <- rep(NA_real_, length(a))
  out[grepl("nearest 1m", a)] <- 1; out[grepl("nearest 10m", a)] <- 10
  out[grepl("nearest 100m", a)] <- 100; out[grepl("nearest 1km", a)] <- 1000
  out[grepl("General", a)] <- 5000
  out
}

cm <- data.table::fread(path_raw("canmore_points.csv"))
cm$class <- vapply(cm$SITETYPE, classify_record, "")
cm$accuracy_m <- acc_m(cm$ACCURACY)
cm$is_event <- grepl("NO CLASS \\(EVENT\\)", cm$SITETYPE)
sites <- st_as_sf(cm, coords = c("XCOORD", "YCOORD"), crs = 27700, remove = FALSE)

# Already investigated: sites with radiocarbon determinations (dated material almost
# always comes from excavation) and Canmore fieldwork-event records.
rc <- data.table::fread(path_raw("radiocarbon_index.csv"))
inv <- rbind(
  data.frame(source = "Radiocarbon-dated (excavated)", name = rc$NMRSNAME, canmore_id = rc$CANMOREID, x = rc$X, y = rc$Y, url = rc$URL),
  data.frame(source = "Fieldwork event (evaluated)", name = cm$NMRSNAME[cm$is_event], canmore_id = cm$CANMOREID[cm$is_event],
             x = cm$XCOORD[cm$is_event], y = cm$YCOORD[cm$is_event], url = cm$URL[cm$is_event]))
inv <- st_as_sf(inv, coords = c("x", "y"), crs = 27700, remove = FALSE)
sites$excavated <- sites$CANMOREID %in% rc$CANMOREID

st_write(sites, path_derived("sites.gpkg"), delete_dsn = TRUE, quiet = TRUE)
st_write(inv, path_derived("investigated.gpkg"), delete_dsn = TRUE, quiet = TRUE)

tab <- table(class = sites$class, accurate = sites$accuracy_m <= cfg$max_accuracy_m, useNA = "ifany")
print(tab)
data.table::fwrite(as.data.frame(tab), path_out("class_counts.csv"))
logf("labelled %d of %d records; %d investigated locations", sum(!is.na(sites$class)), nrow(sites), nrow(inv))
