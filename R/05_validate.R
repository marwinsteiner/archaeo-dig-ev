# 05 - Spatial block cross-validation.
# The landscape is cut into square blocks (cfg$cv$block_km) assigned to folds; each
# fold's model never sees its held-out blocks. Predictions use the *observed* effort
# covariates, because held-out records carry the same recording bias.

source("R/utils.R")
source("R/model.R")
suppressPackageStartupMessages(library(parallel))

cl_df <- readRDS(path_derived("cells.rds"))$df
dfv   <- prep_vars(cl_df)
folds <- sort(unique(cl_df$fold))

proj_dir <- normalizePath(".")
pc <- makeCluster(length(folds))
clusterExport(pc, "proj_dir")
t0 <- Sys.time()
res <- parLapply(pc, folds, function(f) {
  setwd(proj_dir); source("R/utils.R"); source("R/model.R")
  df  <- readRDS(path_derived("cells.rds"))$df
  dfv <- prep_vars(df)
  train <- dfv[df$fold != f, ]
  cc  <- case_control(train, round(cfg$model$n_background * mean(df$fold != f)), cfg$model$seed + f)
  fit <- fit_model(cc$data, nthreads = 1)
  te  <- which(df$fold == f)
  list(fold = f, idx = te, P = predict_probs(fit, dfv[te, ], cc$log_f))
})
stopCluster(pc)
logf("CV fits took %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))

P <- matrix(NA_real_, nrow(dfv), K1)
for (r in res) P[r$idx, ] <- r$P
y <- dfv$y
V <- value_weights()$V
ev <- as.vector(P %*% V)

# Discrimination: each class against unrecorded cells, and any site against none.
per_class <- data.frame(
  key = class_keys, label = class_labels,
  n_sites = vapply(seq_len(K1), function(k) sum(y == k), 0),
  auc = vapply(seq_len(K1), function(k) { s <- y %in% c(0, k); auc(P[s, k], y[s] == k) }, 0),
  expected = colSums(P), observed = vapply(seq_len(K1), function(k) sum(y == k), 0)
)
any_auc <- auc(rowSums(P), y > 0)
ev_auc  <- auc(ev, y > 0)

# Type discrimination among site cells: does the model put the right type first?
site <- y > 0
type_acc <- mean(max.col(P[site, , drop = FALSE]) == y[site])
type_base <- max(table(y[site])) / sum(site)

# Capture curve (Kvamme): share of held-out sites (and of their value) inside the
# top x% of land ranked by out-of-fold expected value.
o <- order(ev, decreasing = TRUE)
area <- seq_along(o) / length(o)
cap_n <- cumsum(site[o]) / sum(site)
val <- ifelse(site, V[pmax(y, 1)], 0)
cap_v <- cumsum(val[o]) / sum(val)
grid_pts <- c(0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)
at <- function(cap, a) if (a == 0) 0 else cap[max(1, round(a * length(cap)))]
curve <- data.frame(area = grid_pts, sites = vapply(grid_pts, at, 0, cap = cap_n), value = vapply(grid_pts, at, 0, cap = cap_v))
gain <- function(a) 1 - a / at(cap_n, a)
gains <- data.frame(area = c(0.05, 0.1, 0.2), sites_captured = vapply(c(0.05, 0.1, 0.2), at, 0, cap = cap_n),
                    kvamme_gain = vapply(c(0.05, 0.1, 0.2), gain, 0))

per_fold <- do.call(rbind, lapply(res, function(r) {
  yy <- y[r$idx]; pp <- r$P
  data.frame(fold = r$fold, n_sites = sum(yy > 0), auc_any = auc(rowSums(pp), yy > 0))
}))

cv <- list(block_km = cfg$cv$block_km, folds = length(folds), auc_any = any_auc, auc_ev = ev_auc,
           type_accuracy = type_acc, type_baseline = type_base,
           per_class = per_class, capture = curve, gains = gains, per_fold = per_fold)
saveRDS(cv, path_derived("cv.rds"))
writeLines(jsonlite::toJSON(cv, auto_unbox = TRUE, digits = 4, pretty = TRUE), path_out("cv_metrics.json"))
print(per_class); print(gains); print(per_fold)
logf("AUC any-site %.3f | EV-ranked %.3f | type accuracy %.2f (baseline %.2f)", any_auc, ev_auc, type_acc, type_base)
