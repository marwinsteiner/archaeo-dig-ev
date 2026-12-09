# Shared model code: the spatial multinomial logit
#   P_ik = exp(X_i b_k + u_ik) / (1 + sum_m exp(X_i b_m + u_im)),  k = 1..K-1, k = 0 baseline
# fitted with mgcv's multinom family. u_ik is a thin-plate spline s(x, y) per class
# (a low-rank Gaussian-process-like spatial random effect); effort terms enter each
# linear predictor and are fixed at a reference value for prediction.

suppressPackageStartupMessages(library(mgcv))

class_keys   <- vapply(cfg$classes, `[[`, "", "key")
class_labels <- vapply(cfg$classes, `[[`, "", "label")
K1 <- length(class_keys)          # number of non-baseline classes (K - 1)

prep_vars <- function(df) {
  data.frame(
    y          = df$y,
    elev       = df$elev,
    slope      = df$slope,
    tpi300     = df$tpi300,
    tpi1000    = df$tpi1000,
    log_water  = log(df$water_min + 1),
    log_dcoast = log(df$dcoast / 1000 + 0.03),
    vis        = sqrt(df$vis),
    soc        = df$soc / 100,             # % organic carbon
    ph         = df$ph / 10,
    northness  = df$northness,
    eastness   = df$eastness,
    log_droad  = log(df$droad + 30),       # effort: distance from vehicle access
    forest     = df$forest,                # effort/visibility: modern forestry hides sites
    x          = df$e / 1000,
    y_km       = df$n / 1000
  )
}

effort_vars <- c("log_droad", "forest")

smooth_terms <- c("elev", "slope", "tpi300", "log_water", "log_dcoast", "vis")
linear_terms <- c("tpi1000", "soc", "ph", "northness", "eastness")

model_formulas <- function(kc = cfg$model$k_covariate, ksp = cfg$model$k_spatial) {
  sm <- function(v) sprintf("s(%s, bs = 'cr', k = %d)", v, kc)
  rhs <- paste(c(sm(smooth_terms), linear_terms, effort_vars,
                 sprintf("s(x, y_km, k = %d)", ksp)), collapse = " + ")
  c(list(as.formula(paste("y ~", rhs))), rep(list(as.formula(paste("~", rhs))), K1 - 1))
}

# Case-control sample: every labelled cell plus a random sample of k = 0 cells.
# Returns the sample and log(f), the sampling fraction of the baseline class,
# which is added back to each linear predictor (prior correction).
case_control <- function(d, n_bg, seed) {
  set.seed(seed)
  pos <- which(d$y > 0); neg <- which(d$y == 0)
  take <- sample(neg, min(n_bg, length(neg)))
  list(data = d[c(pos, take), ], log_f = log(length(take) / length(neg)))
}

# Extended Fellner-Schall smoothing-parameter updates (Wood & Fasiolo 2017) optimise the
# same REML criterion as Newton but scale to the ~35 smoothing parameters of a
# five-class model; Newton's second derivatives make it impractically slow here.
fit_model <- function(d, nthreads = 1, trace = FALSE) {  # nthreads > 1 is pathologically slow with this mgcv build on Windows
  gam(model_formulas(), family = multinom(K = K1), data = d, method = "REML",
      optimizer = cfg$model$optimizer %||% "efs",
      control = gam.control(nthreads = nthreads, maxit = 400, trace = trace))
}

effort_reference <- function(dfv_core) {
  q <- cfg$model$effort_reference
  list(log_droad = as.numeric(quantile(dfv_core$log_droad, q$dist_road_quantile)), forest = q$forest)
}

set_effort <- function(nd, ref) { for (v in names(ref)) nd[[v]] <- ref[[v]]; nd }

# Linear predictors -> class probabilities (columns: k = 1..K-1), with prior correction.
softmax_eta <- function(eta) {
  m <- pmax(0, apply(eta, 1, max))
  e <- exp(eta - m)
  e / (exp(-m) + rowSums(e))
}

predict_probs <- function(fit, nd, log_f) {
  eta <- predict(fit, nd, type = "link")
  if (is.list(eta)) eta <- do.call(cbind, eta)
  softmax_eta(eta + log_f)
}

# Value weights from the AHP pairwise matrix (principal eigenvector) and Saaty's consistency ratio.
ahp_weights <- function(A = do.call(rbind, cfg$value$pairwise)) {
  A <- matrix(as.numeric(A), nrow(A))
  e <- eigen(A)
  w <- abs(Re(e$vectors[, 1])); w <- w / sum(w)
  n <- nrow(A); lmax <- Re(e$values[1])
  ri <- c(0, 0, 0.58, 0.90, 1.12, 1.24, 1.32, 1.41, 1.45)[n]
  list(w = w, lambda_max = lmax, CI = (lmax - n) / (n - 1), CR = ((lmax - n) / (n - 1)) / ri)
}

value_weights <- function() {
  a <- ahp_weights()
  V <- a$w / max(a$w) * cfg$value$anchor_gbp
  list(V = setNames(V, class_keys), ahp = a)
}

# Cost of evaluating each cell (GBP).
cell_cost <- function(df) {
  cc <- cfg$cost
  access_h <- df$access_min / 60
  base <- cc$base_gbp + cc$land_access_gbp + cc$access_round_trips * 2 * access_h * cc$team_rate_gbp_per_hour
  f <- ifelse(df$slope > cc$slope_steep_deg, 3, ifelse(df$slope > cc$slope_moderate_deg, 1.5, 1))
  peat <- (df$soc >= cc$peat_soc_threshold) | (df$wetland == 1)
  base * f + cc$forestry_gbp * (df$forest == 1) + cc$peat_gbp * peat
}

auc <- function(score, label) {
  r <- rank(score); n1 <- sum(label); n0 <- sum(!label)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(r[label]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
