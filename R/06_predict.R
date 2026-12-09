# 06 - Predict the effort-corrected probability surface with posterior uncertainty, then
# derive expected value, cost, net EV, zones, candidate dig areas and a test-pit ranking.
#
# V_k is the research value of *discovering* a site of type k, and C_i the cost of
# evaluating a cell to find out. A cell that already holds a recorded site has had its
# discovery made, so it carries no discovery value (mask code 4). Those recorded but
# unexcavated sites are reported inside each candidate area as anchors for a later
# research excavation, which is a different product at a different cost.

source("R/utils.R")
source("R/model.R")

cl   <- readRDS(path_derived("cells.rds"))
fr   <- readRDS(path_derived("fit.rds"))
fit  <- fr$fit
S    <- cfg$model$n_draws
vw   <- value_weights(); V <- vw$V

df   <- cl$df
grid <- rast(ext(cl$grid_ext), nrows = cl$grid_dim[1], ncols = cl$grid_dim[2], crs = "EPSG:3857")
cw   <- cl$core
core <- df[df$core, ]
nd   <- set_effort(prep_vars(core), fr$effort_ref)
core$cost <- cell_cost(core)

# ---- Masks: legally protected and already-investigated ground ---------------------------------
sm  <- st_transform(st_read(path_raw("scheduled_monuments.geojson"), quiet = TRUE), 27700)
inv <- st_read(path_derived("investigated.gpkg"), quiet = TRUE)
burn_mask <- function(v) {
  r <- rasterize(vect(st_transform(v, 3857)), grid, field = 1, background = 0, touches = TRUE)
  values(r)[core$cell]
}
core$mask <- 0L
core$mask[burn_mask(st_buffer(inv, cfg$zones$excavated_buffer_m)) == 1] <- 2L
core$mask[burn_mask(st_buffer(sm, cfg$zones$scheduled_buffer_m)) == 1] <- 1L
known <- ifelse(core$mask == 0 & core$y > 0, core$y, 0L)   # recorded, unexcavated, unprotected site type
core$mask[known > 0] <- 4L                                   # discovery already made
open  <- core$mask == 0

# ---- Posterior simulation (cached: the expensive part) ---------------------------------------------
# Bayesian posterior covariance Vp, conditional on the REML smoothing parameters
# (the EFS optimiser supplies no smoothing-parameter correction).
set.seed(cfg$model$seed)
B <- rmvn(S, coef(fit), fit$Vp)
lpi <- attr(predict(fit, nd[1:2, ], type = "lpmatrix"), "lpi")

draw_probs <- function(X) {
  eta <- lapply(seq_len(K1), function(k) X[, lpi[[k]], drop = FALSE] %*% t(B[, lpi[[k]], drop = FALSE]) + fr$log_f)
  m <- Reduce(pmax, eta, 0)
  e <- lapply(eta, function(z) exp(z - m))
  den <- exp(-m) + Reduce(`+`, e)
  lapply(e, function(z) z / den)
}

key <- list(fit = file.info(path_derived("fit.rds"))$mtime, V = unname(V), cost = cfg$cost, S = S, n = nrow(core))
cache <- path_derived("sim_cache.rds")
sim <- if (file.exists(cache)) readRDS(cache) else NULL
if (is.null(sim) || !identical(sim$key, key)) {
  logf("simulating %d core cells x %d posterior draws", nrow(core), S)
  n <- nrow(core); chunk <- 15000
  Pm <- matrix(NA_real_, n, K1); ev_mean <- ev_sd <- ev_lo <- ev_hi <- pnet <- numeric(n)
  for (st in seq(1, n, by = chunk)) {
    ix <- st:min(n, st + chunk - 1)
    Pd <- draw_probs(predict(fit, nd[ix, ], type = "lpmatrix"))
    for (k in seq_len(K1)) Pm[ix, k] <- rowMeans(Pd[[k]])
    EV <- Reduce(`+`, Map(function(p, v) p * v, Pd, V))
    ev_mean[ix] <- rowMeans(EV)
    ev_sd[ix]   <- sqrt(pmax(0, rowMeans(EV^2) - ev_mean[ix]^2))
    q <- t(apply(EV, 1, quantile, probs = c(0.05, 0.95), names = FALSE))
    ev_lo[ix] <- q[, 1]; ev_hi[ix] <- q[, 2]
    pnet[ix] <- rowMeans(EV > core$cost[ix])
    if (((st - 1) / chunk) %% 8 == 0) logf("  %d / %d", max(ix), n)
  }
  colnames(Pm) <- class_keys
  sim <- list(key = key, Pm = Pm, ev = ev_mean, ev_sd = ev_sd, ev_lo = ev_lo, ev_hi = ev_hi, pnet = pnet)
  saveRDS(sim, cache)
} else logf("using cached posterior simulation")
Pm <- sim$Pm

core$ev <- sim$ev; core$ev_sd <- sim$ev_sd; core$ev_lo <- sim$ev_lo; core$ev_hi <- sim$ev_hi; core$pnet <- sim$pnet
core$known <- known
core$net <- core$ev - core$cost
logf("EV on open ground: median %.0f, 99th pct %.0f, max %.0f GBP; cost median %.0f GBP; %.2f%% of open cells repay their cost; %d recorded unexcavated sites",
     median(core$ev[open]), quantile(core$ev[open], 0.99), max(core$ev[open]), median(core$cost[open]), 100 * mean(core$net[open] > 0), sum(known > 0))

# ---- EV-capture zones (on open ground) ----------------------------------------------------------
o <- order(core$ev[open], decreasing = TRUE)
cumshare <- cumsum(core$ev[open][o]) / sum(core$ev[open])
z <- findInterval(cumshare, c(cfg$zones$capture, Inf), left.open = TRUE) + 1L
core$zone <- NA_integer_
core$zone[which(open)[o]] <- z
zone_area <- tapply(rep(1, sum(open)), core$zone[open], sum) / sum(open)
logf("zone area shares: %s", paste(sprintf("%s=%.1f%%", LETTERS[1:4], 100 * zone_area), collapse = " "))

# ---- Core window arrays (row-major, top row first) ------------------------------------------------
nx <- cw$ncol; ny <- cw$nrow
core$j <- (core$row - cw$row0 - 1) * nx + (core$col - cw$col0)
win <- function(v, fill = NA) { a <- rep(fill, nx * ny); a[core$j] <- v; a }

# ---- Candidate dig areas: fixed-size blocks chosen greedily by net EV --------------------------------
bs <- cfg$zones$block_cells; hb <- bs %/% 2
M_valid <- matrix(win(as.numeric(open), 0), ny, nx, byrow = TRUE)
M_net   <- matrix(win(ifelse(open, core$net, 0), 0), ny, nx, byrow = TRUE)
boxsum <- function(M) {
  P <- matrix(0, ny + 1, nx + 1); P[-1, -1] <- t(apply(apply(M, 2, cumsum), 1, cumsum))
  out <- matrix(NA_real_, ny, nx)
  r <- (1 + hb):(ny - hb); c <- (1 + hb):(nx - hb)
  out[r, c] <- P[r + hb + 1, c + hb + 1] - P[r - hb, c + hb + 1] - P[r + hb + 1, c - hb] + P[r - hb, c - hb]
  out
}
S_valid <- boxsum(M_valid); S_net <- boxsum(M_net)
ok  <- which(S_valid >= cfg$zones$min_open_share * bs^2)
ord <- ok[order(S_net[ok], decreasing = TRUE)]
sep <- ceiling(cfg$zones$min_separation_m / cfg$study_area$res_m)
chosen <- integer(0)
for (id in ord) {
  r <- (id - 1) %% ny + 1; c <- (id - 1) %/% ny + 1
  if (length(chosen)) {
    rc <- cbind((chosen - 1) %% ny + 1, (chosen - 1) %/% ny + 1)
    if (any(pmax(abs(rc[, 1] - r), abs(rc[, 2] - c)) < sep)) next
  }
  chosen <- c(chosen, id)
  if (length(chosen) >= cfg$zones$max_candidates) break
}

j_to_core <- match(seq_len(nx * ny), core$j)
blocks <- lapply(seq_along(chosen), function(b) {
  id <- chosen[b]; r <- (id - 1) %% ny + 1; c <- (id - 1) %/% ny + 1
  jj <- as.vector(outer((r - hb):(r + hb), (c - hb):(c + hb), function(R, C) (R - 1) * nx + C))
  ci <- j_to_core[jj]; ci <- ci[!is.na(ci)]
  kc <- tabulate(known[ci], K1)                       # recorded, unexcavated sites inside the block
  ci <- ci[open[ci]]
  tot <- matrix(sapply(draw_probs(predict(fit, nd[ci, ], type = "lpmatrix")), colSums), S, K1)
  list(rank = b, r = r, c = c, cells = ci, totals = tot, known_in = setNames(kc, class_keys))
})
logf("selected %d candidate blocks; best expected net %.0f GBP; %d contain recorded unexcavated sites",
     length(blocks), max(S_net[chosen]), sum(vapply(blocks, function(b) sum(b$known_in) > 0, TRUE)))

# ---- Test-pit ranking under the default budget (cell level, greedy on EV / cost) -------------------------
budget <- cfg$zones$default_budget_gbp
cand <- which(open)
oo <- cand[order(core$ev[cand] / core$cost[cand], decreasing = TRUE)]
take <- oo[cumsum(core$cost[oo]) <= budget]
tp <- core[take, c("e", "n", "ev", "cost", "net", "pnet")]
tp$gridref <- os_gridref(tp$e, tp$n, 5)
tp$bcr <- tp$ev / tp$cost
data.table::fwrite(cbind(rank = seq_len(nrow(tp)), tp[, c("gridref", "e", "n", "ev", "cost", "net", "bcr", "pnet")]),
                   path_out("test_pits_default_budget.csv"))
logf("default budget GBP %s buys %d test-pit cells; expected value GBP %.0f", format(budget, big.mark = ","), nrow(tp), sum(tp$ev))

saveRDS(list(core = core, Pm = Pm, V = V, ahp = vw$ahp, blocks = blocks, nx = nx, ny = ny, cw = cw,
             zone_area = zone_area, grid_ext = cl$grid_ext, effort_ref = fr$effort_ref),
        path_derived("pred.rds"))
data.table::fwrite(core[, c("e", "n", "known", "ev", "ev_lo", "ev_hi", "cost", "net", "pnet", "zone", "mask")], path_out("cells_ev.csv.gz"))
logf("prediction complete")
