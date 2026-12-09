# 04 - Fit the spatial multinomial logit on a case-control sample of the lattice.

source("R/utils.R")
source("R/model.R")

cl  <- readRDS(path_derived("cells.rds"))
dfv <- prep_vars(cl$df)
cc  <- case_control(dfv, cfg$model$n_background, cfg$model$seed)
logf("fitting on %d cells (%d labelled, %d background; log f = %.3f)", nrow(cc$data), sum(cc$data$y > 0), sum(cc$data$y == 0), cc$log_f)

t0 <- Sys.time()
fit <- fit_model(cc$data)
logf("fit took %.1f min (%s outer iterations)", as.numeric(difftime(Sys.time(), t0, units = "mins")), paste(fit$outer.info$iter, collapse = ""))

saveRDS(list(fit = fit, log_f = cc$log_f, effort_ref = effort_reference(dfv[cl$df$core, ])), path_derived("fit.rds"))

sink(path_out("model_summary.txt")); print(summary(fit)); cat("\nlog f =", cc$log_f, "\n"); sink()
s <- summary(fit)
logf("deviance explained %.1f%%", 100 * s$dev.expl)
print(round(s$p.table, 3))
print(round(s$s.table, 3))
