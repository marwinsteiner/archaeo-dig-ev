# Run the whole pipeline from public data to the web map.
#   Rscript run_all.R            # everything (downloads are cached in data/raw)
#   Rscript run_all.R 4          # start from step 4 (fit)
# Step 05 (spatial cross-validation) refits the model once per fold in parallel.

steps <- c("R/01_fetch.R", "R/02_labels.R", "R/03_covariates.R", "R/04_fit.R",
           "R/05_validate.R", "R/06_predict.R", "R/07_export_web.R")
from <- as.integer(commandArgs(TRUE)[1]); if (is.na(from)) from <- 1

needed <- c("sf", "terra", "mgcv", "yaml", "jsonlite", "data.table", "osmdata", "base64enc")
missing <- needed[!vapply(needed, requireNamespace, TRUE, quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")

for (s in steps[from:length(steps)]) {
  message("\n==== ", s, " ====")
  t0 <- Sys.time()
  status <- system2(file.path(R.home("bin"), "Rscript"), s)
  if (status != 0) stop(s, " failed with status ", status)
  message(sprintf("==== %s done in %.1f min", s, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
message("\nOpen docs/index.html in a browser.")
