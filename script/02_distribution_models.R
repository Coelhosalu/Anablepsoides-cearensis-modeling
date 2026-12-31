# =============================================================================
# 02 | Sequential species-cluster MaxEnt models
# =============================================================================
# Reproduce the three sequential models calibrated with pooled occurrence
# records of A. cearensis, A. vieirai and A. bahianus. The first two guided
# targeted field surveys; the third incorporated the subsequent records.
# These predictions are also used for retrospective evaluation and spatial
# comparison with the final species-specific model (scripts 19 and 21).
#
# INPUTS
#   data/occurrences/occ_cebavi_previous.csv       round 1
#   data/occurrences/occ_cebavi_previous_2.csv     round 2
#   data/occurrences/occ_anablepsoides_total.csv   round 3
#   data/worldclim_alt_present/*.tif              WorldClim 2.1
#   data/shapefiles/nordeste.shp                   cluster calibration area
# OUTPUTS (for rounds 1, 2 and 3)
#   Results/distribution/<round>/all_results_prev<round>.csv
#   Results/distribution/<round>/pred.0<round>.tif
#   Results/distribution/<round>/Importance<round>.csv
#   Results/distribution/02_sessionInfo.txt
# =============================================================================

options(java.parameters = "-Xmx4g")
library(rJava)
library(dismo)
library(ENMeval)
library(raster)

# 1. Occurrence datasets ------------------------------------------------------
# Remove duplicate geographic coordinates, retaining the first record in input order.
occ_files <- file.path("data/occurrences", c(
  "occ_cebavi_previous.csv", "occ_cebavi_previous_2.csv",
  "occ_anablepsoides_total.csv"
))
read_occ <- function(path) {
  raw <- read.csv(path, header = TRUE, sep = ";")
  stopifnot(ncol(raw) >= 3L,
            identical(tolower(names(raw)[2:3]), c("long", "lat")))
  xy <- unique(raw[, 2:3, drop = FALSE])
  stopifnot(all(is.finite(as.matrix(xy))))
  xy
}
occurrences <- lapply(occ_files, read_occ)
occ_prev <- occurrences[[1]]
occ_1.col <- occurrences[[2]]
occ_2.col <- occurrences[[3]]
stopifnot(identical(vapply(occurrences, nrow, integer(1)), c(17L, 18L, 22L)))

# 2. Predictors and calibration area -----------------------------------------
selected_vars <- c("wc2.1_30s_bio_15", "wc2.1_30s_bio_16",
                   "wc2.1_30s_bio_18", "wc2.1_30s_bio_4",
                   "wc2.1_30s_bio_7")
climate_files <- list.files("data/worldclim_alt_present",
                            pattern = "\\.tif$", full.names = TRUE)
bio.climatic.elev <- raster::stack(climate_files)
stopifnot(all(selected_vars %in% names(bio.climatic.elev)))
env.clim.elev.prev <- bio.climatic.elev[[selected_vars]]

nordeste <- raster::shapefile("data/shapefiles/nordeste.shp")
stopifnot(raster::compareCRS(env.clim.elev.prev, nordeste))
extent_brasil <- raster::extent(-75.05, -33.75, -34.80, 5.25)
bio_cropped <- raster::crop(env.clim.elev.prev, extent_brasil)
envs.ne <- raster::crop(raster::mask(bio_cropped, nordeste), nordeste)

# 3. Background and candidate calibration ------------------------------------
# The same 1,000 random background coordinates for all three rounds.
set.seed(1)
bg <- as.data.frame(dismo::randomPoints(envs.ne, n = 1000))
names(bg) <- names(occ_prev)
stopifnot(nrow(bg) == 1000L)

# Evaluate four feature-class configurations and ten regularization multipliers using jackknife cross-validation.
fits <- lapply(occurrences, function(xy) {
  ENMeval::ENMevaluate(occs = xy, envs = envs.ne, bg = bg,
                      doClamp = FALSE, algorithm = "maxent.jar",
                      partitions = "jackknife",
                      tune.args = list(fc = c("L", "LQ", "H", "LQH"),
                                       rm = seq(0.5, 5, 0.5)))
})

# 4. Model selection and export seguido de # Select models based on minimum AICc, highest validation AUC and lowest P10 omission rate.
expected_keys <- c("fc.LQ_rm.0.5", "fc.LQH_rm.3", "fc.LQ_rm.0.5")
expected_finite <- c(36L, 35L, 33L)

for (i in seq_along(fits)) {
  fit <- fits[[i]]
  results <- ENMeval::eval.results(fit)
  eligible <- results[is.finite(results$AICc), , drop = FALSE]
  stopifnot(nrow(results) == 40L, nrow(eligible) == expected_finite[i])
  best <- eligible[eligible$delta.AICc == 0, , drop = FALSE]
  best <- best[best$auc.val.avg == max(best$auc.val.avg), , drop = FALSE]
  best <- best[best$or.10p.avg == min(best$or.10p.avg), , drop = FALSE]
  if (nrow(best) != 1L || !identical(as.character(best$tune.args), expected_keys[i])) {
    stop("Round ", i, ": selected model differs from the archived model.")
  }
  key <- expected_keys[i]
  prediction <- fit@predictions[[key]]
  importance <- fit@variable.importance[[key]]

  out_dir <- file.path("Results/distribution", i)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(results, file.path(out_dir, paste0("all_results_prev", i, ".csv")),
            row.names = FALSE)
  raster::writeRaster(prediction,
                      file.path(out_dir, sprintf("pred.%02d.tif", i)),
                      overwrite = TRUE)
  write.csv(importance, file.path(out_dir, paste0("Importance", i, ".csv")))
}

# Record the R session and package versions
writeLines(capture.output(sessionInfo()), "Results/distribution/02_sessionInfo.txt")
