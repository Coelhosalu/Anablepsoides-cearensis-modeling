# =============================================================================
# 03 | Species-specific MaxEnt calibration and future climatic projections
# =============================================================================
# Calibrate the final species-specific model and project climatic suitability
# under present and future conditions. Use only the two GCMs retained after
# the climate-layer quality assessment (CNRM-ESM2-1 and MIROC6).
# The six continuous ensemble means are the inputs for script 05.
#
# INPUTS
#   data/occurrences/occ_ce_total.csv
#   data/worldclim_alt_present/*.tif
#   data/shapefiles/mapi_nemo.shp
#   data/cmip6/wc2.1_30s_bioc_<GCM>_<SSP>_<period>/*.tif
# OUTPUTS
#   Results/future/current/{current_mapi.nemo.csv,Opt_current.csv,
#     Current_Importance.csv,current.tif,selected_model.rds,
#     selected_model_p10.csv,03_sessionInfo.txt}
#   Results/future/<SSP>/<GCM-specific filenames>.tif (12 projections)
#   Results/future/<SSP>/<start_year>_new.grd + .gri (6 ensembles)
#   Results/discu/current/bioXX.grd + .gri (5 predictor layers)
#   Results/discu/future/<SSP>.<GCM>.<year>_bioXX.grd + .gri (SSP245)
# =============================================================================

options(java.parameters = "-Xmx4g")
library(rJava)
library(dismo)
library(ENMeval)
library(raster)

# 1. Load present climate and define the species-specific calibration area ----
bio_ids <- c(15L, 16L, 18L, 4L, 7L)
predictor_names <- paste0("wc2.1_30s_bio_", bio_ids)
climate_files <- list.files("data/worldclim_alt_present",
                            pattern = "\\.tif$", full.names = TRUE)
bio.climatic <- raster::stack(climate_files)
stopifnot(all(predictor_names %in% names(bio.climatic)))
bio_vif <- bio.climatic[[predictor_names]]

mapi.nemo <- raster::shapefile("data/shapefiles/mapi_nemo.shp")
extent_brasil <- raster::extent(-75.05, -33.75, -34.80, 5.25)
crop_and_mask <- function(x) {
  stopifnot(raster::compareCRS(x, mapi.nemo))
  x <- raster::crop(x, extent_brasil)
  raster::crop(raster::mask(x, mapi.nemo), mapi.nemo)
}
envs.ne <- crop_and_mask(bio_vif)

# 2. Occurrence filtering and background points ------------------------------
occ_total_raw <- read.csv("data/occurrences/occ_ce_total.csv",
                          header = TRUE, sep = ";")
stopifnot(ncol(occ_total_raw) >= 3L,
          identical(tolower(names(occ_total_raw)[2:3]), c("long", "lat")))
occ_total <- occ_total_raw[, 2:3, drop = FALSE]
stopifnot(all(is.finite(as.matrix(occ_total))))

# Retain one occurrence per climatic raster cell and remove duplicate coordinates.
cells <- raster::cellFromXY(bio.climatic[[1]], as.matrix(occ_total))
stopifnot(!anyNA(cells))
occ_total <- unique(occ_total[!duplicated(cells), , drop = FALSE])
stopifnot(nrow(occ_total) == 11L,
          all(is.finite(raster::extract(envs.ne, occ_total))))

set.seed(1)
bg.ne <- as.data.frame(dismo::randomPoints(envs.ne, n = 1000))
names(bg.ne) <- names(occ_total)
stopifnot(nrow(bg.ne) == 1000L)

# 3. Calibrate and select the final model ------------------------------------
# Four feature classes x eight RM values = 32 candidates. Jackknife validation
# is based on presence vs. background; current predictions are unclamped.
e.mx.l <- ENMeval::ENMevaluate(
  occs = occ_total, envs = envs.ne, bg = bg.ne, doClamp = FALSE,
  algorithm = "maxent.jar", partitions = "jackknife",
  tune.args = list(fc = c("L", "LQ", "H", "LQH"), rm = seq(0.5, 4, 0.5))
)
res <- ENMeval::eval.results(e.mx.l)
eligible <- res[is.finite(res$AICc), , drop = FALSE]
opt.aicc <- eligible[eligible$delta.AICc == 0, , drop = FALSE]
model_key <- "fc.L_rm.0.5"
stopifnot(nrow(res) == 32L, nrow(eligible) == 20L,
          nrow(opt.aicc) == 1L,
          identical(as.character(opt.aicc$tune.args), model_key))
selected_model <- ENMeval::eval.models(e.mx.l)[[model_key]]
pred.aicc <- ENMeval::eval.predictions(e.mx.l)[[model_key]]
Importance <- e.mx.l@variable.importance[[model_key]]

# 4. Compute P10 directly from the selected full MaxEnt model ----------------
# Calculate P10 from training-presence cloglog predictions using the ENMeval threshold function. Retain full numerical precision for binary classification.
p_train <- as.numeric(dismo::predict(
  selected_model, as.data.frame(selected_model@presence),
  args = c("outputformat=cloglog", "doclamp=false")
))
stopifnot(length(p_train) == 11L, all(is.finite(p_train)))
p10_fun <- getFromNamespace("calc.10p.trainThresh", "ENMeval")
p10_threshold <- as.numeric(p10_fun(p_train))
published_p10 <- 0.73452246189117432
if (!identical(p10_threshold, published_p10)) {
  stop("Recalibrated P10 differs from the published model: ",
       sprintf("%.17g", p10_threshold),
       ". Verify original data and package versions before replacing outputs.")
}

# 5. Export present model and predictors -------------------------------------
current_dir <- "Results/future/current"
discu_current <- "Results/discu/current"
discu_future <- "Results/discu/future"
for (d in c(current_dir, discu_current, discu_future)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
write.csv(res, file.path(current_dir, "current_mapi.nemo.csv"), row.names = FALSE)
write.csv(opt.aicc, file.path(current_dir, "Opt_current.csv"), row.names = FALSE)
write.csv(Importance, file.path(current_dir, "Current_Importance.csv"))
saveRDS(selected_model, file.path(current_dir, "selected_model.rds"))
# Save a character representation with 17 significant digits for round-tripping.
write.csv(data.frame(model = model_key, threshold = sprintf("%.17g", p10_threshold),
                     rule = "score > P10", scale = "cloglog"),
          file.path(current_dir, "selected_model_p10.csv"), row.names = FALSE)
raster::writeRaster(pred.aicc, file.path(current_dir, "current.tif"), overwrite = TRUE)

# Export individual predictor layers for environmental diagnostics.
for (j in seq_along(bio_ids)) {
  raster::writeRaster(envs.ne[[j]],
                      file.path(discu_current, sprintf("bio%02d", bio_ids[j])),
                      format = "raster", overwrite = TRUE)
}

# 6. Project to the two retained CMIP6 GCMs -----------------------------------
# BCC-CSM2-MR was excluded because its BIO7 layer contained physically
# implausible annual temperature ranges (see climate quality diagnostics).
# It is not included in any final projection or ensemble.
gcms <- c(cnrm = "CNRM-ESM2-1", miroc6 = "MIROC6")
scenarios <- c("ssp245", "ssp370", "ssp585")
periods <- c("2041" = "2041-2060", "2081" = "2081-2100")

# Historical output names are intentionally preserved, including the .raw
# suffixes and the double .raw for CNRM/SSP370/2081, because later scripts
# use these paths verbatim.
gcm_path <- function(ssp, gcm, year) {
  suffix <- if (ssp == "ssp245") "" else ".raw"
  if (ssp == "ssp370" && gcm == "cnrm" && year == "2081") suffix <- ".raw.raw"
  file.path("Results/future", ssp, paste0(ssp, ".", gcm, ".", year, suffix, ".tif"))
}

for (ssp in scenarios) {
  out_dir <- file.path("Results/future", ssp)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (year in names(periods)) {
    files <- character(length(gcms))
    for (i in seq_along(gcms)) {
      gcm <- names(gcms)[i]
      folder <- file.path("data/cmip6",
                         paste("wc2.1_30s_bioc", gcms[[i]], ssp, periods[[year]],
                               sep = "_"))
      tif <- list.files(folder, pattern = "\\.tif$", full.names = TRUE)
      if (length(tif) != 1L) stop("Expected one 19-band WorldClim file: ", folder)
      climate <- raster::stack(tif)
      # WorldClim CMIP6 multiband TIFFs are ordered BIO1 through BIO19.
      stopifnot(raster::nlayers(climate) == 19L)
      climate <- climate[[bio_ids]]
      names(climate) <- predictor_names
      climate <- crop_and_mask(climate)
      raster::compareRaster(envs.ne, climate, extent = TRUE, rowcol = TRUE,
                            crs = TRUE, res = TRUE, orig = TRUE, rotation = TRUE)

      # Same full model, future projections explicitly clamped, cloglog scores.
      prediction <- dismo::predict(
        selected_model, climate,
        args = c("outputformat=cloglog", "doclamp=true", "extrapolate=true")
      )
      files[i] <- gcm_path(ssp, gcm, year)
      raster::writeRaster(prediction, files[i], overwrite = TRUE)

      # Export selected environmental predictors for SSP2-4.5.
      if (ssp == "ssp245") {
        for (b in c(4L, 15L, 16L)) {
          raster::writeRaster(climate[[match(b, bio_ids)]],
                              file.path(discu_future,
                                        sprintf("%s.%s.%s_bio%02d", ssp, gcm, year, b)),
                              format = "raster", overwrite = TRUE)
        }
      }
    }

    # 7. Average continuous scores before binarization -----------------------
    # Both GCMs must be valid in a cell. Preserve missing-data areas.
    gcm_stack <- raster::stack(files)
    ensemble <- raster::calc(gcm_stack, fun = mean, na.rm = FALSE)
    raster::writeRaster(ensemble, file.path(out_dir, paste0(year, "_new")),
                        format = "raster", overwrite = TRUE)
  }
}

writeLines(capture.output(sessionInfo()), file.path(current_dir, "03_sessionInfo.txt"))
