# =============================================================================
# 12 | Sensitivity of future suitability projections to MaxEnt clamping
# =============================================================================
# Isolate the effect of clamping on projected climatic suitability, holding
# the fitted L / RM 0.5 MaxEnt model, five predictors, extrapolation (enabled),
# cloglog output, P10 threshold and current suitability mask constant.
# Compare explicit clamped and unclamped predictions and validate them
# against the reference present and future rasters used in the study.
#
# INPUTS
#   data/worldclim_alt_present/, data/cmip6/, data/shapefiles/mapi_nemo.shp
#   Results/future/current/selected_model.rds (or fitted model from script 03)
#   Results/future/ (reference current, individual GCM and ensemble predictions)
#   Results/suitability_change/ (binary/transition rasters and tables; 05)
#   Results/climate_extrapolation/mess/ (MESS rasters; 10)
# OUTPUTS (Results/clamping_sensitivity/)
#   predictions/, binary/, transitions/, differences/ (GeoTIFFs)
#   tables/12_clamping_transition_summary.csv, 12_clamping_effect_summary.csv,
#     12_ensemble_transition_summary.csv, 12_run_summary.csv
#   tables/12_*_audit.csv, 12_input_inventory.csv, 12_predictor_names.csv,
#     12_model_lambdas.txt, 12_session_info.txt
#   selected_model_validated.rds (fitted model for script 13)
# =============================================================================

# ---------------------------------------------------------------------------
# 1. Packages, paths and parameters
# ---------------------------------------------------------------------------
if (!"rJava" %in% loadedNamespaces()) options(java.parameters = "-Xmx4g")
required <- c("rJava", "dismo", "ENMeval", "raster", "terra")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install the missing packages: ", paste(missing, collapse = ", "))

if (!isTRUE(dismo::maxent())) {
  stop("MaxEnt Java is unavailable. Check rJava and maxent.jar.")
}

p10_threshold <- 0.73452246189117432            # Script 05: prediction > P10
prediction_tolerance <- 1e-6       
area_tolerance_km2 <- 0.01          
model_key <- "fc.L_rm.0.5"
current_dir <- file.path("data", "worldclim_alt_present")
future_dir <- file.path("data", "cmip6")
mask_file <- file.path("data", "shapefiles", "mapi_nemo.shp")
current_file <- file.path("Results", "future", "current", "current.tif")
suitability_dir <- file.path("Results", "suitability_change")
current_binary_file <- file.path(suitability_dir, "binary", "binary_current.tif")
mess_dir <- file.path("Results", "climate_extrapolation", "mess")
output_dir <- file.path("Results", "clamping_sensitivity")
tables_dir <- file.path(output_dir, "tables")
prediction_dir <- file.path(output_dir, "predictions")
binary_dir <- file.path(output_dir, "binary")
transition_dir <- file.path(output_dir, "transitions")
difference_dir <- file.path(output_dir, "differences")
for (d in c(tables_dir, prediction_dir, binary_dir, transition_dir, difference_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Saved fitted model from the calibration in script 03.
original_model_rds <- file.path("Results", "future", "current", "selected_model.rds")
validated_model_rds <- file.path(output_dir, "selected_model_validated.rds")
stopifnot(dir.exists(current_dir), dir.exists(future_dir), file.exists(mask_file),
          file.exists(current_file), file.exists(current_binary_file))

scenario_table <- data.frame(
  ssp = rep(c("245", "370", "585"), each = 2),
  year = rep(c("2041", "2081"), 3),
  period = rep(c("2041-2060", "2081-2100"), 3),
  cnrm_file = c(
    "Results/future/ssp245/ssp245.cnrm.2041.tif",
    "Results/future/ssp245/ssp245.cnrm.2081.tif",
    "Results/future/ssp370/ssp370.cnrm.2041.raw.tif",
    "Results/future/ssp370/ssp370.cnrm.2081.raw.raw.tif",
    "Results/future/ssp585/ssp585.cnrm.2041.raw.tif",
    "Results/future/ssp585/ssp585.cnrm.2081.raw.tif"
  ),
  miroc_file = c(
    "Results/future/ssp245/ssp245.miroc6.2041.tif",
    "Results/future/ssp245/ssp245.miroc6.2081.tif",
    "Results/future/ssp370/ssp370.miroc6.2041.raw.tif",
    "Results/future/ssp370/ssp370.miroc6.2081.raw.tif",
    "Results/future/ssp585/ssp585.miroc6.2041.raw.tif",
    "Results/future/ssp585/ssp585.miroc6.2081.raw.tif"
  ),
  stringsAsFactors = FALSE
)
scenario_table$scenario <- paste0("ssp", scenario_table$ssp, "_", scenario_table$year)
scenario_table$ensemble_file <- file.path(
  "Results", "future", paste0("ssp", scenario_table$ssp),
  paste0(scenario_table$year, "_new.grd")
)
scenario_table$binary_file <- file.path(
  suitability_dir, "binary", paste0("binary_", scenario_table$scenario, ".tif")
)
scenario_table$transition_file <- file.path(
  suitability_dir, "transitions", paste0("transition_", scenario_table$scenario, ".tif")
)

gcm_table <- rbind(
  data.frame(scenario_table[, c("scenario", "ssp", "year", "period")],
             gcm = "CNRM-ESM2-1", prediction_file = scenario_table$cnrm_file),
  data.frame(scenario_table[, c("scenario", "ssp", "year", "period")],
             gcm = "MIROC6", prediction_file = scenario_table$miroc_file)
)
gcm_table$climate_folder <- file.path(
  future_dir, paste0("wc2.1_30s_bioc_", gcm_table$gcm, "_ssp",
                     gcm_table$ssp, "_", gcm_table$period)
)
gcm_table$mess_file <- file.path(
  mess_dir, paste0("mess_", gcm_table$gcm, "_ssp", gcm_table$ssp,
                   "_", gcm_table$year, ".tif")
)
gcm_table$id <- paste(gcm_table$gcm, gcm_table$scenario, sep = "_")
stopifnot(nrow(gcm_table) == 12L, !anyDuplicated(gcm_table$id))
needed <- c(gcm_table$prediction_file, gcm_table$mess_file,
            scenario_table$ensemble_file, scenario_table$binary_file,
            scenario_table$transition_file)
if (!all(file.exists(needed))) {
  stop("Missing input files:\n", paste(needed[!file.exists(needed)], collapse = "\n"))
}
if (!all(dir.exists(gcm_table$climate_folder))) {
  stop("Missing climate folders:\n",
       paste(gcm_table$climate_folder[!dir.exists(gcm_table$climate_folder)], collapse = "\n"))
}
write.csv(gcm_table, file.path(tables_dir, "12_input_inventory.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 2. Reconstruct the exact environmental inputs from script 03
# ---------------------------------------------------------------------------
# Preserve the calibration-layer names when predicting with MaxEnt.
# MaxEnt requires input layer names to match the names used during calibration.
extent_brasil <- raster::extent(-75.05, -33.75, -34.80, 5.25)
mapi_nemo <- raster::shapefile(mask_file)
current_indices <- c(7L, 8L, 10L, 14L, 16L)
future_indices <- c(15L, 16L, 18L, 4L, 7L)
expected_bio <- c(15L, 16L, 18L, 4L, 7L)

list_tif <- function(d) {
  files <- list.files(d, pattern = "\\.tif$", full.names = TRUE)
  if (!length(files)) stop("No TIFF files in: ", d)
  files
}
crop_and_mask <- function(x) {
  x <- raster::crop(x, extent_brasil)
  x <- raster::mask(x, mapi_nemo)
  raster::crop(x, mapi_nemo)
}
get_bio_id <- function(path) {
  m <- regmatches(basename(path), regexec(
    "_0?([1-9]|1[0-9])\\.tif$", basename(path), perl = TRUE, ignore.case = TRUE
  ))[[1]]
  if (length(m) < 2L) return(NA_integer_)
  as.integer(m[2])
}
current_files <- list_tif(current_dir)
stopifnot(length(current_files) >= max(current_indices))
detected_bio <- vapply(current_files[current_indices], get_bio_id, integer(1))
if (!identical(unname(detected_bio), expected_bio)) {
  stop("Present predictor identity/order differs from script 03. Check file names.")
}
current_all <- raster::stack(current_files)
current_env_12 <- crop_and_mask(current_all[[current_indices]])
original_names <- names(current_env_12)
stopifnot(length(original_names) == 5L, !anyDuplicated(original_names))
write.csv(data.frame(bio = expected_bio, layer_name = original_names,
                     file = current_files[current_indices]),
          file.path(tables_dir, "12_predictor_names.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 3. Load the fitted MaxEnt model used for the projections
# ---------------------------------------------------------------------------
# Prefer the saved fitted model. If it is unavailable, use the corresponding model from the calibration session. 
if (file.exists(original_model_rds)) {
  clamp_model <- readRDS(original_model_rds)
  model_origin <- "selected_model_RDS"
} else if (exists("selected_model", inherits = TRUE)) {
  clamp_model <- get("selected_model", inherits = TRUE)
  model_origin <- "selected_model_in_session"
} else if (exists("e.mx.l", inherits = TRUE)) {
  clamp_model <- ENMeval::eval.models(get("e.mx.l", inherits = TRUE))[[model_key]]
  model_origin <- "ENMeval_object_in_session"
} else {
  stop("Fitted model unavailable. Load the fitted model from script 03 or provide: ",
       original_model_rds)
}
if (!methods::is(clamp_model, "MaxEnt") ||
    !all(c("presence", "lambdas") %in% methods::slotNames(clamp_model))) {
  stop("Expected the fitted dismo MaxEnt model used for the projections. ",
       "Use the same package versions as script 03.")
}
model_names <- names(clamp_model@presence)
if (length(model_names) != 5L || !setequal(model_names, original_names)) {
  stop("Model predictor names differ from the calibration raster names.")
}
if (!length(clamp_model@lambdas)) stop("Model has no fitted MaxEnt coefficients.")
cat("\nModel source:", model_origin, "\n")
cat("Model variables:", paste(model_names, collapse = ", "), "\n")
writeLines(clamp_model@lambdas, file.path(tables_dir, "12_model_lambdas.txt"))
writeLines(capture.output(sessionInfo()), file.path(tables_dir, "12_session_info.txt"))

# ---------------------------------------------------------------------------
# 4. Common spatial domain, validation and prediction helpers
# ---------------------------------------------------------------------------
current_binary_12 <- terra::rast(current_binary_file)
current_original <- terra::rast(current_file)
domain_12 <- !is.na(current_binary_12)
count_true <- function(x) {
  as.numeric(terra::global(terra::ifel(x, 1, 0), "sum", na.rm = TRUE)[1, 1])
}
expected_cells <- count_true(domain_12)
stopifnot(expected_cells > 0,
          count_true(domain_12 & current_binary_12 != 0 & current_binary_12 != 1) == 0)
cell_area_12 <- terra::cellSize(current_binary_12, unit = "km")
area_km2 <- function(x) {
  as.numeric(terra::global(terra::ifel(x, cell_area_12, 0), "sum", na.rm = TRUE)[1, 1])
}
domain_area <- area_km2(domain_12)
current_area <- area_km2(domain_12 & current_binary_12 == 1)
stopifnot(current_area > 0)

assert_geometry <- function(x, label) {
  if (!terra::compareGeom(current_binary_12, x, res = TRUE, stopOnError = FALSE)) {
    stop("Geometry mismatch: ", label, ". No resampling is allowed.")
  }
}
assert_prediction <- function(x, label) {
  stopifnot(terra::nlyr(x) == 1L)
  assert_geometry(x, label)
  if (count_true(domain_12 & !is.finite(x)) != 0 ||
      count_true(!domain_12 & !is.na(x)) != 0) {
    stop("Valid-cell coverage mismatch: ", label)
  }
  limits <- terra::global(x, c("min", "max"), na.rm = TRUE)
  if (!all(is.finite(c(limits$min, limits$max))) ||
      limits$min < 0 || limits$max > 1) {
    stop("Suitability outside 0–1: ", label)
  }
  invisible(TRUE)
}
assert_environment <- function(x, label) {
  tx <- terra::rast(x)
  stopifnot(terra::nlyr(tx) == 5L)
  assert_geometry(tx, label)
  valid <- terra::app(is.finite(tx), "sum") == 5
  if (count_true(valid != domain_12) != 0) stop("Environmental coverage mismatch: ", label)
  invisible(TRUE)
}
binarize_12 <- function(x) terra::ifel(x > p10_threshold, 1, 0)
assert_prediction(current_original, "original current")
assert_environment(current_env_12, "current predictors")
stopifnot(count_true(domain_12 & binarize_12(current_original) != current_binary_12) == 0)

# Verify the current suitable area against the transition table from script 05.
source_transitions <- read.csv(file.path(suitability_dir, "tables",
                                        "climatic_transition_areas_km2.csv"))
stopifnot(nrow(source_transitions) == 6L,
          setequal(source_transitions$model, scenario_table$scenario),
          all(abs(source_transitions$current_suitable_km2 - current_area) <= area_tolerance_km2))
cat("\nValid cells:", expected_cells, "\nDomain (km2):", domain_area,
    "\nCurrent suitable (km2):", current_area, "\n")

predict_mode <- function(env, mode, id) {
  stopifnot(mode %in% c("clamped", "unclamped"))
  out_file <- file.path(prediction_dir, paste0("prediction_", id, "_", mode, ".tif"))
  args_12 <- c("outputformat=cloglog", "extrapolate=true",
               paste0("doclamp=", if (mode == "clamped") "true" else "false"))
  p <- dismo::predict(clamp_model, env, args = args_12)
  x <- terra::rast(p)
  assert_prediction(x, paste(id, mode))
  terra::writeRaster(x, out_file, datatype = "FLT8S", overwrite = TRUE)
  terra::rast(out_file)
}

read_future_env <- function(folder) {
  all12 <- raster::stack(list_tif(folder))
  if (raster::nlayers(all12) != 19L) {
    stop("Expected 19 WorldClim BIO bands: ", folder)
  }
  env <- all12[[future_indices]]
  # Same layer-name mapping as script 03, after the script-10 BIO identity audit.
  names(env) <- original_names
  env <- crop_and_mask(env)
  assert_environment(env, folder)
  env
}

compare_to_original <- function(original, candidate, id, mode) {
  assert_prediction(original, paste(id, "original"))
  assert_prediction(candidate, paste(id, mode))
  d <- abs(candidate - original)
  max_d <- as.numeric(terra::global(d, "max", na.rm = TRUE)[1, 1])
  mean_d <- as.numeric(terra::global(d, "mean", na.rm = TRUE)[1, 1])
  binary_d <- count_true(domain_12 & binarize_12(original) != binarize_12(candidate))
  data.frame(id = id, mode = mode, max_abs_difference = max_d,
             mean_abs_difference = mean_d, binary_mismatch_cells = binary_d,
             matches = max_d <= prediction_tolerance && binary_d == 0,
             stringsAsFactors = FALSE)
}
match_label <- function(audit) {
  m <- audit$mode[audit$matches]
  if (!length(m)) return("neither")
  if (length(m) == 2L) return("both")
  m[1]
}

# ---------------------------------------------------------------------------
# 5. Validate the present prediction
# ---------------------------------------------------------------------------
# The present prediction is generated by ENMeval. Determine its compatible
# clamping setting independently of the future predictions.
current_pair <- list(
  clamped = predict_mode(current_env_12, "clamped", "current"),
  unclamped = predict_mode(current_env_12, "unclamped", "current")
)
current_model_audit <- do.call(rbind, lapply(names(current_pair), function(m) {
  compare_to_original(current_original, current_pair[[m]], "current", m)
}))
write.csv(current_model_audit, file.path(tables_dir, "12_current_model_audit.csv"),
          row.names = FALSE)
print(current_model_audit, row.names = FALSE)
if (match_label(current_model_audit) == "neither") {
  stop("Neither explicit mode reproduces the original current raster. ",
       "Check fitted model, input names/order, output format and package versions. ",
       "Do not interpret a clamping sensitivity test yet.")
}
cat("Current matched mode:", match_label(current_model_audit), "\n")

# ---------------------------------------------------------------------------
# 6. Project all 12 future climates in both explicit modes
# ---------------------------------------------------------------------------
# Evaluate each GCM, SSP and projection period in both clamping modes.
# Record raster agreement at each step; stop if neither mode is compatible.
pairs_12 <- setNames(vector("list", nrow(gcm_table)), gcm_table$id)
audit_rows <- list()
for (i in seq_len(nrow(gcm_table))) {
  s <- gcm_table[i, ]
  cat("\nProjection", i, "of", nrow(gcm_table), ":", s$id, "\n")
  env <- read_future_env(s$climate_folder)
  original <- terra::rast(s$prediction_file)
  assert_prediction(original, s$id)
  pair <- list(clamped = predict_mode(env, "clamped", s$id),
               unclamped = predict_mode(env, "unclamped", s$id))
  audit <- do.call(rbind, lapply(names(pair), function(m) {
    compare_to_original(original, pair[[m]], s$id, m)
  }))
  audit$gcm <- s$gcm
  audit$ssp <- s$ssp
  audit$period <- s$period
  audit$original_matched_mode <- match_label(audit)
  audit_rows[[i]] <- audit
  future_model_audit <- do.call(rbind, audit_rows)
  write.csv(future_model_audit, file.path(tables_dir, "12_future_model_audit.csv"),
            row.names = FALSE)
  print(audit, row.names = FALSE)
  if (match_label(audit) == "neither") {
    stop("Neither explicit mode reproduces original projection: ", s$id,
         ". Check 12_future_model_audit.csv before continuing.")
  }
  pairs_12[[s$id]] <- pair
  rm(env)
  gc(verbose = FALSE)
}

consistent_modes <- c("clamped", "unclamped")[
  vapply(c("clamped", "unclamped"), function(m) {
    all(future_model_audit$matches[future_model_audit$mode == m])
  }, logical(1))
]
if (!length(consistent_modes)) {
  stop("Different future rasters match incompatible clamping modes. ",
       "Inspect original projection provenance before comparing ensembles.")
}
original_future_mode <- if (length(consistent_modes) == 2L) "both" else consistent_modes
cat("\nOriginal future mode compatible with all 12 rasters:",
    original_future_mode, "\n")
# 'both' means the modes are not distinguishable at the validation tolerance;
# it does not identify a unique projection setting.

# ---------------------------------------------------------------------------
# 7. Reconstruct the six two-GCM ensembles for each mode
# ---------------------------------------------------------------------------
# Match script 05: arithmetic mean of continuous CNRM + MIROC6 first,
# then threshold; never average binary predictions.
ensemble_pairs <- setNames(vector("list", nrow(scenario_table)), scenario_table$scenario)
ensemble_audits <- list()
for (i in seq_len(nrow(scenario_table))) {
  s <- scenario_table[i, ]
  id_c <- paste("CNRM-ESM2-1", s$scenario, sep = "_")
  id_m <- paste("MIROC6", s$scenario, sep = "_")
  original <- terra::rast(s$ensemble_file)
  assert_prediction(original, s$scenario)
  original_binary <- terra::rast(s$binary_file)
  assert_geometry(original_binary, s$scenario)
  stopifnot(count_true(is.na(original_binary) != is.na(current_binary_12)) == 0,
            count_true(domain_12 & original_binary != binarize_12(original)) == 0)

  original_transition <- terra::rast(s$transition_file)
  assert_geometry(original_transition, s$scenario)
  stopifnot(count_true(is.na(original_transition) != is.na(current_binary_12)) == 0,
            count_true(domain_12 & original_transition !=
                         (2 * current_binary_12 + original_binary)) == 0)

  stored_mean <- (terra::rast(s$cnrm_file) + terra::rast(s$miroc_file)) / 2
  old_mean_audit <- compare_to_original(original, stored_mean, s$scenario, "stored_GCM_mean")
  if (!old_mean_audit$matches) {
    stop("The saved ensemble does not reproduce the mean of the two original GCMs: ", s$scenario)
  }
  ep <- list()
  for (m in c("clamped", "unclamped")) {
    e <- (pairs_12[[id_c]][[m]] + pairs_12[[id_m]][[m]]) / 2
    assert_prediction(e, paste(s$scenario, m))
    efile <- file.path(prediction_dir, paste0("prediction_ensemble_", s$scenario, "_", m, ".tif"))
    terra::writeRaster(e, efile, overwrite = TRUE, datatype = "FLT8S")
    ep[[m]] <- terra::rast(efile)
  }
  ensemble_pairs[[s$scenario]] <- ep
  audit <- rbind(old_mean_audit, do.call(rbind, lapply(names(ep), function(m) {
    compare_to_original(original, ep[[m]], s$scenario, m)
  })))
  ensemble_audits[[i]] <- audit
  ensemble_model_audit <- do.call(rbind, ensemble_audits)
  write.csv(ensemble_model_audit, file.path(tables_dir, "12_ensemble_model_audit.csv"),
            row.names = FALSE)
  if (!all(audit$matches[audit$mode %in% consistent_modes])) {
    stop("Expected original mode failed ensemble validation: ", s$scenario)
  }
}
print(ensemble_model_audit, row.names = FALSE)
saveRDS(clamp_model, validated_model_rds)

# ---------------------------------------------------------------------------
# 8. Calculate losses, gains, stability and net balance at P10
# ---------------------------------------------------------------------------
# Same transition codes as script 05:
# 0 = unsuitable in both periods; 1 = gain; 2 = loss; 3 = stable suitable.
# Calculation: 2 * current + future, with suitable=1.
# All percentages are relative to the SAME fixed current suitable area.
transition_metrics <- function(p, id, mode, write_maps = TRUE) {
  b <- binarize_12(p)
  tr <- 2 * current_binary_12 + b
  gain <- area_km2(domain_12 & tr == 1)
  loss <- area_km2(domain_12 & tr == 2)
  stable <- area_km2(domain_12 & tr == 3)
  absent <- area_km2(domain_12 & tr == 0)
  future <- area_km2(domain_12 & b == 1)
  stopifnot(abs(stable + loss - current_area) <= area_tolerance_km2,
            abs(stable + gain - future) <= area_tolerance_km2,
            abs(absent + loss + gain + stable - domain_area) <= area_tolerance_km2)
  if (write_maps) {
    terra::writeRaster(b, file.path(binary_dir, paste0("binary_", id, "_", mode, ".tif")),
                       datatype = "INT1U", overwrite = TRUE)
    terra::writeRaster(tr, file.path(transition_dir, paste0("transition_", id, "_", mode, ".tif")),
                       datatype = "INT1U", overwrite = TRUE)
  }
  data.frame(mode = mode, current_suitable_km2 = current_area,
             future_suitable_km2 = future, gain_km2 = gain, loss_km2 = loss,
             stable_km2 = stable, both_unsuitable_km2 = absent,
             gain_percent = 100 * gain / current_area,
             loss_percent = 100 * loss / current_area,
             stable_percent = 100 * stable / current_area,
             net_balance_percent = 100 * (gain - loss) / current_area)
}

# ---------------------------------------------------------------------------
# 9. Quantify paired clamping effects and overlap with MESS novelty
# ---------------------------------------------------------------------------
# The signed difference always means clamped MINUS unclamped.
# A positive value therefore means clamping increased suitability.
# The MESS reference is the sampled environmental domain from script 10;
# it is NOT the same as the fitted MaxEnt training/background range.
# For ensemble comparisons, 'novelty' means MESS < 0 in either GCM,
# not a MESS calculated for the ensemble itself.
read_mess_novel <- function(path) {
  x <- terra::rast(path)
  stopifnot(terra::nlyr(x) == 1L)
  assert_geometry(x, path)
  if (count_true(domain_12 & !is.finite(x)) != 0) stop("Missing MESS in domain: ", path)
  domain_12 & (x < 0)
}
pct_or_na <- function(a, b) if (b > 0) 100 * a / b else NA_real_

paired_effect <- function(pair, id, novelty, novelty_reference) {
  cl <- pair$clamped
  un <- pair$unclamped
  delta <- cl - un
  bc <- binarize_12(cl)
  bu <- binarize_12(un)
  # Code: 0 both unsuitable; 1 unclamped only; 2 clamped only; 3 both suitable.
  agreement <- bu + 2 * bc
  increased <- domain_12 & (delta > prediction_tolerance)
  decreased <- domain_12 & (delta < -prediction_tolerance)
  changed <- increased | decreased
  flips <- domain_12 & (bc != bu)
  inc_area <- area_km2(increased)
  dec_area <- area_km2(decreased)
  changed_area <- area_km2(changed)
  flipped_area <- area_km2(flips)
  un_only <- area_km2(domain_12 & agreement == 1)
  cl_only <- area_km2(domain_12 & agreement == 2)
  both <- area_km2(domain_12 & agreement == 3)
  stopifnot(abs(changed_area - inc_area - dec_area) <= area_tolerance_km2,
            abs(flipped_area - un_only - cl_only) <= area_tolerance_km2)
  terra::writeRaster(delta, file.path(difference_dir, paste0("delta_clamped_minus_unclamped_", id, ".tif")),
                     datatype = "FLT8S", overwrite = TRUE)
  terra::writeRaster(agreement, file.path(difference_dir, paste0("binary_agreement_", id, ".tif")),
                     datatype = "INT1U", overwrite = TRUE)
  data.frame(
    mean_signed_difference = as.numeric(terra::global(delta, "mean", na.rm = TRUE)[1, 1]),
    mean_abs_difference = as.numeric(terra::global(abs(delta), "mean", na.rm = TRUE)[1, 1]),
    max_abs_difference = as.numeric(terra::global(abs(delta), "max", na.rm = TRUE)[1, 1]),
    increased_km2 = inc_area, decreased_km2 = dec_area,
    changed_km2 = changed_area, changed_percent_domain = 100 * changed_area / domain_area,
    binary_changed_cells = count_true(flips), binary_changed_km2 = flipped_area,
    binary_changed_percent_domain = 100 * flipped_area / domain_area,
    unclamped_only_km2 = un_only, clamped_only_km2 = cl_only,
    both_suitable_km2 = both, jaccard_percent = pct_or_na(both, both + un_only + cl_only),
    novelty_reference = novelty_reference,
    changed_in_novel_km2 = area_km2(changed & novelty),
    changed_in_novel_percent = pct_or_na(area_km2(changed & novelty), changed_area),
    binary_changed_in_novel_km2 = area_km2(flips & novelty),
    binary_changed_in_novel_percent = pct_or_na(area_km2(flips & novelty), flipped_area)
  )
}

transition_rows <- list()
effect_rows <- list()
process_pair <- function(pair, original, id, gcm, ssp, period, level,
                         novelty, novelty_reference) {
  metrics <- rbind(
    transition_metrics(original, id, "original", write_maps = FALSE),
    transition_metrics(pair$clamped, id, "clamped"),
    transition_metrics(pair$unclamped, id, "unclamped")
  )
  meta <- data.frame(level = level, gcm = gcm, ssp = ssp, period = period, id = id)
  cl <- metrics[metrics$mode == "clamped", ]
  un <- metrics[metrics$mode == "unclamped", ]
  effect <- paired_effect(pair, id, novelty, novelty_reference)
  effect$delta_future_suitable_km2 <- cl$future_suitable_km2 - un$future_suitable_km2
  effect$delta_gain_km2 <- cl$gain_km2 - un$gain_km2
  effect$delta_loss_km2 <- cl$loss_km2 - un$loss_km2
  effect$delta_stable_km2 <- cl$stable_km2 - un$stable_km2
  effect$delta_net_balance_pp <- cl$net_balance_percent - un$net_balance_percent
  stopifnot(abs(effect$delta_future_suitable_km2 -
                  (effect$clamped_only_km2 - effect$unclamped_only_km2)) <= area_tolerance_km2,
            abs(effect$delta_future_suitable_km2 -
                  (effect$delta_gain_km2 - effect$delta_loss_km2)) <= area_tolerance_km2)
  list(transitions = cbind(meta[rep(1, nrow(metrics)), ], metrics),
       effect = cbind(meta, effect))
}
for (i in seq_len(nrow(gcm_table))) {
  s <- gcm_table[i, ]
  res <- process_pair(pairs_12[[s$id]], terra::rast(s$prediction_file),
                     s$id, s$gcm, s$ssp, s$period, "individual",
                     read_mess_novel(s$mess_file), "individual_GCM_MESS_lt_0")
  transition_rows[[s$id]] <- res$transitions
  effect_rows[[s$id]] <- res$effect
}
for (i in seq_len(nrow(scenario_table))) {
  s <- scenario_table[i, ]
  id <- paste0("ensemble_", s$scenario)
  gm <- gcm_table[gcm_table$scenario == s$scenario, ]
  stopifnot(nrow(gm) == 2L)
  novelty_union <- read_mess_novel(gm$mess_file[1]) | read_mess_novel(gm$mess_file[2])
  res <- process_pair(ensemble_pairs[[s$scenario]], terra::rast(s$ensemble_file),
                     id, "CNRM+MIROC6", s$ssp, s$period, "ensemble",
                     novelty_union, "either_GCM_MESS_lt_0")
  transition_rows[[id]] <- res$transitions
  effect_rows[[id]] <- res$effect
}
clamping_transitions <- do.call(rbind, transition_rows)
clamping_effects <- do.call(rbind, effect_rows)
row.names(clamping_transitions) <- NULL
row.names(clamping_effects) <- NULL
stopifnot(nrow(clamping_transitions) == 54L, nrow(clamping_effects) == 18L)

# Reconcile the reference ensemble transitions with the areas from script 05.
for (i in seq_len(nrow(scenario_table))) {
  ss <- scenario_table[i, ]
  orig <- clamping_transitions[clamping_transitions$id == paste0("ensemble_", ss$scenario) &
                                clamping_transitions$mode == "original", ]
  ref <- source_transitions[source_transitions$model == ss$scenario, ]
  stopifnot(nrow(orig) == 1L, nrow(ref) == 1L)
  for (field in c("current_suitable_km2", "future_suitable_km2", "gain_km2", "loss_km2", "stable_km2")) {
    if (!field %in% names(ref)) stop("Missing reference column in script 05: ", field)
    if (abs(orig[[field]] - ref[[field]]) > area_tolerance_km2) {
      stop("Original transition differs from script 05: ", ss$scenario, " / ", field)
    }
  }
}
write.csv(clamping_transitions, file.path(tables_dir, "12_clamping_transition_summary.csv"),
          row.names = FALSE)
write.csv(clamping_effects, file.path(tables_dir, "12_clamping_effect_summary.csv"),
          row.names = FALSE)

# ---------------------------------------------------------------------------
# 10. Export the ensemble summary and model provenance
# ---------------------------------------------------------------------------
ensemble_summary <- clamping_transitions[clamping_transitions$level == "ensemble",
  c("ssp", "period", "mode", "future_suitable_km2", "gain_km2", "loss_km2",
    "stable_km2", "net_balance_percent")]
write.csv(ensemble_summary, file.path(tables_dir, "12_ensemble_transition_summary.csv"),
          row.names = FALSE)
write.csv(data.frame(model_origin = model_origin, model_key = model_key,
                     original_current_compatible_mode = match_label(current_model_audit),
                     original_future_compatible_mode = original_future_mode,
                     p10_threshold = p10_threshold, prediction_tolerance = prediction_tolerance,
                     valid_cells = expected_cells, domain_km2 = domain_area,
                     current_suitable_km2 = current_area),
          file.path(tables_dir, "12_run_summary.csv"), row.names = FALSE)

cat("\nORIGINAL FUTURE PROJECTIONS: compatible mode = ", original_future_mode, "\n", sep = "")
cat("\nENSEMBLE TRANSITIONS (km2 and net balance %):\n")
print(ensemble_summary, row.names = FALSE)
cat("\nCLAMPING EFFECTS (clamped MINUS unclamped):\n")
print(clamping_effects[, c("level", "gcm", "ssp", "period",
                           "max_abs_difference", "changed_km2", "binary_changed_km2",
                           "delta_gain_km2", "delta_loss_km2", "delta_stable_km2",
                           "delta_net_balance_pp")], row.names = FALSE)
cat("\nCompleted. Results in:", output_dir, "\n")

# ============================================================================
