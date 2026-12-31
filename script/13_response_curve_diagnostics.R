# =============================================================================
# 13 | Conditional response curves and climate-model contrasts
# =============================================================================
# Characterize the fitted linear MaxEnt responses and quantify the predictor
# contributions to differences in projected suitability between CNRM-ESM2-1
# and MIROC6 at matched grid cells, and between the current and future climates
# and the two future horizons. These descriptive model-score contrasts are not
# causal effects or estimates of occupancy.
#
# INPUTS
#   data/worldclim_alt_present/, data/cmip6/, data/shapefiles/mapi_nemo.shp
#   Results/future/ (reference continuous predictions)
#   Results/suitability_change/ (binary predictions and transition areas; 05)
#   Results/clamping_sensitivity/ (validated model, predictions and audits; 12)
# OUTPUTS (Results/response_curve_diagnostics/)
#   tables/13_feature_summary.csv, 13_score_validation.csv,
#     13_all_lambda_features.csv, 13_gcm_contrast_scores.csv,
#     13_current_future_score_shifts.csv, 13_horizon_score_shifts.csv,
#     13_horizon_area_summary.csv, 13_response_curves_current_range.csv,
#     13_model_lambdas.txt, 13_session_info.txt
#   figures/13_response_curves_current_range.pdf and .png
# REQUIREMENTS: rJava, dismo, raster, terra, maxent.jar.
# Run from the repository root after script 12.
# =============================================================================

# ---------------------------------------------------------------------------
# 1. Packages, parameters, model and input files
# ---------------------------------------------------------------------------
if (!"rJava" %in% loadedNamespaces()) options(java.parameters = "-Xmx4g")
required_13 <- c("rJava", "dismo", "raster", "terra")
missing_13 <- required_13[!vapply(required_13, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_13)) stop("Install: ", paste(missing_13, collapse = ", "))
if (!isTRUE(dismo::maxent())) stop("MaxEnt Java is not available.")

p10_13 <- 0.73452246189117432                    
prediction_tol_13 <- 1e-6          
area_tol_13 <- 0.01           
curve_points_13 <- 401L             
clamp_dir_13 <- file.path("Results", "clamping_sensitivity")
clamp_tables_13 <- file.path(clamp_dir_13, "tables")
clamp_predictions_13 <- file.path(clamp_dir_13, "predictions")
suitability_dir_13 <- file.path("Results", "suitability_change")
output_dir_13 <- file.path("Results", "response_curve_diagnostics")
tables_dir_13 <- file.path(output_dir_13, "tables")
figures_dir_13 <- file.path(output_dir_13, "figures")
for (d in c(tables_dir_13, figures_dir_13)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
write_table_13 <- function(x, filename) {
  write.csv(x, file.path(tables_dir_13, filename), row.names = FALSE, na = "NA")
}
read_table_13 <- function(filename, ...) {
  path <- file.path(clamp_tables_13, filename)
  if (!file.exists(path)) stop("Missing completed script-12 output: ", path)
  read.csv(path, stringsAsFactors = FALSE, ...)
}

run_12 <- read_table_13("12_run_summary.csv")
stopifnot(nrow(run_12) == 1L, run_12$model_key == "fc.L_rm.0.5",
          run_12$original_current_compatible_mode == "unclamped",
          run_12$original_future_compatible_mode == "clamped",
          abs(run_12$p10_threshold - p10_13) < 1e-14)
gcm_13 <- read_table_13("12_input_inventory.csv", colClasses = "character")
gcm_names_13 <- c("CNRM-ESM2-1", "MIROC6")
future_audit_12 <- read_table_13("12_future_model_audit.csv")
clamped_audit_12 <- future_audit_12[future_audit_12$mode == "clamped", ]
stopifnot(nrow(clamped_audit_12) == 12L, all(clamped_audit_12$matches),
          setequal(clamped_audit_12$id, gcm_13$id))
scenarios_13 <- expand.grid(year = c("2041", "2081"),
                            ssp = c("245", "370", "585"),
                            stringsAsFactors = FALSE)
scenarios_13$scenario <- paste0("ssp", scenarios_13$ssp, "_", scenarios_13$year)
scenarios_13$period <- ifelse(scenarios_13$year == "2041", "2041-2060", "2081-2100")
stopifnot(nrow(gcm_13) == 12L, !anyDuplicated(gcm_13$id),
          identical(gcm_13$id, paste(gcm_13$gcm, gcm_13$scenario, sep = "_")),
          setequal(gcm_13$gcm, gcm_names_13),
          setequal(gcm_13$scenario, scenarios_13$scenario))
for (s in scenarios_13$scenario) {
  stopifnot(nrow(gcm_13[gcm_13$scenario == s, ]) == 2L,
            setequal(gcm_13$gcm[gcm_13$scenario == s], gcm_names_13))
}
stopifnot(all(dir.exists(gcm_13$climate_folder)), all(file.exists(gcm_13$prediction_file)))

# Load the fitted model validated against the reference predictions in script 12.
model_file_13 <- file.path(clamp_dir_13, "selected_model_validated.rds")
if (!file.exists(model_file_13)) {
  stop("Missing validated model checkpoint from script 12: ", model_file_13)
}
model_13 <- readRDS(model_file_13)
stopifnot(methods::is(model_13, "MaxEnt"), length(model_13@lambdas) > 0)
lambda_file_12 <- file.path(clamp_tables_13, "12_model_lambdas.txt")
if (!file.exists(lambda_file_12)) stop("Missing script-12 lambda audit.")
split_lines_13 <- function(x) {
  y <- trimws(unlist(strsplit(paste(x, collapse = "\n"), "\n", fixed = TRUE)))
  y[nzchar(y)]
}
stopifnot(identical(split_lines_13(model_13@lambdas),
                    split_lines_13(readLines(lambda_file_12, warn = FALSE))))
writeLines(model_13@lambdas, file.path(tables_dir_13, "13_model_lambdas.txt"))
writeLines(capture.output(sessionInfo()), file.path(tables_dir_13, "13_session_info.txt"))

# Map calibration-layer names to their BIO identities.
predictor_audit_13 <- read_table_13("12_predictor_names.csv")
bio_13 <- c("BIO15", "BIO16", "BIO18", "BIO4", "BIO7")
stopifnot(identical(as.integer(predictor_audit_13$bio), c(15L, 16L, 18L, 4L, 7L)))
layer_names_13 <- as.character(predictor_audit_13$layer_name)
stopifnot(setequal(layer_names_13, names(model_13@presence)),
          length(layer_names_13) == 5L, !anyDuplicated(layer_names_13))
bio_labels_13 <- c(
  BIO15 = "Precipitation seasonality",
  BIO16 = "Precipitation of wettest quarter",
  BIO18 = "Precipitation of warmest quarter",
  BIO4 = "Temperature seasonality",
  BIO7 = "Temperature annual range"
)

# ---------------------------------------------------------------------------
# 2. Rebuild the same present/future climate stacks and spatial domain
# ---------------------------------------------------------------------------
current_dir_13 <- file.path("data", "worldclim_alt_present")
mask_file_13 <- file.path("data", "shapefiles", "mapi_nemo.shp")
stopifnot(dir.exists(current_dir_13), file.exists(mask_file_13))
extent_13 <- raster::extent(-75.05, -33.75, -34.80, 5.25)
mask_13 <- raster::shapefile(mask_file_13)
list_tif_13 <- function(d) {
  f <- list.files(d, pattern = "\\.tif$", full.names = TRUE)
  if (!length(f)) stop("No TIFF files in: ", d)
  f
}
crop_mask_13 <- function(x) {
  x <- raster::crop(x, extent_13)
  x <- raster::mask(x, mask_13)
  raster::crop(x, mask_13)
}
current_files_13 <- list_tif_13(current_dir_13)
current_indices_13 <- c(7L, 8L, 10L, 14L, 16L)
stopifnot(length(current_files_13) >= 16L,
          identical(basename(current_files_13[current_indices_13]),
                    basename(as.character(predictor_audit_13$file))))
current_stack_13 <- crop_mask_13(raster::stack(current_files_13)[[current_indices_13]])
stopifnot(identical(names(current_stack_13), layer_names_13))

current_binary_13 <- terra::rast(file.path(suitability_dir_13, "binary", "binary_current.tif"))
stopifnot(terra::nlyr(current_binary_13) == 1L)
current_binary_all_13 <- terra::values(current_binary_13, mat = FALSE)
valid_cells_13 <- which(!is.na(current_binary_all_13))
present_suitable_13 <- current_binary_all_13[valid_cells_13] == 1
stopifnot(all(current_binary_all_13[valid_cells_13] %in% 0:1),
          length(valid_cells_13) == run_12$valid_cells)
# Same geodesic cell-area calculation as scripts 05, 11 and 12.
weights_13 <- terra::values(terra::cellSize(current_binary_13, unit = "km"),
                            mat = FALSE)[valid_cells_13]
stopifnot(all(is.finite(weights_13)), all(weights_13 > 0),
          abs(sum(weights_13) - run_12$domain_km2) <= area_tol_13,
          abs(sum(weights_13[present_suitable_13]) - run_12$current_suitable_km2) <= area_tol_13)
assert_geom_13 <- function(x, label) {
  if (!terra::compareGeom(current_binary_13, x, res = TRUE, stopOnError = FALSE)) {
    stop("Geometry mismatch (no resampling): ", label)
  }
}
env_matrix_13 <- function(x, label) {
  r <- terra::rast(x)
  assert_geom_13(r, label)
  if (terra::nlyr(r) != 5L || !identical(names(r), layer_names_13)) {
    stop("Predictor names/order mismatch: ", label)
  }
  v <- terra::values(r, mat = TRUE)
  ok <- rowSums(is.finite(v)) == 5L
  if (!identical(which(ok), valid_cells_13)) stop("Environmental domain mismatch: ", label)
  v <- v[valid_cells_13, , drop = FALSE]
  colnames(v) <- bio_13
  v
}
read_future_13 <- function(folder) {
  st <- raster::stack(list_tif_13(folder))
  if (raster::nlayers(st) != 19L) stop("Expected 19 WorldClim BIO bands: ", folder)
  # Same five original WorldClim BIO bands and layer names as scripts 03, 10 and 12.
  st <- st[[c(15L, 16L, 18L, 4L, 7L)]]
  names(st) <- layer_names_13
  env_matrix_13(crop_mask_13(st), folder)
}
read_values_13 <- function(path, binary = FALSE) {
  if (!file.exists(path)) stop("Missing input: ", path)
  r <- terra::rast(path)
  assert_geom_13(r, path)
  stopifnot(terra::nlyr(r) == 1L)
  v <- terra::values(r, mat = FALSE)
  if (!identical(which(is.finite(v)), valid_cells_13) ||
      any(!is.na(v[-valid_cells_13]))) stop("Prediction domain mismatch: ", path)
  v <- v[valid_cells_13]
  if (binary) stopifnot(all(v %in% 0:1)) else stopifnot(all(v >= 0 & v <= 1))
  v
}
current_x_13 <- env_matrix_13(current_stack_13, "current climate")
current_p_13 <- read_values_13(file.path("Results", "future", "current", "current.tif"))
current_clamped_p_13 <- read_values_13(file.path(clamp_predictions_13,
                                                 "prediction_current_clamped.tif"))
stopifnot(identical(current_p_13 > p10_13, present_suitable_13))
cat("\nModel checkpoint: ", model_file_13, "\n",
    "Valid cells: ", length(valid_cells_13), "\n",
    "Domain (km2): ", sum(weights_13), "\n",
    "Current suitable area (km2): ", sum(weights_13[present_suitable_13]), "\n", sep = "")

# ---------------------------------------------------------------------------
# 3. Inspect the fitted lambda coefficients and validate the linear score
# ---------------------------------------------------------------------------
# A MaxEnt linear feature has weight lambda and training feature range [a,b].
# Constant = entropy - linearPredictorNormalizer - log(densityNormalizer).
# Sources for the parameterization: mrmaxent/Maxent and rmaxent project.R:
# https://github.com/mrmaxent/Maxent
# https://rdrr.io/github/johnbaums/rmaxent/src/R/project.R
lines_13 <- split_lines_13(model_13@lambdas)
fields_13 <- lapply(strsplit(lines_13, ",", fixed = TRUE), trimws)
keys_13 <- vapply(fields_13, function(z) z[1], character(1))
meta_keys_13 <- c("linearPredictorNormalizer", "densityNormalizer",
                   "numBackgroundPoints", "entropy")
for (key in meta_keys_13) {
  if (sum(keys_13 == key) != 1L) stop("Missing/duplicated MaxEnt metadata: ", key)
}
meta_13 <- setNames(vapply(meta_keys_13, function(key) {
  z <- fields_13[[which(keys_13 == key)]]
  as.numeric(z[2])
}, numeric(1)), meta_keys_13)
stopifnot(all(is.finite(meta_13)), meta_13["densityNormalizer"] > 0)
features_13 <- fields_13[!keys_13 %in% meta_keys_13]
if (!all(lengths(features_13) == 4L)) stop("Unexpected format in MaxEnt lambda records.")
feature_rows_13 <- data.frame(
  layer_name = vapply(features_13, function(z) z[1], character(1)),
  lambda = vapply(features_13, function(z) as.numeric(z[2]), numeric(1)),
  feature_min = vapply(features_13, function(z) as.numeric(z[3]), numeric(1)),
  feature_max = vapply(features_13, function(z) as.numeric(z[4]), numeric(1)),
  stringsAsFactors = FALSE
)
stopifnot(nrow(feature_rows_13) > 0L, all(is.finite(feature_rows_13$lambda)))

if (any(feature_rows_13$lambda != 0 & !feature_rows_13$layer_name %in% layer_names_13)) {
  stop("Nonzero nonlinear/categorical feature detected. Do not apply linear decomposition.")
}
linear_rows_13 <- feature_rows_13[feature_rows_13$layer_name %in% layer_names_13, ]
stopifnot(!anyDuplicated(linear_rows_13$layer_name))
mi_13 <- match(layer_names_13, linear_rows_13$layer_name)
feature_summary <- data.frame(
  variable = bio_13, layer_name = layer_names_13,
  lambda = linear_rows_13$lambda[mi_13],
  feature_min = linear_rows_13$feature_min[mi_13],
  feature_max = linear_rows_13$feature_max[mi_13],
  lambda_record_present = !is.na(mi_13),
  stringsAsFactors = FALSE
)

feature_summary$lambda[is.na(mi_13)] <- 0
active_13 <- feature_summary$lambda != 0
if (any(!is.finite(feature_summary$feature_min[active_13])) ||
    any(!is.finite(feature_summary$feature_max[active_13])) ||
    any(feature_summary$feature_max[active_13] <= feature_summary$feature_min[active_13])) {
  stop("Invalid training feature limits for active terms.")
}
feature_summary$beta_per_native_unit <- 0
feature_summary$beta_per_native_unit[active_13] <-
  feature_summary$lambda[active_13] /
  (feature_summary$feature_max[active_13] - feature_summary$feature_min[active_13])
feature_summary$direction <- ifelse(feature_summary$lambda > 0, "increasing",
                              ifelse(feature_summary$lambda < 0, "decreasing", "flat"))
feature_summary$current_min <- apply(current_x_13, 2, min)
feature_summary$current_max <- apply(current_x_13, 2, max)
feature_summary$current_IQR <- apply(current_x_13, 2, IQR)
# Comparable native-unit scaling of the in-range (unclamped) slope,
# NOT percent contribution or permutation importance.
feature_summary$score_per_current_IQR <- feature_summary$beta_per_native_unit *
  feature_summary$current_IQR

presence_13 <- as.data.frame(model_13@presence)[, layer_names_13, drop = FALSE]
stopifnot(nrow(presence_13) > 0L, all(vapply(presence_13, is.numeric, logical(1))))
presence_13 <- as.matrix(presence_13)
stopifnot(all(is.finite(presence_13)))
colnames(presence_13) <- bio_13
feature_summary$presence_min <- apply(presence_13, 2, min)
feature_summary$presence_median <- apply(presence_13, 2, median)
feature_summary$presence_max <- apply(presence_13, 2, max)
reference_13 <- setNames(feature_summary$presence_median, bio_13)

constant_13 <- unname(meta_13["entropy"] - meta_13["linearPredictorNormalizer"] -
                       log(meta_13["densityNormalizer"]))

score_matrix_13 <- function(x, clamped = TRUE) {
  stopifnot(identical(colnames(x), bio_13))
  out <- matrix(0, nrow = nrow(x), ncol = length(bio_13),
                dimnames = list(NULL, bio_13))
  for (j in which(active_13)) {
    lo <- feature_summary$feature_min[j]
    hi <- feature_summary$feature_max[j]
    z <- x[, j]
    if (clamped) z <- pmin(pmax(z, lo), hi)
    out[, j] <- feature_summary$lambda[j] * (z - lo) / (hi - lo)
  }
  out
}
prob_from_score_13 <- function(s) {
  # Numerically stable implementation of cloglog, including near-zero values.
  -expm1(-exp(rowSums(s) + constant_13))
}
audit_score_13 <- function(s, actual, id, mode) {
  pred <- prob_from_score_13(s)
  stopifnot(length(pred) == length(actual), all(is.finite(pred)))
  d <- abs(pred - actual)
  mismatches <- (pred > p10_13) != (actual > p10_13)

  far <- mismatches & abs(actual - p10_13) > prediction_tol_13
  data.frame(id = id, mode = mode, n_cells = length(actual),
             max_abs_difference = max(d), mean_abs_difference = mean(d),
             binary_mismatch_cells = sum(mismatches),
             mismatch_away_from_threshold = sum(far),
             validated = max(d) <= prediction_tol_13 && !any(far))
}
current_score_clamped_13 <- score_matrix_13(current_x_13, TRUE)
current_score_unclamped_13 <- score_matrix_13(current_x_13, FALSE)
score_audit_rows_13 <- list(rbind(
  audit_score_13(current_score_clamped_13, current_clamped_p_13, "current", "clamped"),
  audit_score_13(current_score_unclamped_13, current_p_13, "current", "unclamped")
))
score_validation <- score_audit_rows_13[[1]]
write_table_13(score_validation, "13_score_validation.csv")
write_table_13(feature_summary, "13_feature_summary.csv")
write_table_13(feature_rows_13, "13_all_lambda_features.csv")
cat("\nFITTED LINEAR FEATURES (native raster units):\n")
print(feature_summary[, c("variable", "lambda", "feature_min", "feature_max",
                           "direction", "beta_per_native_unit", "score_per_current_IQR",
                           "presence_median")], row.names = FALSE)
cat("\nPRESENT SCORE VALIDATION:\n")
print(score_validation, row.names = FALSE)
if (!all(score_validation$validated)) {
  stop("The linear-score formula did not reproduce the current MaxEnt outputs. ",
       "Inspect 13_score_validation.csv; do NOT interpret the decomposition.")
}
rm(current_score_unclamped_13)

# ---------------------------------------------------------------------------
# 4. Conditional MaxEnt response curves using the fitted model
# ---------------------------------------------------------------------------
# Vary one predictor at a time; all others remain at the median fitted
# presence value. Use Java for BOTH modes, independently of the lambda formula.
# These are full-model conditional curves, not single-variable refits.
# Output in native WorldClim units; 
predict_df_13 <- function(x, clamped) {
  xx <- as.data.frame(x)
  names(xx) <- layer_names_13
  out <- as.numeric(dismo::predict(model_13, xx,
    args = c("outputformat=cloglog", "extrapolate=true",
             paste0("doclamp=", if (clamped) "true" else "false"))))
  stopifnot(length(out) == nrow(x), all(is.finite(out)), all(out >= 0 & out <= 1))
  out
}
make_curves_13 <- function(lower, upper) {
  rows <- list()
  for (j in seq_along(bio_13)) {
    b <- bio_13[j]
    rg <- range(c(lower[j], upper[j], feature_summary$feature_min[j],
                  feature_summary$feature_max[j], reference_13[j]), na.rm = TRUE)
    grid <- sort(unique(c(seq(rg[1], rg[2], length.out = curve_points_13),
                          feature_summary$feature_min[j], feature_summary$feature_max[j],
                          reference_13[j])))
    grid <- grid[is.finite(grid)]
    x <- matrix(rep(reference_13, each = length(grid)), nrow = length(grid),
                dimnames = list(NULL, bio_13))
    x[, j] <- grid
    for (clamp in c(TRUE, FALSE)) {
      p <- predict_df_13(x, clamp)
      approx <- prob_from_score_13(score_matrix_13(x, clamp))
      max_error <- max(abs(p - approx))
      if (max_error > prediction_tol_13) {
        stop("Java / linear formula response-curve mismatch: ", b)
      }
      rows[[length(rows) + 1L]] <- data.frame(
        variable = b, value = grid,
        mode = if (clamp) "clamped" else "unclamped",
        suitability = p, maximum_formula_difference = max_error
      )
    }
  }
  do.call(rbind, rows)
}
draw_curves_13 <- function(curves, subtitle) {
  oldpar <- par(mfrow = c(2, 3), mar = c(4.1, 4.1, 3.1, 0.9),
                oma = c(1, 0, 2.4, 0), las = 1)
  on.exit(par(oldpar), add = TRUE)
  for (j in seq_along(bio_13)) {
    b <- bio_13[j]
    d <- curves[curves$variable == b, ]
    plot(range(d$value), c(0, 1), type = "n", xlab = "Native raster units",
         ylab = "Cloglog suitability", main = paste0(b, "\n", bio_labels_13[[b]]),
         cex.main = 0.85, ylim = c(0, 1), xaxs = "i", yaxs = "i")
    if (all(is.finite(c(feature_summary$feature_min[j], feature_summary$feature_max[j])))) {
      rect(feature_summary$feature_min[j], 0, feature_summary$feature_max[j], 1,
           col = "#E6EFEA", border = NA)
      abline(v = c(feature_summary$feature_min[j], feature_summary$feature_max[j]),
             lty = 3, col = "#74867D")
    }
    abline(v = c(feature_summary$current_min[j], feature_summary$current_max[j]),
           col = "grey55", lty = 2)
    abline(h = p10_13, col = "grey45", lty = 3)
    u <- d[d$mode == "unclamped", ]
    cl <- d[d$mode == "clamped", ]
    lines(u$value, u$suitability, col = "#C35B2C", lwd = 2)
    lines(cl$value, cl$suitability, col = "#166B59", lwd = 2, lty = 2)
    rug(presence_13[, j], side = 1, col = "#222222", ticksize = 0.025)
    box()
  }
  plot.new()
  legend("center", legend = c("Clamped", "Unclamped", sprintf("P10 = %.3f", p10_13),
                              "Present domain limits", "Fitted presence values",
                              "Fitted linear-feature range"),
         col = c("#166B59", "#C35B2C", "grey45", "grey55", "#222222", "#E6EFEA"),
         lty = c(2, 1, 3, 2, NA, NA), lwd = c(2, 2, 1, 1, NA, NA),
         pch = c(NA, NA, NA, NA, 124, 15), pt.cex = c(1, 1, 1, 1, 1, 2),
         bty = "n", cex = 0.85)
  mtext(subtitle, outer = TRUE, side = 3, line = 0.5, font = 2, cex = 1)
}
save_curves_13 <- function(curves, stem, subtitle) {
  grDevices::pdf(file.path(figures_dir_13, paste0(stem, ".pdf")), width = 12, height = 8)
  tryCatch(draw_curves_13(curves, subtitle), finally = grDevices::dev.off())
  grDevices::png(file.path(figures_dir_13, paste0(stem, ".png")),
                 width = 3600, height = 2400, res = 300)
  tryCatch(draw_curves_13(curves, subtitle), finally = grDevices::dev.off())
}
response_curves <- make_curves_13(feature_summary$current_min, feature_summary$current_max)
write_table_13(response_curves, "13_response_curves_current_range.csv")
save_curves_13(response_curves, "13_response_curves_current_range",
               "MaxEnt conditional responses — present environmental range")
message("Present-range conditional response curves saved.")

# ---------------------------------------------------------------------------
# 5. Paired climate and additive-score comparison helpers
# ---------------------------------------------------------------------------

weighted_mean_13 <- function(x, w, z) {
  if (!any(z)) return(NA_real_)
  sum(x[z] * w[z]) / sum(w[z])
}
zone_area_13 <- function(z) sum(weights_13[z])

compare_zone_13 <- function(xa, xb, sa, sb, pa, pb, zones, meta) {
  stopifnot(nrow(xa) == length(weights_13), identical(dim(xa), dim(xb)),
            identical(dim(sa), dim(sb)), nrow(sa) == nrow(xa))
  dx <- xa - xb
  ds <- sa - sb
  dp <- pa - pb
  score_total <- rowSums(ds)
  rows <- list()
  for (name in names(zones)) {
    z <- zones[[name]]
    stopifnot(is.logical(z), length(z) == length(weights_13), !anyNA(z))
    raw_mean <- vapply(seq_along(bio_13), function(j)
      weighted_mean_13(dx[, j], weights_13, z), numeric(1))
    mean_a <- vapply(seq_along(bio_13), function(j)
      weighted_mean_13(xa[, j], weights_13, z), numeric(1))
    mean_b <- vapply(seq_along(bio_13), function(j)
      weighted_mean_13(xb[, j], weights_13, z), numeric(1))
    score_mean <- vapply(seq_along(bio_13), function(j)
      weighted_mean_13(ds[, j], weights_13, z), numeric(1))
    score_abs <- vapply(seq_along(bio_13), function(j)
      weighted_mean_13(abs(ds[, j]), weights_13, z), numeric(1))
    total_mean <- weighted_mean_13(score_total, weights_13, z)
    if (any(z) && abs(sum(score_mean) - total_mean) >
        1e-8 * max(1, abs(total_mean), sum(abs(score_mean)))) {
      stop("Additive score accounting failed in zone: ", name)
    }
    absolute_denominator <- sum(score_abs)
    share <- if (is.finite(absolute_denominator) && absolute_denominator > 0)
      100 * score_abs / absolute_denominator else rep(NA_real_, length(bio_13))
    m <- data.frame(
      zone = name, n_cells = sum(z), area_km2 = zone_area_13(z),
      variable = bio_13,
      mean_environment_A = mean_a, mean_environment_B = mean_b,
      mean_environment_A_minus_B = raw_mean,
      mean_score_A_minus_B = score_mean,
      mean_abs_score_difference = score_abs,
      abs_score_shift_share_percent = share,
      mean_total_score_A_minus_B = total_mean,
      mean_suitability_A_minus_B = weighted_mean_13(dp, weights_13, z),
      stringsAsFactors = FALSE
    )
    rows[[length(rows) + 1L]] <- cbind(meta[rep(1, nrow(m)), , drop = FALSE], m)
  }
  do.call(rbind, rows)
}
# ---------------------------------------------------------------------------
# 6. Compare CNRM and MIROC6 at matched grid cells, for all six scenarios
# ---------------------------------------------------------------------------
# Compare both clamping modes with the predictions validated in script 12.
# Attribute future differences using clamped additive scores, corresponding
# to the mode used for future projections.
gcm_contrast_rows_13 <- list()
current_future_rows_13 <- list()
horizon_rows_13 <- list()
horizon_area_rows_13 <- list()
all_cells_13 <- rep(TRUE, length(weights_13))

load_gcm_13 <- function(s) {
  x <- read_future_13(s$climate_folder)
  p <- read_values_13(s$prediction_file)
  pu <- read_values_13(file.path(clamp_predictions_13,
                                 paste0("prediction_", s$id, "_unclamped.tif")))
  sc <- score_matrix_13(x, TRUE)
  au <- rbind(audit_score_13(sc, p, s$id, "clamped"),
              audit_score_13(score_matrix_13(x, FALSE), pu, s$id, "unclamped"))
  list(x = x, score = sc, p = p, binary = p > p10_13, audit = au)
}
source_transition_13 <- read.csv(file.path(suitability_dir_13, "tables",
                                            "climatic_transition_areas_km2.csv"))
stopifnot(nrow(source_transition_13) == 6L)
check_ensemble_13 <- function(sc, cnrm, miroc) {
  # Reproduce continuous two-GCM mean BEFORE applying the fixed threshold.
  ep <- (cnrm$p + miroc$p) / 2
  saved <- read_values_13(file.path("Results", "future", paste0("ssp", sc$ssp),
                                    paste0(sc$year, "_new.grd")))
  saved_binary <- read_values_13(file.path(suitability_dir_13, "binary",
    paste0("binary_", sc$scenario, ".tif")), binary = TRUE) == 1
  if (max(abs(ep - saved)) > prediction_tol_13 ||
      !identical(saved > p10_13, saved_binary) ||
      !identical(ep > p10_13, saved_binary)) {
    stop("Original two-GCM ensemble failed validation: ", sc$scenario)
  }
  gain <- !present_suitable_13 & saved_binary
  stable <- present_suitable_13 & saved_binary
  loss <- present_suitable_13 & !saved_binary
  ref <- source_transition_13[source_transition_13$model == sc$scenario, ]
  stopifnot(nrow(ref) == 1L)
  if (any(abs(c(zone_area_13(gain), zone_area_13(loss), zone_area_13(stable)) -
              c(ref$gain_km2, ref$loss_km2, ref$stable_km2)) > area_tol_13)) {
    stop("Original ensemble area totals differ from script 05: ", sc$scenario)
  }
  list(p = saved, binary = saved_binary, gain = gain, stable = stable, loss = loss)
}

# ---------------------------------------------------------------------------
# 7. Compare the matched GCM projections and suitability across horizons
# ---------------------------------------------------------------------------
# Process one SSP at a time, both GCMs and both periods. Retain only the
# current matrices and the four climate/score matrices for that SSP.
for (ssp_i in c("245", "370", "585")) {
  cat("\nAnalysing SSP", ssp_i, ": paired GCMs and horizons.\n")
  horizon_data <- list()
  for (yr in c("2041", "2081")) {
    sc <- scenarios_13[scenarios_13$ssp == ssp_i & scenarios_13$year == yr, ]
    gm <- gcm_13[gcm_13$scenario == sc$scenario, ]
    cn <- gm[gm$gcm == "CNRM-ESM2-1", ]
    mi <- gm[gm$gcm == "MIROC6", ]
    C <- load_gcm_13(cn)
    M <- load_gcm_13(mi)
    score_audit_rows_13[[length(score_audit_rows_13) + 1L]] <- rbind(C$audit, M$audit)
    score_validation <- do.call(rbind, score_audit_rows_13)
    write_table_13(score_validation, "13_score_validation.csv")
    if (!all(score_validation$validated)) {
      print(score_validation[!score_validation$validated, ], row.names = FALSE)
      stop("Future linear-score formula did not reproduce saved MaxEnt outputs.")
    }
    E <- check_ensemble_13(sc, C, M)

    contrast_zones <- list(
      entire_domain = all_cells_13,
      current_suitable = present_suitable_13,
      ensemble_gain = E$gain,
      ensemble_stability = E$stable,
      ensemble_loss = E$loss,
      cnrm_only_suitable = C$binary & !M$binary,
      miroc_only_suitable = M$binary & !C$binary,
      both_gcm_suitable = C$binary & M$binary,
      cnrm_only_within_ensemble_gain = E$gain & C$binary & !M$binary,
      cnrm_only_within_ensemble_stability = E$stable & C$binary & !M$binary
    )
    meta <- data.frame(scenario = sc$scenario, ssp = ssp_i, period = sc$period,
                       comparison = "CNRM_minus_MIROC6", stringsAsFactors = FALSE)
    gcm_contrast_rows_13[[sc$scenario]] <-
      compare_zone_13(C$x, M$x, C$score, M$score, C$p, M$p, contrast_zones, meta)

    for (k in seq_along(gcm_names_13)) {
      label <- gcm_names_13[k]
      F <- if (k == 1L) C else M
      r <- if (k == 1L) cn else mi
      zones <- list(entire_domain = all_cells_13,
                    current_suitable = present_suitable_13,
                    individual_gain = !present_suitable_13 & F$binary,
                    individual_stability = present_suitable_13 & F$binary,
                    individual_loss = present_suitable_13 & !F$binary,
                    ensemble_gain = E$gain, ensemble_stability = E$stable)
      met <- data.frame(scenario = sc$scenario, gcm = label, ssp = ssp_i,
                        period = sc$period, comparison = "future_minus_current_both_clamped")
      # Current response probabilities/score are clamped here solely for
      # an equal-treatment comparison; current suitability zones are still
      # those from script 05 (original unclamped present).
      current_future_rows_13[[r$id]] <-
        compare_zone_13(F$x, current_x_13, F$score, current_score_clamped_13,
                        F$p, current_clamped_p_13, zones, met)

    }
    horizon_data[[yr]] <- list(C = C, M = M, E = E)
    rm(C, M, F, E)
    gc(verbose = FALSE)
  }

  early <- horizon_data[["2041"]]
  late <- horizon_data[["2081"]]
  # "Late-only stable" is a spatial comparison of two projected time slices:
  # currently suitable, not suitable in the mid-century ensemble, suitable
  # in the late-century ensemble.
  hz <- list(
    current_suitable = present_suitable_13,
    late_stable_not_mid = late$E$stable & !early$E$stable,
    mid_stable_not_late = early$E$stable & !late$E$stable,
    stable_both_horizons = early$E$stable & late$E$stable,
    lost_both_horizons = present_suitable_13 & !early$E$stable & !late$E$stable
  )
  stopifnot(abs(zone_area_13(late$E$stable) - zone_area_13(early$E$stable) -
                (zone_area_13(hz$late_stable_not_mid) -
                 zone_area_13(hz$mid_stable_not_late))) <= area_tol_13)
  horizon_area_rows_13[[ssp_i]] <- do.call(rbind, lapply(names(hz), function(zn) {
    z <- hz[[zn]]
    data.frame(ssp = ssp_i, zone = zn, n_cells = sum(z), area_km2 = zone_area_13(z),
      mean_ensemble_mid = weighted_mean_13(early$E$p, weights_13, z),
      mean_ensemble_late = weighted_mean_13(late$E$p, weights_13, z),
      mean_ensemble_late_minus_mid = weighted_mean_13(late$E$p - early$E$p, weights_13, z),
      mean_cnrm_late_minus_mid = weighted_mean_13(late$C$p - early$C$p, weights_13, z),
      mean_miroc_late_minus_mid = weighted_mean_13(late$M$p - early$M$p, weights_13, z))
  }))

  for (k in seq_along(gcm_names_13)) {
    label <- gcm_names_13[k]
    a <- if (k == 1L) late$C else late$M
    b <- if (k == 1L) early$C else early$M
    met <- data.frame(ssp = ssp_i, gcm = label, comparison = "2081-2100_minus_2041-2060")
    horizon_rows_13[[paste(ssp_i, label, sep = "_")]] <-
      compare_zone_13(a$x, b$x, a$score, b$score, a$p, b$p, hz, met)
  }
  # Export incremental tables for reproducibility and progress checks.
  write_table_13(do.call(rbind, gcm_contrast_rows_13), "13_gcm_contrast_scores.csv")
  write_table_13(do.call(rbind, current_future_rows_13), "13_current_future_score_shifts.csv")
  write_table_13(do.call(rbind, horizon_rows_13), "13_horizon_score_shifts.csv")
  write_table_13(do.call(rbind, horizon_area_rows_13), "13_horizon_area_summary.csv")
  cat("Completed SSP", ssp_i, "\n")
  rm(horizon_data, early, late, a, b)
  gc(verbose = FALSE)
}
score_validation <- do.call(rbind, score_audit_rows_13)
stopifnot(nrow(score_validation) == 26L, all(score_validation$validated))
gcm_contrast_summary <- do.call(rbind, gcm_contrast_rows_13)
current_future_summary <- do.call(rbind, current_future_rows_13)
horizon_shift_summary <- do.call(rbind, horizon_rows_13)
horizon_area_summary <- do.call(rbind, horizon_area_rows_13)
stopifnot(nrow(gcm_contrast_summary) == 6L * 10L * 5L,
          nrow(current_future_summary) == 12L * 7L * 5L,
          nrow(horizon_shift_summary) == 3L * 2L * 5L * 5L,
          nrow(horizon_area_summary) == 3L * 5L)

# ---------------------------------------------------------------------------
# 8. Report the validation status and exported analyses
# ---------------------------------------------------------------------------
print(feature_summary[, c("variable", "direction", "lambda", "score_per_current_IQR")],
      row.names = FALSE)
print(score_validation, row.names = FALSE)
message("Results saved to: ", output_dir_13)

# ============================================================================
