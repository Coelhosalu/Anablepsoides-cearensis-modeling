# =============================================================================
# 21 | Comparison of species-cluster and species-specific models
# =============================================================================
# Compare the four calibration rounds using the selected models, their
# recorded evaluation metrics, and model-specific suitability thresholds.
# Estimate P10 of species-cluster models retrospectively from the raster
# scores of their own training occurrence coordinates. Use the exact
# selected species-specific P10 (17). All map classifications use score > P10.
# Compare each map on its native domain and on the common intersection of
# valid cells. Differences are descriptive, not temporal range changes or
# evidence of model superiority.
#
# INPUTS
#   data/occurrences/ (three cluster occurrence CSVs, occ_ce_total.csv)
#   Results/distribution/1-3/ (pred.01-03.tif, all_results_prev1-3.csv; 02)
#   Results/future/current/current.tif, current_mapi.nemo.csv (03)
#   Results/suitability_change/binary/binary_current.tif (05)
#   Results/suitability_change/tables/climatic_transition_areas_km2.csv (05)
#   Results/field_survey_evaluation/19_earlier_model_reference.csv (19)
# OUTPUTS (Results/model_comparison/)
#   21_selected_model_metrics.csv, 21_area_by_model.csv,
#   21_area_comparison.csv, 21_common_domain_coverage.csv,
#   21_current_binary_audit.csv, 21_run_summary.csv and input/threshold audits
# REQUIREMENTS: terra. Run after scripts 02, 03, 05 and 19.
# =============================================================================

if (!requireNamespace("terra", quietly = TRUE)) stop("Install package terra.")

# 1. Project paths and parameters -------------------------------------------
root_21 <- "."
occ_dir_21 <- file.path(root_21, "data", "occurrences")
dist_dir_21 <- file.path(root_21, "Results", "distribution")
current_dir_21 <- file.path(root_21, "Results", "future", "current")
output_dir_21 <- file.path(root_21, "Results", "model_comparison")

dir.create(output_dir_21, recursive = TRUE, showWarnings = FALSE)

models_21 <- data.frame(
  round = 1:4,
  model = c("cluster_1", "cluster_2", "cluster_3", "species_specific"),
  fc = c("LQ", "LQH", "LQ", "L"),
  rm = c(0.5, 3, 0.5, 0.5),
  expected_coordinates = c(17L, 18L, 22L, 11L),
  candidate_expected = c(40L, 40L, 40L, 32L),
  background_requested = rep(1000L, 4),
  occurrence_file = file.path(occ_dir_21, c(
    "occ_cebavi_previous.csv", "occ_cebavi_previous_2.csv",
    "occ_anablepsoides_total.csv", "occ_ce_total.csv")),
  prediction_file = c(
    file.path(dist_dir_21, 1:3, sprintf("pred.%02d.tif", 1:3)),
    file.path(current_dir_21, "current.tif")),
  results_file = c(
    file.path(dist_dir_21, 1:3, paste0("all_results_prev", 1:3, ".csv")),
    file.path(current_dir_21, "current_mapi.nemo.csv")),
  stringsAsFactors = FALSE
)

current_p10_21 <- 0.73452246189117432  
current_binary_file_21 <- file.path(root_21, "Results", "suitability_change",
                                    "binary", "binary_current.tif")
reference_19_file_21 <- file.path(root_21, "Results", "field_survey_evaluation",
                                  "19_earlier_model_reference.csv")
grid_tol_21 <- 1e-8        # Grid-origin agreement only (decimal degrees)
threshold_audit_tol_21 <- 1e-7  
area_tol_21 <- 0.01        # Area reconciliation only (km2)
transition_file_21 <- file.path(root_21, "Results", "suitability_change",
                                "tables", "climatic_transition_areas_km2.csv")
if (!file.exists(transition_file_21)) stop("Missing transition-area table: ", transition_file_21)
transition_21 <- utils::read.csv(transition_file_21)
source_areas_21 <- unique(transition_21$current_suitable_km2)
stopifnot(length(source_areas_21) > 0L, all(is.finite(source_areas_21)),
          max(source_areas_21) - min(source_areas_21) <= area_tol_21)
reference_current_area_21 <- source_areas_21[1]
write_binary_maps_21 <- FALSE  # Optional GeoTIFFs, only in Results/model_comparison

write_21 <- function(x, filename) {
  utils::write.csv(x, file.path(output_dir_21, filename),
                   row.names = FALSE, na = "NA")
}
num_21 <- function(x) suppressWarnings(as.numeric(as.character(x)))
read_values_21 <- function(r) {
  v <- as.numeric(terra::values(r, mat = FALSE))
  stopifnot(length(v) == terra::ncell(r))
  v
}
pct_21 <- function(n, d) if (is.finite(d) && d > 0) 100 * n / d else NA_real_
reduce_percent_21 <- function(group, target) {
  if (is.finite(group) && group > 0) 100 * (group - target) / group else NA_real_
}

inputs_21 <- unique(c(models_21$occurrence_file, models_21$prediction_file,
                       models_21$results_file, current_binary_file_21))
missing_21 <- inputs_21[!file.exists(inputs_21)]
if (length(missing_21)) stop("Missing archived input(s):\n",
                              paste(missing_21, collapse = "\n"))
write_21(models_21, "21_input_manifest.csv")

# 2. Extract the archived evaluation statistics -----------------------------

metrics_21 <- vector("list", nrow(models_21))
for (i in seq_len(nrow(models_21))) {
  m <- models_21[i, ]
  d <- utils::read.csv(
    m$results_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  # Alternative CSV separator
  if (!all(c("fc", "rm", "AICc") %in% names(d))) {
    d <- utils::read.csv2(
      m$results_file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }

  names(d) <- trimws(names(d))
  required <- c("fc", "rm", "AICc", "delta.AICc", "auc.train",
                "auc.val.avg", "or.10p.avg", "or.mtp.avg")
  if (!all(required %in% names(d))) stop(
    "Unexpected ENMeval columns in ", m$results_file, ": ",
    paste(setdiff(required, names(d)), collapse = ", "))
  d$fc <- trimws(as.character(d$fc))
  for (nm in intersect(c("rm", "AICc", "delta.AICc", "ncoef",
       "auc.train", "auc.val.avg", "auc.val.sd", "or.10p.avg",
       "or.10p.sd", "or.mtp.avg", "or.mtp.sd", "cbi.val.avg",
       "cbi.val.sd"), names(d))) d[[nm]] <- num_21(d[[nm]])

  keys_expected <- with(expand.grid(fc = c("L", "LQ", "H", "LQH"),
    rm = seq(0.5, if (i == 4L) 4 else 5, by = 0.5),
    stringsAsFactors = FALSE), paste(fc, rm, sep = "_"))
  keys <- paste(d$fc, d$rm, sep = "_")
  selected <- which(d$fc == m$fc & abs(d$rm - m$rm) <= 1e-10)
  stopifnot(length(selected) == 1L)
  s <- d[selected, , drop = FALSE]

  # Use recorded delta.AICc and additional criteria for the three pooled
  # models. Do not use an AICc comparison across the four rounds.
  ties <- which(is.finite(d$AICc) & is.finite(d$delta.AICc) &
                  abs(d$delta.AICc) <= 1e-8)
  shortlist <- ties
  if (i < 4L && length(shortlist)) {
    auc <- d$auc.val.avg[shortlist]
    shortlist <- if (any(is.finite(auc))) {
      shortlist[which(is.finite(auc) & auc == max(auc[is.finite(auc)]))]
    } else integer()
    if (length(shortlist)) {
      om <- d$or.10p.avg[shortlist]
      shortlist <- if (any(is.finite(om))) {
        shortlist[which(is.finite(om) & om == min(om[is.finite(om)]))]
      } else integer()
    }
  }
  get <- function(nm) if (nm %in% names(s)) as.numeric(s[[nm]][1]) else NA_real_
  looa <- get("auc.val.avg")
  om10 <- get("or.10p.avg")
  ommtp <- get("or.mtp.avg")
  metrics_21[[i]] <- data.frame(
    round = i, model = m$model, fc = m$fc, rm = m$rm,
    candidate_expected = length(keys_expected),
    candidate_rows = nrow(d),
    missing_configurations = length(setdiff(keys_expected, keys)),
    unexpected_configurations = length(setdiff(keys, keys_expected)),
    duplicated_configuration_rows = sum(duplicated(keys)),
    finite_AICc_configurations = sum(is.finite(d$AICc)),
    nonfinite_AICc_configurations = sum(!is.finite(d$AICc)),
    ncoef = get("ncoef"), AICc = get("AICc"),
    delta_AICc = get("delta.AICc"),
    archived_selection_matches_rule = selected %in% shortlist,
    auc_training_pb = get("auc.train"),
    auc_validation_pb_avg = looa,
    auc_validation_sd_archived = get("auc.val.sd"),
    omission_p10_avg = om10,
    omission_mtp_avg = ommtp,
    cbi_validation_avg_archived = get("cbi.val.avg"),
    note = "Archived ENMeval statistics; no direct ranking across rounds",
    stringsAsFactors = FALSE)
}
metrics_21 <- do.call(rbind, metrics_21)
write_21(metrics_21, "21_selected_model_metrics.csv")
cat("\nARCHIVED MODEL METRICS (NOT A CROSS-MODEL RANKING):\n")
print(metrics_21, row.names = FALSE)
if (any(metrics_21$missing_configurations != 0 |
        metrics_21$unexpected_configurations != 0 |
        metrics_21$duplicated_configuration_rows != 0)) {
  warning("Candidate inventories differ from archived design; inspect metrics table.")
}
if (any(!metrics_21$archived_selection_matches_rule)) {
  warning("An explicit archived raster configuration does not match reconstructed selection rule. Inspect before reporting.")
}

# 3. Audit original occurrences and continuous rasters ----------------------
read_occ_21 <- function(path) {
  d <- utils::read.csv(path, sep = ";", header = TRUE,
                       stringsAsFactors = FALSE, check.names = FALSE)
  if (ncol(d) < 3L || nrow(d) == 0L ||
      !identical(tolower(trimws(names(d)[2:3])), c("long", "lat"))) {
    stop("Expected original columns 2:3 (long, lat): ", path)
  }
  xy <- data.frame(long = num_21(d[[2]]), lat = num_21(d[[3]]))
  if (any(!is.finite(xy$long) | !is.finite(xy$lat) |
          abs(xy$long) > 180 | abs(xy$lat) > 90)) {
    stop("Invalid occurrence coordinates: ", path)
  }
  xy <- xy[!duplicated(xy), , drop = FALSE]
  attr(xy, "raw_rows") <- nrow(d)
  xy
}

read_pred_21 <- function(p) {
  r <- terra::rast(p)
  cr <- terra::crs(r)
  if (terra::nlyr(r) != 1L || is.na(cr) || !nzchar(cr)) {
    stop("Expected a single-band raster with defined CRS: ", p)
  }
  if (!terra::is.lonlat(r)) stop("Expected the original geographic WorldClim grid: ", p)
  r
}

pred_21 <- lapply(models_21$prediction_file, read_pred_21)
names(pred_21) <- models_21$model
threshold_rows_21 <- vector("list", length(pred_21))
thresholds_21 <- numeric(length(pred_21))

for (i in seq_along(pred_21)) {
  r <- pred_21[[i]]
  xy <- read_occ_21(models_21$occurrence_file[i])
  p <- terra::vect(xy[, c("long", "lat")], geom = c("long", "lat"),
                   crs = "EPSG:4326")
  p <- terra::project(p, terra::crs(r))
  cells <- terra::cellFromXY(r, terra::crds(p))
  extracted <- as.data.frame(terra::extract(r, terra::crds(p)))
  scores <- as.numeric(extracted[[ncol(extracted)]])
  stopifnot(length(scores) == nrow(xy), length(cells) == nrow(xy))
  ok <- is.finite(scores) & !is.na(cells)
  n_distinct <- length(unique(cells[ok]))
  empirical <- if (all(ok)) unname(stats::quantile(scores, 0.1, type = 7)) else NA_real_
  threshold <- if (i == 4L) current_p10_21 else empirical
  thresholds_21[i] <- threshold
  threshold_rows_21[[i]] <- data.frame(
    round = i, model = models_21$model[i],
    raw_rows = attr(xy, "raw_rows"), unique_coordinates = nrow(xy),
    expected_coordinates = models_21$expected_coordinates[i],
    valid_coordinate_scores = sum(ok), unique_valid_cells = n_distinct,
    duplicate_valid_cells = sum(ok) - n_distinct,
    n_invalid_scores = sum(!ok), input_suitability_range_valid =
      all(scores[ok] >= 0 & scores[ok] <= 1),
    training_empirical_P10 = empirical,
    threshold_used = threshold,
    threshold_full_precision = sprintf("%.17g", threshold),
    threshold_origin = if (i == 4L)
      "Exact selected MaxEnt model P10 (script 17; script 05)" else
      "Empirical P10 of archived training-coordinate raster scores (type 7)",
    strict_omitted_training_coordinates = if (all(ok)) sum(scores <= threshold) else NA_integer_,
    training_below_threshold = if (all(ok)) sum(scores < threshold) else NA_integer_,
    training_ties_at_threshold = if (all(ok)) sum(scores == threshold) else NA_integer_,
    binary_rule = "prediction > threshold",
    stringsAsFactors = FALSE)
}
threshold_audit_21 <- do.call(rbind, threshold_rows_21)
write_21(threshold_audit_21, "21_occurrence_threshold_audit.csv")
cat("\nOCCURRENCE AND THRESHOLD AUDIT:\n")
print(threshold_audit_21, row.names = FALSE)
if (any(threshold_audit_21$unique_coordinates != threshold_audit_21$expected_coordinates) ||
    any(threshold_audit_21$n_invalid_scores != 0L) ||
    any(threshold_audit_21$duplicate_valid_cells != 0L) ||
    any(!threshold_audit_21$input_suitability_range_valid) ||
    any(!is.finite(thresholds_21))) {
  stop("Review 21_occurrence_threshold_audit.csv. Do not treat a modified occurrence file as the original training sample.")
}
if (abs(threshold_audit_21$training_empirical_P10[4] - current_p10_21) >
    threshold_audit_tol_21) {
  warning("The raster-derived focal P10 differs from the exact fitted-model P10. Primary classification remains the exact P10.")
}

# Independent check that the first two empirical thresholds reproduce script 19.
# If the file is unavailable, continue but report that provenance check as NA.
audit19_21 <- data.frame(round = 1:2,
  earlier_P10 = NA_real_, recomputed_P10 = thresholds_21[1:2],
  earlier_n = NA_integer_, recomputed_n = threshold_audit_21$unique_coordinates[1:2],
  matches = NA, stringsAsFactors = FALSE)
if (file.exists(reference_19_file_21)) {
  ref <- utils::read.csv(reference_19_file_21, stringsAsFactors = FALSE)
  stopifnot(all(c("expedition", "training_records", "training_p10_empirical") %in% names(ref)))
  j <- match(1:2, ref$expedition)
  stopifnot(!anyNA(j), !anyDuplicated(ref$expedition))
  audit19_21$earlier_P10 <- as.numeric(ref$training_p10_empirical[j])
  audit19_21$earlier_n <- as.integer(ref$training_records[j])
  audit19_21$matches <- abs(audit19_21$earlier_P10 -
    audit19_21$recomputed_P10) <= threshold_audit_tol_21 &
    audit19_21$earlier_n == audit19_21$recomputed_n
}
write_21(audit19_21, "21_script19_threshold_reconciliation.csv")
if (file.exists(reference_19_file_21) && !isTRUE(all(audit19_21$matches))) {
  stop("The historical thresholds disagree with script 19. Review the archived files before continuing.")
}

# Attach occurrence counts and threshold information to metrics for Table S2.
metrics_21$occurrence_coordinates <- threshold_audit_21$unique_coordinates
metrics_21$unique_climate_cells <- threshold_audit_21$unique_valid_cells
metrics_21$threshold_used <- thresholds_21
metrics_21$threshold_full_precision <- threshold_audit_21$threshold_full_precision
metrics_21$threshold_origin <- threshold_audit_21$threshold_origin
write_21(metrics_21, "21_selected_model_metrics.csv")

# 4. Native domain and exact current binary reconciliation -------------------
# Use geographic cell areas (km2), preserving native NA/finite data domains.
# Numeric vectors of the original grids are used for fast cell-wise totals.
native_21 <- vector("list", length(pred_21))
for (i in seq_along(pred_21)) {
  r <- pred_21[[i]]
  v <- read_values_21(r)
  valid <- is.finite(v)
  if (!any(valid) || any(!is.na(v) & !valid) ||
      any(v[valid] < 0 | v[valid] > 1)) stop(
        "Invalid continuous prediction values: ", models_21$prediction_file[i])
  a <- read_values_21(terra::cellSize(r, unit = "km"))
  stopifnot(all(is.finite(a[valid])), all(a[valid] > 0))
  strict <- valid & v > thresholds_21[i]
  equal <- valid & v == thresholds_21[i]
  native_21[[i]] <- data.frame(round = i, model = models_21$model[i],
    domain = "native", valid_cells = sum(valid),
    valid_area_km2 = sum(a[valid]), suitable_cells = sum(strict),
    suitable_area_km2 = sum(a[strict]),
    suitable_percent_domain = pct_21(sum(a[strict]), sum(a[valid])),
    threshold_tied_cells = sum(equal), threshold_tied_area_km2 = sum(a[equal]))
}
native_21 <- do.call(rbind, native_21)
write_21(native_21, "21_native_domain_areas.csv")

# The final species-specific map must reproduce the CURRENT script-05 binary.
current_21 <- pred_21[[4]]
saved_binary_21 <- read_pred_21(current_binary_file_21)
stopifnot(terra::compareGeom(current_21, saved_binary_21, stopOnError = FALSE))
current_values_21 <- read_values_21(current_21)
binary_values_21 <- read_values_21(saved_binary_21)
v4 <- is.finite(current_values_21)
b4 <- v4 & current_values_21 > current_p10_21
binary_mask_match <- all(v4 == is.finite(binary_values_21))
binary_classes_ok <- all(binary_values_21[is.finite(binary_values_21)] %in% c(0, 1))
mismatch <- if (binary_mask_match && binary_classes_ok)
  sum(binary_values_21[v4] != as.integer(b4[v4])) else NA_integer_
current_native_area <- native_21$suitable_area_km2[4]
current_check_21 <- data.frame(
  p10_full_precision = sprintf("%.17g", current_p10_21),
  original_binary = current_binary_file_21,
  valid_masks_match = binary_mask_match, binary_classes_valid = binary_classes_ok,
  class_mismatch_cells = mismatch,
  recalculated_suitable_cells = sum(b4),
  saved_binary_suitable_cells = sum(binary_values_21 == 1, na.rm = TRUE),
  recalculated_suitable_km2 = current_native_area,
  reference_suitable_km2 = reference_current_area_21,
  area_difference_km2 = current_native_area - reference_current_area_21,
  audit_passed = binary_mask_match && binary_classes_ok &&
    isTRUE(mismatch == 0L) &&
    abs(current_native_area - reference_current_area_21) <= area_tol_21)
write_21(current_check_21, "21_current_binary_audit.csv")
cat("\nCURRENT BINARY AUDIT:\n")
print(current_check_21, row.names = FALSE)
if (!isTRUE(current_check_21$audit_passed)) stop(
  "The final prediction does not reproduce the script-05 binary. Inspect 21_current_binary_audit.csv.")

# 5. Common valid domain: intersect four aligned grids -----------------------
align_to_current_21 <- function(r, template) {
  if (!isTRUE(terra::compareGeom(r, template, crs = TRUE, ext = FALSE,
        rowcol = FALSE, res = TRUE, stopOnError = FALSE))) {
    stop("Historical grid has different CRS or resolution; inspect original raster geometry.")
  }
  if (any(abs(terra::origin(r) - terra::origin(template)) > grid_tol_21)) {
    stop("Historical raster origin is not aligned to current grid; no resampling performed.")
  }
  # Crop only if overlap is present. terra::crop throws an error otherwise.
  y <- terra::crop(r, terra::ext(template), snap = "near")
  y <- terra::extend(y, terra::ext(template), snap = "near")
  y <- terra::crop(y, terra::ext(template), snap = "near")
  if (!isTRUE(terra::compareGeom(y, template, stopOnError = FALSE))) {
    stop("Cannot align raster by crop/extend alone.")
  }
  y
}

aligned_21 <- lapply(pred_21, align_to_current_21, template = current_21)
vals_21 <- lapply(aligned_21, read_values_21)
valid_all_21 <- Reduce("&", lapply(vals_21, is.finite))
stopifnot(any(valid_all_21))
a4 <- read_values_21(terra::cellSize(current_21, unit = "km"))
stopifnot(all(is.finite(a4[valid_all_21])), all(a4[valid_all_21] > 0))
common_area_21 <- sum(a4[valid_all_21])
strict_maps_21 <- lapply(seq_along(vals_21), function(i)
  valid_all_21 & vals_21[[i]] > thresholds_21[i])
common_21 <- do.call(rbind, lapply(seq_along(vals_21), function(i) {
  eq <- valid_all_21 & vals_21[[i]] == thresholds_21[i]
  b <- strict_maps_21[[i]]
  data.frame(round = i, model = models_21$model[i],
    domain = "common_four_model_intersection",
    valid_cells = sum(valid_all_21), valid_area_km2 = common_area_21,
    suitable_cells = sum(b), suitable_area_km2 = sum(a4[b]),
    suitable_percent_domain = pct_21(sum(a4[b]), common_area_21),
    threshold_tied_cells = sum(eq), threshold_tied_area_km2 = sum(a4[eq]))
}))
area_21 <- rbind(native_21, common_21)
stopifnot(all(common_21$valid_area_km2 <= native_21$valid_area_km2 + area_tol_21),
          all(common_21$suitable_area_km2 <= native_21$suitable_area_km2 + area_tol_21))
write_21(area_21, "21_area_by_model.csv")
common_coverage_21 <- data.frame(
  model = models_21$model, native_valid_area_km2 = native_21$valid_area_km2,
  common_valid_area_km2 = common_area_21,
  common_percent_of_native_domain = 100 * common_area_21 / native_21$valid_area_km2,
  native_suitable_area_km2 = native_21$suitable_area_km2,
  common_suitable_area_km2 = common_21$suitable_area_km2,
  suitable_area_outside_common_km2 = native_21$suitable_area_km2 -
    common_21$suitable_area_km2)
write_21(common_coverage_21, "21_common_domain_coverage.csv")

# 6. Area reduction relative to each pooled prediction ----------------------
# The round-3 vs round-4 common-domain comparison is the primary contrast.
# The other two grouped rounds are provided descriptively for transparency.
contrast_21 <- do.call(rbind, lapply(1:3, function(i) {
  g <- strict_maps_21[[i]]
  f <- strict_maps_21[[4]]
  overlap <- sum(a4[g & f])
  only_g <- sum(a4[g & !f])
  only_f <- sum(a4[!g & f])
  union <- overlap + only_g + only_f
  ga <- common_21$suitable_area_km2[i]
  fa <- common_21$suitable_area_km2[4]
  stopifnot(abs(ga - overlap - only_g) <= area_tol_21,
            abs(fa - overlap - only_f) <= area_tol_21)
  data.frame(
    cluster_round = i, pooled_model = models_21$model[i],
    focal_model = models_21$model[4], primary_comparison = i == 3L,
    pooled_p10 = thresholds_21[i], focal_p10 = thresholds_21[4],
    native_pooled_suitable_km2 = native_21$suitable_area_km2[i],
    native_focal_suitable_km2 = native_21$suitable_area_km2[4],
    native_reduction_percent = reduce_percent_21(native_21$suitable_area_km2[i],
                                                native_21$suitable_area_km2[4]),
    common_valid_area_km2 = common_area_21,
    common_pooled_suitable_km2 = ga, common_focal_suitable_km2 = fa,
    common_reduction_km2 = ga - fa,
    common_reduction_percent = reduce_percent_21(ga, fa),
    common_both_suitable_km2 = overlap, common_pooled_only_km2 = only_g,
    common_focal_only_km2 = only_f, common_jaccard_percent = pct_21(overlap, union),
    stringsAsFactors = FALSE)
}))
write_21(contrast_21, "21_area_comparison.csv")
cat("\nSUITABLE AREA BY MODEL:\n")
print(area_21[, c("model", "domain", "valid_area_km2", "suitable_cells",
                  "suitable_area_km2", "suitable_percent_domain")],
      row.names = FALSE)
cat("\nAREA COMPARISON (PRIMARY: ROUND 3 VS SPECIES-SPECIFIC; COMMON DOMAIN):\n")
print(contrast_21[, c("pooled_model", "primary_comparison",
  "common_pooled_suitable_km2", "common_focal_suitable_km2",
  "common_reduction_percent", "native_reduction_percent")], row.names = FALSE)

# Optional common-domain binary maps.
if (isTRUE(write_binary_maps_21)) {
  bdir <- file.path(output_dir_21, "binary_maps")
  dir.create(bdir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(pred_21)) {
    vv <- ifelse(valid_all_21, as.integer(strict_maps_21[[i]]), NA_integer_)
    bb <- terra::setValues(terra::rast(current_21), vv)
    terra::writeRaster(bb, file.path(bdir,
      paste0(models_21$model[i], "_common_binary.tif")),
      overwrite = TRUE, datatype = "INT1U")
  }
}
write_21(data.frame(
  status = "complete",
  models = nrow(models_21),
  current_binary_reproduced = current_check_21$audit_passed,
  common_domain_cells = sum(valid_all_21), common_domain_km2 = common_area_21,
  common_percent_of_focal_domain = 100 * common_area_21 / native_21$valid_area_km2[4],
  all_candidate_configurations_match_design = all(
    metrics_21$missing_configurations == 0 &
    metrics_21$unexpected_configurations == 0 &
    metrics_21$duplicated_configuration_rows == 0),
  all_archived_selections_match_rule = all(metrics_21$archived_selection_matches_rule),
  primary_comparison = "cluster_3 vs species_specific on four-model common domain",
  primary_binary_rule = "prediction > model-specific threshold",
  area_interpretation = "Descriptive difference in predictions; not temporal change or model superiority",
  terra_version = as.character(utils::packageVersion("terra"))),
  "21_run_summary.csv")
cat("\nCompleted. Results in: ", output_dir_21, "\n", sep = "")
cat("Original models, rasters, occurrence files and script-05 outputs unchanged.\n")
