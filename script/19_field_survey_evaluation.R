# =============================================================================
# 19 | Evaluation of species-cluster predictions at field occurrences
# =============================================================================
# Extract climatic suitability at records added following the first and second
# expeditions from the corresponding preceding species-cluster prediction.
# Compare added occurrence scores with the retrospective model-specific
# 10th-percentile raster training-presence threshold and detect cells used
# during the earlier calibration. Interpret only field-confirmed additions.
# Targeted detections are not independent spatial validation, and non-detections
# are not treated as absences.
#
# INPUTS
#   data/occurrences/occ_cebavi_previous.csv, occ_cebavi_previous_2.csv,
#     occ_anablepsoides_total.csv
#   data/occurrences/19_confirm_field_provenance.csv
#     (candidate_id and field_status; based on the field/collection records)
#   Results/distribution/1/pred.01.tif, 2/pred.02.tif, 3/pred.03.tif (02)
# OUTPUTS (Results/field_survey_evaluation/)
#   19_round_audit.csv, 19_earlier_model_reference.csv,
#   19_candidate_additions.csv, 19_evaluated_additions.csv,
#   19_new_occurrence_evaluation_summary.csv
# =============================================================================

if (!requireNamespace("terra", quietly = TRUE)) stop("Install the terra package.")

# ---------------------------------------------------------------------------
# 1. Inputs. Match the original distribution calibration script.
# ---------------------------------------------------------------------------
root_19 <- "."
occ_dir_19 <- file.path(root_19, "data", "occurrences")
dist_dir_19 <- file.path(root_19, "Results", "distribution")
output_19 <- file.path(root_19, "Results", "field_survey_evaluation")
dir.create(output_19, recursive = TRUE, showWarnings = FALSE)

occ_files_19 <- file.path(occ_dir_19, c(
  "occ_cebavi_previous.csv",
  "occ_cebavi_previous_2.csv",
  "occ_anablepsoides_total.csv"
))
pred_files_19 <- file.path(dist_dir_19, 1:3,
                            sprintf("pred.%02d.tif", 1:3))
# Use original full calibration projections

expected_visits_19 <- c(9L, 12L) # Number of surveyed localities per expedition.
provenance_file_19 <- file.path(occ_dir_19, "19_confirm_field_provenance.csv")
if (!file.exists(provenance_file_19)) {
  stop("Missing field-provenance input: ", provenance_file_19)
}

missing_19 <- c(occ_files_19, pred_files_19)[!file.exists(c(occ_files_19, pred_files_19))]
if (length(missing_19)) stop("Missing archived input(s):\n",
                             paste(missing_19, collapse = "\n"))

write_19 <- function(x, filename) {
  utils::write.csv(x, file.path(output_19, filename), row.names = FALSE, na = "")
}

coord_key_19 <- function(x, y) {
  # Full double precision: only identical coordinates are considered duplicates.
  paste(sprintf("%.17g", x), sprintf("%.17g", y), sep = "|")
}

num_19 <- function(x) suppressWarnings(as.numeric(as.character(x)))

check_coords_19 <- function(x, y, source) {
  if (any(!is.finite(x) | !is.finite(y) | abs(x) > 180 | abs(y) > 90)) {
    stop("Missing or invalid decimal-degree coordinates in: ", source)
  }
}

read_occ_19 <- function(path) {
  raw <- utils::read.csv(path, header = TRUE, sep = ";",
                         stringsAsFactors = FALSE, check.names = FALSE)
  if (ncol(raw) < 3L || nrow(raw) < 1L) stop("Empty/invalid occurrence CSV: ", path)
  if (!identical(tolower(trimws(names(raw)[2:3])), c("long", "lat"))) {
    stop("Expected original columns 2:3 to be long, lat in ", path,
         ". Inspect column names rather than guessing coordinate order.")
  }
  x <- num_19(raw[[2]])
  y <- num_19(raw[[3]])
  check_coords_19(x, y, path)
  k <- coord_key_19(x, y)
  labels <- vapply(unique(k), function(z) {
    paste(unique(as.character(raw[[1]][k == z])), collapse = "; ")
  }, character(1))
  keep <- !duplicated(k)
  out <- data.frame(key = k[keep], long = x[keep], lat = y[keep],
                    source_label = unname(labels), stringsAsFactors = FALSE)
  attr(out, "raw_rows") <- nrow(raw)
  out
}

extract_19 <- function(r, d) {
  if (!nrow(d)) return(data.frame(cell = numeric(), score = numeric()))
  # Coordinates in original occurrence and optional visits tables are WGS84.
  points <- terra::vect(d[, c("long", "lat"), drop = FALSE],
                       geom = c("long", "lat"), crs = "EPSG:4326")
  points <- terra::project(points, terra::crs(r))
  xy <- terra::crds(points)
  cell <- terra::cellFromXY(r, xy)
  values <- as.data.frame(terra::extract(r, xy))
  score <- values[[ncol(values)]]
  if (length(score) != nrow(d)) stop("Raster extraction did not preserve row count.")
  data.frame(cell = cell, score = score)
}

read_pred_19 <- function(path) {
  r <- terra::rast(path)
  if (terra::nlyr(r) != 1L || is.na(terra::crs(r)) || !nzchar(terra::crs(r))) {
    stop("Expected single-layer prediction with a defined CRS: ", path)
  }
  r
}

occ_19 <- lapply(occ_files_19, read_occ_19)
pred_19 <- lapply(pred_files_19, read_pred_19)
round_audit_19 <- do.call(rbind, lapply(1:3, function(j) {
  d <- occ_19[[j]]
  e <- extract_19(pred_19[[j]], d)
  old <- if (j == 1L) character() else occ_19[[j - 1L]]$key
  data.frame(round = j, occurrence_file = occ_files_19[j],
             prediction_file = pred_files_19[j],
             archived_fc = c("LQ", "LQH", "LQ")[j],
             archived_rm = c(0.5, 3, 0.5)[j],
             raw_rows = attr(d, "raw_rows"), unique_coordinates = nrow(d),
             finite_training_scores = sum(is.finite(e$score)),
             unique_training_cells = length(unique(e$cell[is.finite(e$score)])),
             added_coordinates = if (j == 1L) NA_integer_ else sum(!d$key %in% old),
             previous_coordinates_missing = if (j == 1L) NA_integer_ else sum(!old %in% d$key),
             prospective_test_role = c("expedition_1", "expedition_2",
                                       "none_post_expedition")[j])
}))
write_19(round_audit_19, "19_round_audit.csv")
print(round_audit_19, row.names = FALSE)

if (any(round_audit_19$previous_coordinates_missing > 0, na.rm = TRUE)) {
  warning("Occurrence files are not strictly cumulative. Inspect additions/removals;",
          " do not assume every added coordinate is a new field occurrence.")
}

# ---------------------------------------------------------------------------
# 2. Earlier-model references and candidate additions
# ---------------------------------------------------------------------------
refs_19 <- vector("list", 2L)
candidates_19 <- vector("list", 2L)
training_19 <- vector("list", 2L)

for (j in 1:2) {
  old <- occ_19[[j]]
  new <- occ_19[[j + 1L]]
  r <- pred_19[[j]]
  tr <- extract_19(r, old)
  if (any(!is.finite(tr$score))) {
    stop("Earlier calibration occurrence(s) lack finite raster scores in round ", j,
         ". Inspect 19_round_audit.csv before using a reference threshold.")
  }
  if (any(tr$score < 0 | tr$score > 1)) stop("Expected suitability scores in [0,1].")
  p10 <- unname(stats::quantile(tr$score, 0.10, type = 7))
  mtp <- min(tr$score)
  refs_19[[j]] <- data.frame(
    expedition = j, guide_model = paste0("pred.", sprintf("%02d", j)),
    training_records = nrow(old), training_cells = length(unique(tr$cell)),
    training_min = mtp, training_p10_empirical = p10,
    training_median = stats::median(tr$score), training_max = max(tr$score),
    p10_definition = "quantile type 7; score >= threshold; retrospective comparison",
    guidance_provenance = "preceding_calibration_stage"
  )
  training_19[[j]] <- list(points = old, cells = tr$cell, scores = tr$score,
                          raster = r, p10 = p10, mtp = mtp)

  add <- new[!new$key %in% old$key, , drop = FALSE]
  ex <- extract_19(r, add)
  in_training_cell <- !is.na(ex$cell) & ex$cell %in% tr$cell
  if (any(is.finite(ex$score) & (ex$score < 0 | ex$score > 1))) {
    stop("Candidate scores outside [0,1] in round ", j)
  }
  n <- nrow(add)
  candidates_19[[j]] <- data.frame(
    expedition = rep(j, n),
    candidate_id = if (n > 0) paste0("E", j, ":", add$key) else character(),
    long = add$long, lat = add$lat, source_label = add$source_label,
    earlier_model_score = ex$score, raster_cell = ex$cell,
    same_cell_as_earlier_training = in_training_cell,
    retrospective_p10 = rep(p10, n),
    meets_retro_p10 = ifelse(is.finite(ex$score), ex$score >= p10, NA),
    meets_retro_mtp = ifelse(is.finite(ex$score), ex$score >= mtp, NA),
    stringsAsFactors = FALSE
  )
}
refs_19 <- do.call(rbind, refs_19)
candidates_19 <- do.call(rbind, candidates_19)
write_19(refs_19, "19_earlier_model_reference.csv")
write_19(candidates_19, "19_candidate_additions.csv")

# ---------------------------------------------------------------------------
# 3. Apply field and collection provenance

provenance <- utils::read.csv(provenance_file_19, stringsAsFactors = FALSE,
                              colClasses = "character", check.names = FALSE)
if (!all(c("candidate_id", "field_status") %in% names(provenance)) ||
    anyDuplicated(provenance$candidate_id) ||
    !setequal(provenance$candidate_id, candidates_19$candidate_id)) {
  stop("Field provenance does not match the candidate additions.")
}
status <- tolower(trimws(provenance$field_status[match(candidates_19$candidate_id,
                                                        provenance$candidate_id)]))
allowed <- c("new_cearensis", "known_site", "collection", "other", "unverified")
if (anyNA(status) || any(!status %in% allowed)) stop("Invalid field_status.")
candidates_19$field_status <- status
candidates_19$independent_of_training_cell <- !candidates_19$same_cell_as_earlier_training &
  is.finite(candidates_19$earlier_model_score)
write_19(candidates_19, "19_evaluated_additions.csv")
if (any(status == "unverified")) warning("Some candidate field statuses are unverified and excluded.")

summarize_new_19 <- function(j) {
  d <- candidates_19[candidates_19$expedition == j, , drop = FALSE]
  confirmed <- d[d$field_status == "new_cearensis", , drop = FALSE]
  eligible <- confirmed[confirmed$independent_of_training_cell, , drop = FALSE]
  # Multiple detections in the same raster cell are not separate climatic tests.
  unique_cells <- eligible[!duplicated(eligible$raster_cell), , drop = FALSE]
  v <- unique_cells$earlier_model_score
  n <- length(v)
  data.frame(
    expedition = j, surveyed_visits_reported = expected_visits_19[j],
    candidate_additions = nrow(d), unverified = sum(d$field_status == "unverified"),
    confirmed_new_records = nrow(confirmed),
    confirmed_same_earlier_training_cell = sum(confirmed$same_cell_as_earlier_training),
    confirmed_without_finite_score = sum(!is.finite(confirmed$earlier_model_score)),
    evaluable_new_records = nrow(eligible), evaluable_unique_new_cells = n,
    min_suitability = if (n) min(v) else NA_real_,
    median_suitability = if (n) stats::median(v) else NA_real_,
    max_suitability = if (n) max(v) else NA_real_,
    n_meeting_retro_p10 = if (n) sum(unique_cells$meets_retro_p10) else NA_integer_,
    percent_meeting_retro_p10 = if (n) 100 * mean(unique_cells$meets_retro_p10) else NA_real_,
    evaluation_status = if (any(d$field_status == "unverified")) "provenance_incomplete"
      else if (!n) "no_eligible_new_cells"
      else "retrospective_preceding_model"
  )
}
summary_19 <- do.call(rbind, lapply(1:2, summarize_new_19))
write_19(summary_19, "19_new_occurrence_evaluation_summary.csv")
cat("\nNEW OCCURRENCE EVALUATION:\n")
print(summary_19, row.names = FALSE)

message("Results saved to: ", output_19)
