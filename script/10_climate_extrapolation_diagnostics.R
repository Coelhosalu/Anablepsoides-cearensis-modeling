# =============================================================================
# 10 | Climate quality assessment and environmental extrapolation (MESS)
# =============================================================================
# Document the climate-layer quality assessment underlying the exclusion of
# BCC-CSM2-MR; quantify environmental novelty in the 12 retained CMIP6
# projections using the Multivariate Environmental Similarity Surface (MESS).
# Export the sampled and full current environmental ranges for script 11.
#
# INPUTS
#   data/worldclim_alt_present/*.tif (WorldClim 2.1, 30 arcsec)
#   data/cmip6/wc2.1_30s_bioc_<GCM>_ssp<SSP>_<period>/*.tif
#     (12 retained datasets; also BCC-CSM2-MR SSP245 2041–2060 for climate QC)
#   data/shapefiles/mapi_nemo.shp
#   Results/future/current/current.tif (reference grid, script 03)
# OUTPUTS (Results/climate_extrapolation/)
#   10_current_predictor_audit.csv
#   10_gcm_comparison_ssp245_2041.csv, 10_bio7_consistency_audit.csv
#   audits/10_climate_input_audit_12_projections.csv
#   audits/10_temperature_input_audit.csv
#   mess/mess_<GCM>_ssp<SSP>_<start_year>.tif (12 rasters)
#   mess/10_mess_reference_sample.csv, mess/10_mess_reference_sample.rds
#   mess/10_mess_reference_range_audit.csv, mess/10_mess_all_projections.csv
#
# MESS < 0 denotes at least one predictor outside the sampled current range;
# it does not establish novelty of predictor combinations or biological risk.
# =============================================================================

library(raster)
library(terra)
library(dismo)

current_dir <- "data/worldclim_alt_present"
future_dir <- "data/cmip6"
output_dir <- "Results/climate_extrapolation"
audit_dir <- file.path(output_dir, "audits")
mess_dir <- file.path(output_dir, "mess")
for (d in c(output_dir, audit_dir, mess_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
extent_brasil <- raster::extent(-75.05, -33.75, -34.80, 5.25)
mapi_nemo <- raster::shapefile("data/shapefiles/mapi_nemo.shp")
bio_ids <- c(15L, 16L, 18L, 4L, 7L)
bio_names <- paste0("BIO", bio_ids)
# Apply the same spatial extent and calibration mask used in script 03.
crop_and_mask <- function(x) {
  x <- raster::crop(x, extent_brasil)
  raster::crop(raster::mask(x, mapi_nemo), mapi_nemo)
}
list_tif <- function(path) sort(list.files(path, pattern = "\\.tif$", full.names = TRUE,
                                           ignore.case = TRUE))
count_true <- function(x) terra::global(terra::ifel(x, 1, 0), "sum", na.rm = TRUE)[1, 1]

# 1. Recover the current environmental grid and verify predictor identity -----
current_files <- list_tif(current_dir)
current_positions <- c(7L, 8L, 10L, 14L, 16L)
stopifnot(length(current_files) >= max(current_positions))
current_selected <- current_files[current_positions]
get_bio_id <- function(path) {
  m <- regmatches(basename(path), regexec("_0?([1-9]|1[0-9])\\.tif$",
                                         basename(path), ignore.case = TRUE, perl = TRUE))[[1]]
  if (length(m) < 2L) return(NA_integer_)
  as.integer(m[2])
}
detected <- vapply(current_selected, get_bio_id, integer(1))
stopifnot(identical(unname(detected), bio_ids))
write.csv(data.frame(order = seq_along(bio_ids), original_position = current_positions,
                     expected_bio = bio_ids, detected_bio = detected,
                     filename = basename(current_selected)),
          file.path(output_dir, "10_current_predictor_audit.csv"), row.names = FALSE)

current_raw <- raster::stack(current_selected)
names(current_raw) <- bio_names
current_env <- crop_and_mask(current_raw)
current_r <- terra::rast(current_env)
valid_environment <- terra::app(!is.na(current_r), sum) == length(bio_ids)
reference_grid <- terra::rast("Results/future/current/current.tif")
stopifnot(terra::compareGeom(reference_grid, current_r, stopOnError = FALSE),
          count_true(valid_environment != !is.na(reference_grid)) == 0)
expected_cells <- count_true(valid_environment)
stopifnot(is.finite(expected_cells), expected_cells > 0)

# 2. Assess climate-layer consistency across candidate GCMs ----------------------
load_future <- function(gcm, ssp, period, ids) {
  folder <- file.path(future_dir, paste0("wc2.1_30s_bioc_", gcm, "_ssp", ssp, "_", period))
  files <- list_tif(folder)
  if (length(files) != 1L) stop("Expected one WorldClim multiband TIFF: ", folder)
  climate <- raster::stack(files)
  stopifnot(raster::nlayers(climate) == 19L)
  # Standard WorldClim CMIP6 band order: BIO1 ... BIO19.
  selected <- climate[[ids]]
  names(selected) <- paste0("BIO", ids)
  selected <- crop_and_mask(selected)
  stopifnot(terra::compareGeom(current_r, terra::rast(selected), stopOnError = FALSE))
  selected
}

qc_gcms <- c("BCC-CSM2-MR", "CNRM-ESM2-1", "MIROC6")
qc_ids <- c(1L, 4L, 5L, 6L, 7L, 15L, 16L, 18L)
current_bio7 <- terra::global(current_r[["BIO7"]], c("min", "max"), na.rm = TRUE)
qc_results <- lapply(qc_gcms, function(gcm) {
  x <- terra::rast(load_future(gcm, "245", "2041-2060", qc_ids))
  ranges <- terra::global(x, c("min", "max", "mean"), na.rm = TRUE)
  comparison <- data.frame(gcm = gcm, variable = names(x),
                           minimum = ranges$min, maximum = ranges$max, mean = ranges$mean)
  calculated <- x[["BIO5"]] - x[["BIO6"]]
  difference <- abs(x[["BIO7"]] - calculated)
  bio7_range <- terra::global(x[["BIO7"]], c("min", "max"), na.rm = TRUE)
  bio7_audit <- data.frame(
    gcm = gcm, current_bio7_min = current_bio7$min, current_bio7_max = current_bio7$max,
    future_bio7_min = bio7_range$min, future_bio7_max = bio7_range$max,
    max_abs_bio7_identity_error = terra::global(difference, "max", na.rm = TRUE)[1, 1],
    negative_bio7_cells = count_true(x[["BIO7"]] < 0),
    bio7_above_60_cells = count_true(x[["BIO7"]] > 60),
    retained_for_projection = gcm != "BCC-CSM2-MR"
  )
  list(comparison = comparison, bio7_audit = bio7_audit)
})
write.csv(do.call(rbind, lapply(qc_results, `[[`, "comparison")),
          file.path(output_dir, "10_gcm_comparison_ssp245_2041.csv"), row.names = FALSE)
bio7_audit <- do.call(rbind, lapply(qc_results, `[[`, "bio7_audit"))
write.csv(bio7_audit, file.path(output_dir, "10_bio7_consistency_audit.csv"), row.names = FALSE)
print(bio7_audit)
# BCC-CSM2-MR was excluded due to physically implausible BIO7 values. CNRM-ESM2-1 and MIROC6 were retained for future projections.

# 3. Define the MESS environmental reference sample -------------------------------
# Randomly sample 20,000 cells from the current calibration area using seed 2026.
set.seed(2026)
reference_values <- as.matrix(raster::sampleRandom(current_env, size = 20000, na.rm = TRUE))
colnames(reference_values) <- bio_names
stopifnot(nrow(reference_values) == 20000L, ncol(reference_values) == 5L,
          all(is.finite(reference_values)))

# Preserve sampled and full environmental ranges, used for the full-range
# novelty sensitivity analysis in script 11 (not a second MESS calculation).
full_ranges <- terra::global(terra::mask(current_r, valid_environment, maskvalues = 0),
                             c("min", "max"), na.rm = TRUE)
reference_range_audit <- data.frame(
  variable = bio_names, sample_min = apply(reference_values, 2, min),
  sample_max = apply(reference_values, 2, max),
  full_min = full_ranges$min, full_max = full_ranges$max, row.names = NULL
)
reference_range_audit$lower_difference <- reference_range_audit$sample_min - reference_range_audit$full_min
reference_range_audit$upper_difference <- reference_range_audit$full_max - reference_range_audit$sample_max

# Verify that sampled environmental ranges fall within the full calibration ranges.
range_tolerance <- 1e-6
stopifnot(all(is.finite(as.matrix(reference_range_audit[, -1]))),
          all(reference_range_audit$sample_min <= reference_range_audit$sample_max),
          all(reference_range_audit$full_min <= reference_range_audit$full_max),
          all(reference_range_audit$lower_difference >= -range_tolerance),
          all(reference_range_audit$upper_difference >= -range_tolerance))
saveRDS(reference_values, file.path(mess_dir, "10_mess_reference_sample.rds"))
write.csv(reference_values, file.path(mess_dir, "10_mess_reference_sample.csv"), row.names = FALSE)
write.csv(reference_range_audit, file.path(mess_dir, "10_mess_reference_range_audit.csv"), row.names = FALSE)

# 4. Run MESS for the 12 retained projections and summarize geographic novelty --
climate_combinations <- expand.grid(gcm = c("CNRM-ESM2-1", "MIROC6"),
                                     ssp = c("245", "370", "585"),
                                     period = c("2041-2060", "2081-2100"),
                                     stringsAsFactors = FALSE)
# Calculate MESS for all future projections using the same environmental reference sample.
run_projection <- function(i) {
  s <- climate_combinations[i, ]
  future_env <- load_future(s$gcm, s$ssp, s$period, bio_ids)
  future_r <- terra::rast(future_env)
  stopifnot(identical(names(future_env), colnames(reference_values)),
            count_true((terra::app(is.finite(future_r), sum) == 5) != valid_environment) == 0)
  stats <- terra::global(future_r, c("min", "max", "mean"), na.rm = TRUE)
  audit <- data.frame(gcm = s$gcm, ssp = s$ssp, period = s$period,
                      variable = bio_names, minimum = stats$min, maximum = stats$max,
                      mean = stats$mean, valid_cells = expected_cells, geometry_ok = TRUE)
  output_file <- file.path(mess_dir, paste0("mess_", s$gcm, "_ssp", s$ssp, "_",
                                            substr(s$period, 1, 4), ".tif"))
  dismo::mess(x = future_env, v = reference_values, full = FALSE,
              filename = output_file, overwrite = TRUE)
  x <- terra::rast(output_file)
  stopifnot(terra::nlyr(x) == 1L, terra::compareGeom(x, current_r, stopOnError = FALSE),
            count_true(is.finite(x) != valid_environment) == 0)
  valid <- valid_environment & is.finite(x)
  novel <- valid & x < 0
  n_valid <- count_true(valid)
  n_novel <- count_true(novel)
  cell_area <- terra::cellSize(x, unit = "km")
  valid_area <- terra::global(terra::ifel(valid, cell_area, 0), "sum", na.rm = TRUE)[1, 1]
  novel_area <- terra::global(terra::ifel(novel, cell_area, 0), "sum", na.rm = TRUE)[1, 1]
  # Novelty must be a subset of the valid environmental domain.
  stopifnot(n_valid == expected_cells, is.finite(n_novel),
            n_novel >= 0, n_novel <= n_valid,
            is.finite(valid_area), valid_area > 0,
            is.finite(novel_area), novel_area >= 0,
            novel_area <= valid_area + 1e-6)
  summary <- data.frame(gcm = s$gcm, ssp = s$ssp, period = s$period,
                        valid_cells = n_valid, novel_cells = n_novel,
                        percent_novel_cells = 100 * n_novel / n_valid,
                        valid_area_km2 = valid_area, novel_area_km2 = novel_area,
                        percent_novel_area = 100 * novel_area / valid_area,
                        minimum_mess = terra::global(terra::ifel(valid, x, NA), "min",
                                                     na.rm = TRUE)[1, 1])
  message("MESS: ", s$gcm, " SSP", s$ssp, " ", s$period)
  list(summary = summary, audit = audit)
}

results <- lapply(seq_len(nrow(climate_combinations)), run_projection)
mess_summary <- do.call(rbind, lapply(results, `[[`, "summary"))
climate_audit <- do.call(rbind, lapply(results, `[[`, "audit"))
stopifnot(nrow(mess_summary) == 12L, nrow(climate_audit) == 60L)
write.csv(mess_summary, file.path(mess_dir, "10_mess_all_projections.csv"), row.names = FALSE)
write.csv(climate_audit, file.path(audit_dir, "10_climate_input_audit_12_projections.csv"), row.names = FALSE)
write.csv(subset(climate_audit, variable %in% c("BIO4", "BIO7")),
          file.path(audit_dir, "10_temperature_input_audit.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(mess_dir, "10_R_session_info.txt"))
print(mess_summary)
# Script 05 verifies ensemble means; script 11 examines novelty overlap,
# full-range novelty sensitivity and agreement between the retained GCMs.
