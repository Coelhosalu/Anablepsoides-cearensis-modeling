# =============================================================================
# 08 | Integrated climate change and sea-level rise exposure
# =============================================================================
# Quantify additional SLR exposure only within climatically stable areas,
# avoiding double counting with climate-driven losses. Use the common domain
# of valid terrestrial DEM and climatic predictions at the original DEM grid.
#
# INPUTS
#   Results/suitability_change/binary/binary_*.tif (script 05)
#   data/elevation/DeltaDTM_v1.1/selected_tiles_suitable.csv (script 06)
#   Results/suitability_change/slr/exposure/regional/
#     elevation_classes_<tile>.tif (script 07)
#   Results/suitability_change/slr/exposure/slr_scenarios/
#     slr_<scenario>_<tile>.tif (script 07)
# OUTPUTS
#   Results/suitability_change/slr/integrated/
#     slr_additional_<scenario>_<tile>.tif, slr_additional_<scenario>.vrt
#     integration_<scenario>_by_tile.csv, integration_<scenario>_total.csv
#     integrated_all_scenarios_summary.csv
# =============================================================================

library(terra)

binary_dir <- "Results/suitability_change/binary"
slr_dir <- "Results/suitability_change/slr/exposure/slr_scenarios"
regional_dir <- "Results/suitability_change/slr/exposure/regional"
integrated_dir <- "Results/suitability_change/slr/integrated"
index_file <- "data/elevation/DeltaDTM_v1.1/selected_tiles_suitable.csv"
dir.create(integrated_dir, recursive = TRUE, showWarnings = FALSE)
scenario_ids <- c("ssp245_2041", "ssp245_2081", "ssp370_2041", "ssp370_2081",
                  "ssp585_2041", "ssp585_2081")
area_columns <- c("current_evaluated_km2", "stable_km2", "slr_additional_km2",
                  "stable_remaining_km2", "missing_dem_current_km2")
area_tol <- 0.01
selected_table <- read.csv(index_file, stringsAsFactors = FALSE)
stopifnot(nrow(selected_table) > 0L, !anyDuplicated(selected_table$tile))
current <- terra::rast(file.path(binary_dir, "binary_current.tif"))
stopifnot(terra::nlyr(current) == 1L)

# 1. Geographic area of TRUE cells; FALSE and NA do not contribute ------------
# An empty valid category contributes zero, not NA.
area_true_km2 <- function(x) {
  mask <- terra::ifel(x, 1, NA)
  f <- terra::freq(mask)
  if (is.null(f) || nrow(f) == 0L) return(0)
  a <- as.data.frame(terra::expanse(mask, unit = "km", byValue = TRUE))
  if (nrow(a) == 0L) return(0)
  sum(a$area[a$value == 1], na.rm = TRUE)
}

# 2. Integrate a single SSP/period and DEM tile --------------------------------
process_integrated_tile <- function(tile, scenario, future) {
  slr_file <- file.path(slr_dir, paste0("slr_", scenario, "_", tile, ".tif"))
  class_file <- file.path(regional_dir, paste0("elevation_classes_", tile, ".tif"))
  stopifnot(file.exists(slr_file), file.exists(class_file))
  slr <- terra::rast(slr_file)
  classes <- terra::rast(class_file)
  stopifnot(terra::nlyr(slr) == 1L, terra::nlyr(classes) == 1L,
            terra::compareGeom(slr, classes, stopOnError = FALSE),
            terra::same.crs(slr, current),
            all(abs(terra::res(slr) - 1 / 3600) < 1e-7))

  # Nearest-neighbor transfer preserves 0/1 climate classes; it does not
  # improve the ecological resolution of the original ~30 arcsec model.
  current_hr <- terra::resample(current, slr, method = "near")
  future_hr <- terra::resample(future, slr, method = "near")

  # SLR = 0 or 1 only on valid terrestrial elevation; ocean/NoData are NA.
  evaluated <- !is.na(current_hr) & !is.na(future_hr) & !is.na(slr)
  stable <- evaluated & current_hr == 1 & future_hr == 1
  additional_slr <- stable & slr == 1
  stable_remaining <- stable & slr == 0
  missing_current <- current_hr == 1 & classes == 6

  result <- data.frame(
    model = scenario, tile = tile,
    current_evaluated_km2 = area_true_km2(evaluated & current_hr == 1),
    stable_km2 = area_true_km2(stable),
    slr_additional_km2 = area_true_km2(additional_slr),
    stable_remaining_km2 = area_true_km2(stable_remaining),
    missing_dem_current_km2 = area_true_km2(missing_current)
  )
  stopifnot(abs(result$stable_km2 - result$slr_additional_km2 -
                  result$stable_remaining_km2) < area_tol)
  # Export 1/NA exposure only, as used in the Figure 5 QGIS layers.
  output_file <- file.path(integrated_dir, paste0("slr_additional_", scenario, "_", tile, ".tif"))
  terra::writeRaster(terra::ifel(additional_slr, 1, NA), output_file,
                     overwrite = TRUE, datatype = "INT1U",
                     gdal = c("COMPRESS=LZW", "TILED=YES"))
  result
}

# 3. Process all six scenarios once and aggregate their original-resolution areas
scenario_totals <- lapply(scenario_ids, function(scenario) {
  message("Integrating ", scenario)
  future <- terra::rast(file.path(binary_dir, paste0("binary_", scenario, ".tif")))
  stopifnot(terra::compareGeom(current, future, stopOnError = FALSE),
            terra::global(is.na(current) != is.na(future), "sum", na.rm = TRUE)[1, 1] == 0)
  tiles <- do.call(rbind, lapply(selected_table$tile, process_integrated_tile,
                               scenario = scenario, future = future))
  stopifnot(nrow(tiles) == nrow(selected_table), !anyDuplicated(tiles$tile))
  total <- data.frame(model = scenario)
  for (column in area_columns) total[[column]] <- sum(tiles[[column]])
  stopifnot(abs(total$stable_km2 - total$slr_additional_km2 -
                  total$stable_remaining_km2) < area_tol)
  write.csv(tiles, file.path(integrated_dir, paste0("integration_", scenario, "_by_tile.csv")),
            row.names = FALSE)
  write.csv(total, file.path(integrated_dir, paste0("integration_", scenario, "_total.csv")),
            row.names = FALSE)

  # All tiles, including zero-exposure tiles, are represented in the VRT.
  files <- file.path(integrated_dir, paste0("slr_additional_", scenario, "_", selected_table$tile, ".tif"))
  stopifnot(all(file.exists(files)))
  terra::vrt(normalizePath(files, winslash = "/", mustWork = TRUE),
             filename = file.path(integrated_dir, paste0("slr_additional_", scenario, ".vrt")),
             overwrite = TRUE)
  total
})

# 4. Validate the computed common-area denominator and area partitions -------
integrated_summary <- do.call(rbind, scenario_totals)
row.names(integrated_summary) <- NULL
stopifnot(all(is.finite(as.matrix(integrated_summary[, area_columns]))),
          all(as.matrix(integrated_summary[, area_columns]) >= 0),
          all(integrated_summary$current_evaluated_km2 > 0),
          diff(range(integrated_summary$current_evaluated_km2)) < 0.05,
          diff(range(integrated_summary$missing_dem_current_km2)) < 0.05,
          all(integrated_summary$stable_km2 <=
                integrated_summary$current_evaluated_km2 + area_tol),
          all(integrated_summary$slr_additional_km2 <=
                integrated_summary$stable_km2 + area_tol),
          all(abs(integrated_summary$stable_km2 -
                    integrated_summary$slr_additional_km2 -
                    integrated_summary$stable_remaining_km2) < area_tol))
write.csv(integrated_summary, file.path(integrated_dir, "integrated_all_scenarios_summary.csv"),
          row.names = FALSE)
print(integrated_summary)
