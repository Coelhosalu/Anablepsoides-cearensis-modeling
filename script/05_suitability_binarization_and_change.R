# =============================================================================
# 05 | Climatic suitability, spatial transitions and persistence
# =============================================================================
# Convert continuous current and ensemble predictions into binary climatic
# suitability maps. Quantify loss, gain, stability, net change, and persistent
# suitability across SSPs and periods using geographic cell areas.
#
# INPUTS
#   Results/future/current/current.tif
#   Results/future/<SSP>/{2041,2081}_new.grd (+ .gri)
#   Results/future/<SSP>/<GCM-specific filename>.tif (12 rasters, QA)
#   All from script 03 (or the archived final published-model predictions).
#   Optional: Results/future/current/selected_model_p10.csv (script 03)
# OUTPUTS
#   Results/suitability_change/binary/binary_<model>.tif
#   Results/suitability_change/transitions/transition_<scenario>.tif
#   Results/suitability_change/persistence/{suitability_count,persistent}_*.tif
#   Results/suitability_change/tables/climatic_transition_areas_km2.csv
#   Results/suitability_change/tables/persistent_suitability_area_km2.csv
#   Results/suitability_change/tables/ensemble_mean_audit.csv
# =============================================================================

library(terra)

# 1. Parameters and continuous prediction files ------------------------------
# Exact P10 of the selected species-specific MaxEnt model (cloglog).
# A cell is suitable if, and only if, score > P10. Equality is unsuitable.
p10_threshold <- 0.73452246189117432
scenarios <- c("ssp245", "ssp370", "ssp585")
periods <- c("2041", "2081")
scenario_ids <- unlist(lapply(scenarios, function(ssp) paste(ssp, periods, sep = "_")),
                       use.names = FALSE)
future_files <- setNames(
  unlist(lapply(scenarios, function(ssp) {
    file.path("Results/future", ssp, paste0(periods, "_new.grd"))
  }), use.names = FALSE), scenario_ids)
input_files <- c(current = "Results/future/current/current.tif", future_files)

threshold_file <- "Results/future/current/selected_model_p10.csv"
if (file.exists(threshold_file)) {
  p10_record <- read.csv(threshold_file, colClasses = "character")
  stopifnot(nrow(p10_record) == 1L,
            identical(as.numeric(p10_record$threshold), p10_threshold))
}

# 2. Validate the input grids and continuous scores --------------------------
missing <- input_files[!file.exists(input_files)]
if (length(missing)) stop("Missing suitability rasters: ", paste(missing, collapse = ", "))
suitability <- lapply(input_files, terra::rast)
current_raster <- suitability[["current"]]
stopifnot(all(vapply(suitability, terra::nlyr, numeric(1)) == 1L))

global_value <- function(x, fun) terra::global(x, fun, na.rm = TRUE)[1, 1]
same_geometry <- function(x, y) {
  terra::compareGeom(x, y, crs = TRUE, ext = TRUE, rowcol = TRUE,
                     res = TRUE, stopOnError = FALSE)
}
mask_difference <- function(x, y) global_value(is.na(x) != is.na(y), "sum")

for (id in names(suitability)) {
  x <- suitability[[id]]
  stopifnot(same_geometry(current_raster, x),
            mask_difference(current_raster, x) == 0)
  limits <- c(global_value(x, "min"), global_value(x, "max"))
  stopifnot(all(is.finite(limits)), limits[1] >= 0, limits[2] <= 1)
}

# Each ensemble equals the mean of the two retained GCMs. This is
# a reproducibility check, not an additional ecological analysis.
# Define input paths for individual GCM predictions.
gcm_path <- function(ssp, gcm, year) {
  suffix <- if (ssp == "ssp245") "" else ".raw"
  if (ssp == "ssp370" && gcm == "cnrm" && year == "2081") suffix <- ".raw.raw"
  file.path("Results/future", ssp, paste0(ssp, ".", gcm, ".", year, suffix, ".tif"))
}

ensemble_audit <- do.call(rbind, lapply(scenario_ids, function(id) {
  parts <- strsplit(id, "_", fixed = TRUE)[[1]]
  files <- vapply(c("cnrm", "miroc6"), function(gcm) {
    gcm_path(parts[1], gcm, parts[2])
  }, character(1))
  stopifnot(all(file.exists(files)))
  gcms <- terra::rast(files)
  original <- suitability[[id]]
  stopifnot(terra::nlyr(gcms) == 2L, same_geometry(original, gcms))
  recalculated <- terra::app(gcms, mean, na.rm = FALSE)
  difference <- abs(original - recalculated)
  data.frame(model = id,
             mean_difference = global_value(difference, "mean"),
             max_difference = global_value(difference, "max"),
             mask_differences = mask_difference(original, recalculated))
}))
ensemble_audit$validated <- is.finite(ensemble_audit$max_difference) &
  ensemble_audit$max_difference < 1e-6 & ensemble_audit$mask_differences == 0
stopifnot(all(ensemble_audit$validated))

# 3. Binary climatic suitability and transitions -----------------------------
# Binary classes: 0 = unsuitable; 1 = suitable; NA = outside valid domain.
binary_maps <- lapply(suitability, function(x) terra::ifel(x > p10_threshold, 1, 0))
current_binary <- binary_maps[["current"]]
suitable_cells <- vapply(binary_maps, global_value, numeric(1), fun = "sum")
valid_cells <- global_value(!is.na(current_binary), "sum")

# Validate the computed domain and class counts without assuming specific areas.
# A positive current suitable area is required by the percentage calculations.
stopifnot(is.finite(valid_cells), valid_cells > 0,
          all(is.finite(suitable_cells)), all(suitable_cells >= 0),
          all(suitable_cells <= valid_cells), suitable_cells[["current"]] > 0)

# Transition classes (2 * present + future):
# 0 = unsuitable in both periods; 1 = gain; 2 = loss; 3 = stability.
# Climatic stability is also the retained area under no dispersal.
transition_maps <- lapply(binary_maps[scenario_ids],
                          function(x) 2 * current_binary + x)

# Verify that transition counts reconstruct the current and future masks.
for (id in scenario_ids) {
  x <- transition_maps[[id]]
  gain <- global_value(x == 1, "sum")
  loss <- global_value(x == 2, "sum")
  stable <- global_value(x == 3, "sum")
  stopifnot(loss + stable == suitable_cells[["current"]],
            gain + stable == suitable_cells[[id]])
}

# 4. Persistent climatic suitability -----------------------------------------
# A cell persists within a period if suitable at present and under all THREE
# SSPs in that period (4 conditions); overall persistence requires suitability
# in the current projection and all SIX future ensembles (7 conditions).
count_maps <- list(
  period_2041 = Reduce(`+`, binary_maps[c("current", paste0(scenarios, "_2041"))]),
  period_2081 = Reduce(`+`, binary_maps[c("current", paste0(scenarios, "_2081"))]),
  all_scenarios = Reduce(`+`, binary_maps)
)
persistent_maps <- list(
  period_2041 = terra::ifel(count_maps$period_2041 == 4, 1, 0),
  period_2081 = terra::ifel(count_maps$period_2081 == 4, 1, 0),
  all_scenarios = terra::ifel(count_maps$all_scenarios == 7, 1, 0)
)
persistent_cells <- vapply(persistent_maps, global_value, numeric(1), fun = "sum")
stopifnot(persistent_cells[["all_scenarios"]] <= persistent_cells[["period_2041"]],
          persistent_cells[["all_scenarios"]] <= persistent_cells[["period_2081"]],
          all(persistent_cells <= suitable_cells[["current"]]))

# 5. Calculate geographic areas (km2) ----------------------------------------
# Calculate geographic areas by raster class, accounting for spatial variation in cell area.
area_by_class <- function(x, class_value) {
  area_table <- as.data.frame(terra::expanse(x, unit = "km", byValue = TRUE))
  sum(area_table$area[area_table$value == class_value], na.rm = TRUE)
}
current_area_km2 <- area_by_class(current_binary, 1)
area_tolerance_km2 <- 0.01
stopifnot(is.finite(current_area_km2), current_area_km2 > 0)

persistence_area_summary <- data.frame(
  comparison = names(persistent_maps),
  area_km2 = vapply(persistent_maps, area_by_class, numeric(1), class_value = 1)
)
persistence_area_summary$percent_of_current <-
  100 * persistence_area_summary$area_km2 / current_area_km2

# Transition areas. All percentages use the present suitable area as reference.
transition_area_summary <- do.call(rbind, lapply(scenario_ids, function(id) {
  x <- transition_maps[[id]]
  a <- vapply(0:3, function(k) area_by_class(x, k), numeric(1))
  data.frame(model = id,
             unsuitable_both_km2 = a[1], gain_km2 = a[2],
             loss_km2 = a[3], stable_km2 = a[4],
             current_suitable_km2 = a[3] + a[4],
             future_suitable_km2 = a[2] + a[4],
             changed_area_km2 = a[2] + a[3],
             net_change_km2 = a[2] - a[3])
}))
for (type in c("gain", "loss", "stable")) {
  transition_area_summary[[paste0(type, "_percent")]] <-
    100 * transition_area_summary[[paste0(type, "_km2")]] / current_area_km2
}
transition_area_summary$changed_percent <-
  100 * transition_area_summary$changed_area_km2 / current_area_km2
transition_area_summary$net_balance_percent <-
  100 * transition_area_summary$net_change_km2 / current_area_km2

# Validate area identities against the binary masks calculated in this run.
future_area_km2 <- vapply(binary_maps[scenario_ids], area_by_class,
                           numeric(1), class_value = 1)
stopifnot(all(abs(transition_area_summary$current_suitable_km2 -
                    current_area_km2) < area_tolerance_km2),
          all(abs(transition_area_summary$future_suitable_km2 -
                    future_area_km2) < area_tolerance_km2),
          all(abs(transition_area_summary$net_change_km2 -
                    (future_area_km2 - current_area_km2)) < area_tolerance_km2),
          all(is.finite(persistence_area_summary$area_km2)),
          all(persistence_area_summary$area_km2 >= 0),
          all(persistence_area_summary$area_km2 <= current_area_km2 + area_tolerance_km2))

# 6. Export the validated outputs --------------------------------------------
# Export spatial layers and area summaries for subsequent analyses.
output_root <- "Results/suitability_change"
binary_dir <- file.path(output_root, "binary")
transition_dir <- file.path(output_root, "transitions")
persistence_dir <- file.path(output_root, "persistence")
area_dir <- file.path(output_root, "tables")
for (d in c(binary_dir, transition_dir, persistence_dir, area_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
write_maps <- function(maps, folder, prefix) {
  for (id in names(maps)) {
    terra::writeRaster(maps[[id]], file.path(folder, paste0(prefix, id, ".tif")),
                       overwrite = TRUE, datatype = "INT1U")
  }
}
write_maps(binary_maps, binary_dir, "binary_")
write_maps(transition_maps, transition_dir, "transition_")
write_maps(count_maps, persistence_dir, "suitability_count_")
write_maps(persistent_maps, persistence_dir, "persistent_")

write.csv(transition_area_summary, file.path(area_dir, "climatic_transition_areas_km2.csv"),
          row.names = FALSE)
write.csv(persistence_area_summary, file.path(area_dir, "persistent_suitability_area_km2.csv"),
          row.names = FALSE)
write.csv(ensemble_audit, file.path(area_dir, "ensemble_mean_audit.csv"), row.names = FALSE)
message("Current suitable area (km2): ", current_area_km2)
print(transition_area_summary)
print(persistence_area_summary)
