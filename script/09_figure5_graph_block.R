# =============================================================================
# 09 | Figure 5: spatial layers and integrated area graph
# =============================================================================
# Export the climatic loss/gain/stability categories, persistent climate
# suitability and additional potential SLR exposure as separate GIS layers
# for Figure 5. Reproduce the stacked-bar panel on the common valid
# terrestrial DEM domain, with all percentages relative to present suitability.
#
# INPUTS
#   Results/future/current/current.tif
#   Results/suitability_change/binary/binary_*.tif (script 05)
#   Results/suitability_change/tables/climatic_transition_areas_km2.csv (05)
#   data/elevation/DeltaDTM_v1.1/selected_tiles_suitable.csv (06)
#   Results/suitability_change/slr/exposure/regional/elevation_classes_*.tif (07)
#   Results/suitability_change/slr/integrated/
#     slr_additional_<scenario>_<tile>.tif, integrated_all_scenarios_summary.csv (08)
# OUTPUTS (Results/suitability_change/figure5_shp/)
#   current.shp, persistent_stability.shp
#   <scenario>/{climatic_loss,climatic_gain,climatic_stability,slr_loss}.shp
#   09_current_polygonization_audit.csv, 09_polygonization_area_audit.csv
#   figure5_updated_plot_data.csv, figure5_area_percentages_updated.tif
# =============================================================================

library(terra)
library(sf)
library(ggplot2)
library(tidyr)

binary_dir <- "Results/suitability_change/binary"
integrated_dir <- "Results/suitability_change/slr/integrated"
class_dir <- "Results/suitability_change/slr/exposure/regional"
figure_dir <- "Results/suitability_change/figure5_shp"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
scenario_ids <- c("ssp245_2041", "ssp245_2081", "ssp370_2041", "ssp370_2081",
                  "ssp585_2041", "ssp585_2081")
p10_threshold <- 0.73452246189117432
area_tolerance_km2 <- 0.01
current <- terra::rast(file.path(binary_dir, "binary_current.tif"))
future_stack <- terra::rast(file.path(binary_dir, paste0("binary_", scenario_ids, ".tif")))
names(future_stack) <- scenario_ids
stopifnot(terra::nlyr(current) == 1L, terra::nlyr(future_stack) == 6L,
          terra::compareGeom(current, future_stack, stopOnError = FALSE))
selected_table <- read.csv("data/elevation/DeltaDTM_v1.1/selected_tiles_suitable.csv",
                           stringsAsFactors = FALSE)
stopifnot(nrow(selected_table) > 0L, !anyDuplicated(selected_table$tile))

# 1. Raster-to-vector helpers (including genuine zero-feature layers) ---------
as_category <- function(condition) terra::ifel(condition, 1, NA)
mask_cells <- function(x) {
  f <- terra::freq(x)
  if (is.null(f) || nrow(f) == 0L) return(0)
  sum(f$count[f$value == 1], na.rm = TRUE)
}
mask_area <- function(x) {
  if (mask_cells(x) == 0) return(0)
  a <- as.data.frame(terra::expanse(x, unit = "km", byValue = TRUE))
  sum(a$area[a$value == 1], na.rm = TRUE)
}
mask_to_polygons <- function(x) {
  if (mask_cells(x) == 0) return(NULL)
  v <- terra::as.polygons(terra::trim(x), aggregate = TRUE, values = TRUE,
                          round = FALSE, na.rm = TRUE)
  stopifnot(nrow(v) > 0L)
  names(v)[1] <- "VALUE"
  v
}
save_shape <- function(v, path, scenario, category, crs_wkt) {
  if (is.null(v)) {
    # Export an empty shapefile when the category contains no spatial features.
    empty <- sf::st_sf(VALUE = integer(0), SCENARIO = character(0),
                       CATEGORY = character(0),
                       geometry = sf::st_sfc(sf::st_polygon(), crs = sf::st_crs(crs_wkt))[0])
    sf::st_write(empty, path, driver = "ESRI Shapefile", layer_options = "SHPT=POLYGON",
                 append = FALSE, delete_layer = file.exists(path), quiet = TRUE)
    stopifnot(file.exists(path), nrow(sf::st_read(path, quiet = TRUE)) == 0L)
    return(0)
  }
  v$SCENARIO <- scenario
  v$CATEGORY <- category
  terra::writeVector(v, path, filetype = "ESRI Shapefile", overwrite = TRUE)
  saved <- terra::vect(path)
  stopifnot(nrow(saved) > 0L)
  sum(terra::expanse(saved, unit = "km"), na.rm = TRUE)
}
audit_row <- function(scenario, category, raster_area, polygon_area) {
  difference <- if (raster_area > 0) 100 * abs(polygon_area - raster_area) / raster_area else NA_real_
  if (!is.na(difference) && difference > 1) {
    warning("Raster/polygon area differs by >1%: ", scenario, " / ", category)
  }
  data.frame(scenario = scenario, category = category, raster_km2 = raster_area,
             polygon_km2 = polygon_area, area_difference_percent = difference)
}
export_mask <- function(x, path, scenario, category) {
  a <- mask_area(x)
  v <- mask_to_polygons(x)
  stopifnot(is.null(v) == (mask_cells(x) == 0))
  b <- save_shape(v, path, scenario, category, terra::crs(x))
  audit_row(scenario, category, a, b)
}

# 2. Current suitability, climate transitions and persistence -----------------
# Verify the exact strict P10 and the climate-only area denominator from 05.
continuous <- terra::rast("Results/future/current/current.tif")
stopifnot(terra::compareGeom(current, continuous, stopOnError = FALSE))
cur <- as.numeric(terra::values(current, mat = FALSE))
score <- as.numeric(terra::values(continuous, mat = FALSE))
valid <- is.finite(score)
stopifnot(identical(is.finite(cur), valid),
          all(cur[valid] == as.integer(score[valid] > p10_threshold)))
current_mask <- as_category(current == 1)
source_tab <- read.csv("Results/suitability_change/tables/climatic_transition_areas_km2.csv")
stopifnot(nrow(source_tab) == 6L, setequal(source_tab$model, scenario_ids),
          mask_cells(current_mask) > 0,
          all(abs(source_tab$current_suitable_km2 - mask_area(current_mask)) <= area_tolerance_km2))
current_audit <- export_mask(current_mask, file.path(figure_dir, "current.shp"),
                             "current", "current_suitability")
stopifnot(current_audit$area_difference_percent <= 1)
write.csv(cbind(current_audit, suitable_cells = mask_cells(current_mask),
                p10_threshold = sprintf("%.17g", p10_threshold)),
          file.path(figure_dir, "09_current_polygonization_audit.csv"), row.names = FALSE)
area_audit <- list(current_audit)

for (scenario in scenario_ids) {
  scenario_dir <- file.path(figure_dir, scenario)
  dir.create(scenario_dir, recursive = TRUE, showWarnings = FALSE)
  future <- future_stack[[scenario]]
  categories <- list(climatic_loss = as_category(current == 1 & future == 0),
                     climatic_gain = as_category(current == 0 & future == 1),
                     climatic_stability = as_category(current == 1 & future == 1))
  for (category in names(categories)) {
    area_audit[[length(area_audit) + 1L]] <- export_mask(
      categories[[category]], file.path(scenario_dir, paste0(category, ".shp")),
      scenario, category)
  }
}
persistent_mask <- as_category(terra::app(c(current, future_stack), min, na.rm = FALSE) == 1)
area_audit[[length(area_audit) + 1L]] <- export_mask(
  persistent_mask, file.path(figure_dir, "persistent_stability.shp"),
  "all_scenarios", "persistence")

# 3. Export additional SLR polygons, retaining original DEM resolution --------
for (scenario in scenario_ids) {
  component_shapes <- list()
  source_area <- 0
  for (tile in selected_table$tile) {
    file <- file.path(integrated_dir, paste0("slr_additional_", scenario, "_", tile, ".tif"))
    stopifnot(file.exists(file))
    x <- terra::rast(file)
    f <- terra::freq(x)
    if (!is.null(f) && nrow(f)) stopifnot(all(f$value == 1))
    if (mask_cells(x) == 0) next
    source_area <- source_area + mask_area(x)
    component_shapes[[length(component_shapes) + 1L]] <- mask_to_polygons(x)
  }
  polygons <- if (length(component_shapes)) do.call(rbind, component_shapes) else NULL
  destination <- file.path(figure_dir, scenario, "slr_loss.shp")
  polygon_area <- save_shape(polygons, destination, scenario, "slr_loss", terra::crs(x))
  area_audit[[length(area_audit) + 1L]] <- audit_row(scenario, "slr_loss", source_area, polygon_area)
}
audit_table <- do.call(rbind, area_audit)
write.csv(audit_table, file.path(figure_dir, "09_polygonization_area_audit.csv"), row.names = FALSE)

# 4. Use the script 08 terrestrial domain for the stacked-bar panel ----------
summary_08 <- read.csv(file.path(integrated_dir, "integrated_all_scenarios_summary.csv"))
stopifnot(nrow(summary_08) == 6L, setequal(summary_08$model, scenario_ids))
summary_08 <- summary_08[match(scenario_ids, summary_08$model), , drop = FALSE]
slr_audit <- audit_table[audit_table$category == "slr_loss", ]
stopifnot(all(abs(slr_audit$raster_km2[match(scenario_ids, slr_audit$scenario)] -
                    summary_08$slr_additional_km2) < 0.05))

gain_area <- setNames(numeric(length(scenario_ids)), scenario_ids)
check_current_area <- 0
for (tile in selected_table$tile) {
  classes <- terra::rast(file.path(class_dir, paste0("elevation_classes_", tile, ".tif")))
  valid_land <- classes >= 0 & classes <= 5
  cur_tile <- terra::resample(current, classes, method = "near")
  check_current_area <- check_current_area + mask_area(as_category(valid_land & cur_tile == 1))
  for (scenario in scenario_ids) {
    future_tile <- terra::resample(future_stack[[scenario]], classes, method = "near")
    gain_area[scenario] <- gain_area[scenario] +
      mask_area(as_category(valid_land & cur_tile == 0 & future_tile == 1))
  }
}
denominator <- summary_08$current_evaluated_km2
stopifnot(all(is.finite(denominator)), all(denominator > 0),
          diff(range(denominator)) < 0.05,
          abs(check_current_area - denominator[1]) < 0.10,
          all(is.finite(gain_area)), all(gain_area >= 0))

# Three exclusive partitions of the current area (climate loss, additional
# SLR exposure, stable after SLR); gains are stacked above 100%.
plot_areas <- data.frame(
  model = scenario_ids,
  SSP = sub("^ssp(245|370|585)_.*$", "\\1", scenario_ids),
  Periodo = ifelse(grepl("_2041$", scenario_ids), "2041-2060", "2081-2100"),
  current_evaluated_km2 = denominator,
  stable_km2 = summary_08$stable_remaining_km2,
  slr_loss_km2 = summary_08$slr_additional_km2,
  climatic_loss_km2 = denominator - summary_08$stable_km2,
  gain_km2 = as.numeric(gain_area)
)
plot_areas$perc_stable <- 100 * plot_areas$stable_km2 / denominator
plot_areas$perc_slr_only <- 100 * plot_areas$slr_loss_km2 / denominator
plot_areas$perc_clim_only <- 100 * plot_areas$climatic_loss_km2 / denominator
plot_areas$perc_gain <- 100 * plot_areas$gain_km2 / denominator
stopifnot(all(as.matrix(plot_areas[, c("stable_km2", "slr_loss_km2", "climatic_loss_km2",
                                    "gain_km2")]) >= 0),
          all(abs(plot_areas$perc_stable + plot_areas$perc_slr_only +
                    plot_areas$perc_clim_only - 100) < 0.02))
write.csv(plot_areas, file.path(figure_dir, "figure5_updated_plot_data.csv"), row.names = FALSE)

# 5. Produce stacked bar plots of projected area changes ----------------
graph_df <- data.frame(
  SSP = factor(plot_areas$SSP, levels = c("245", "370", "585")),
  Periodo = factor(plot_areas$Periodo, levels = c("2041-2060", "2081-2100")),
  Stable = plot_areas$perc_stable, `SLR loss` = plot_areas$perc_slr_only,
  `Climatic loss` = plot_areas$perc_clim_only, Gain = plot_areas$perc_gain,
  check.names = FALSE
)
long_df <- tidyr::pivot_longer(graph_df, cols = c("Stable", "SLR loss", "Climatic loss", "Gain"),
                              names_to = "component", values_to = "percent")
long_df$component <- factor(long_df$component, levels = c("Gain", "Climatic loss", "SLR loss", "Stable"))
colors <- c("Gain" = "#ee810c", "Climatic loss" = "#10ddda",
            "SLR loss" = "#ff0c0c", "Stable" = "#d5d5d5")
graph <- ggplot2::ggplot(long_df, ggplot2::aes(x = Periodo, y = percent, fill = component)) +
  ggplot2::geom_col(position = "stack", width = 0.6) +
  ggplot2::facet_wrap(~ SSP, nrow = 1) +
  ggplot2::scale_fill_manual(values = colors, breaks = names(colors)) +
  ggplot2::labs(x = "Período", y = "Área (%)", fill = "Componente") +
  ggplot2::theme_minimal(base_size = 12)
ggplot2::ggsave(file.path(figure_dir, "figure5_area_percentages_updated.tif"),
                plot = graph, width = 7, height = 4, units = "in", dpi = 300,
                device = "tiff", compression = "lzw", bg = "white")
print(plot_areas)
