# =============================================================================
# 14 | Spatial visualization of future environmental novelty (MESS)
# =============================================================================
# Visualize all 12 future MESS surfaces (two GCMs, three SSPs, two periods)
# using a common continuous colour scale split at zero. Negative values
# indicate predictors outside the sampled present environmental ranges.
# Annotate each panel with the geographic-area-weighted novelty percentage.
#
# INPUTS
#   Results/climate_extrapolation/mess/mess_<GCM>_ssp<SSP>_<year>.tif
#   Results/climate_extrapolation/mess/10_mess_all_projections.csv (script 10)
#   data/shapefiles/mapi_nemo.shp (optional geographic outline)
# OUTPUTS (Results/mess_visualization/)
#   14_mess_future_projections.pdf and .tiff (600 dpi)
#   14_mess_map_audit.csv, 14_mess_color_scale.csv
# =============================================================================

# ---------------------------------------------------------------------
# 1. Configuration
# ---------------------------------------------------------------------

if (!requireNamespace("terra", quietly = TRUE)) {
  stop("Install terra first: install.packages('terra')")
}

mess_dir <- file.path("Results", "climate_extrapolation", "mess")
output_dir <- file.path("Results", "mess_visualization")

summary_file <- file.path(mess_dir, "10_mess_all_projections.csv")

# Calibration-area outline, used for geographic context if available.
mask_file <- file.path("data", "shapefiles", "mapi_nemo.shp")
show_calibration_outline <- TRUE

# Optional state boundaries for geographic context (NULL omits this layer).
state_file <- NULL

fig_width_in <- 15
fig_height_in <- 10.5
fig_dpi <- 600
raster_stem <- "14_mess_future_projections"

gcms <- c("CNRM-ESM2-1", "MIROC6")
ssps <- c("245", "370", "585")
periods <- c("2041-2060", "2081-2100")
ssp_labels <- c("245" = "SSP2-4.5", "370" = "SSP3-7.0", "585" = "SSP5-8.5")

if (!dir.exists(mess_dir)) {
  stop("MESS directory not found: ", mess_dir,
       "\nRun this script from the R project root.")
}
if (!file.exists(summary_file)) {
  stop("Missing Script 10 summary: ", summary_file)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------
# 2. Build the exact input inventory (row-major panel order)
# ---------------------------------------------------------------------

inventory <- do.call(rbind, lapply(ssps, function(ssp) {
  do.call(rbind, lapply(gcms, function(gcm) {
    data.frame(gcm = gcm, ssp = ssp, period = periods,
               stringsAsFactors = FALSE)
  }))
}))
rownames(inventory) <- NULL
inventory$id <- paste(inventory$gcm, inventory$ssp, inventory$period, sep = "_")
inventory$file <- file.path(
  mess_dir,
  paste0("mess_", inventory$gcm, "_ssp", inventory$ssp,
         "_", substr(inventory$period, 1, 4), ".tif")
)

if (!all(file.exists(inventory$file))) {
  stop("Missing MESS GeoTIFFs:\n",
       paste(inventory$file[!file.exists(inventory$file)], collapse = "\n"))
}
stopifnot(nrow(inventory) == 12L, !anyDuplicated(inventory$id),
          !anyDuplicated(inventory$file))

# Match Script 10 summary by keys, never by row order.
ref_summary <- read.csv(summary_file, stringsAsFactors = FALSE)
required <- c("gcm", "ssp", "period", "valid_cells", "novel_cells",
              "valid_area_km2", "novel_area_km2", "percent_novel_area",
              "minimum_mess")

if (!all(required %in% names(ref_summary))) {
  stop("The Script 10 summary is missing required columns.")
}
ref_summary$id <- paste(ref_summary$gcm, ref_summary$ssp,
                        ref_summary$period, sep = "_")
if (nrow(ref_summary) != 12L || anyDuplicated(ref_summary$id) ||
    !setequal(ref_summary$id, inventory$id)) {
  stop("Script 10 summary must contain exactly the twelve retained-GCM projections.")
}
row_match <- match(inventory$id, ref_summary$id)
ref_summary <- ref_summary[row_match, , drop = FALSE]
stopifnot(identical(inventory$id, ref_summary$id))

# ---------------------------------------------------------------------
# 3. Audit geometry, valid domain, MESS values and geographic area
# ---------------------------------------------------------------------

raster_list <- lapply(inventory$file, terra::rast)
if (any(vapply(raster_list, terra::nlyr, numeric(1)) != 1L)) {
  stop("All twelve MESS inputs must be single-layer GeoTIFFs.")
}
r0 <- raster_list[[1]]
if (is.na(terra::crs(r0)) || !nzchar(terra::crs(r0))) {
  stop("Missing coordinate reference system in the MESS rasters.")
}

# Work from the finite environmental domain of the first MESS raster.
valid0 <- is.finite(r0)
cell_area <- terra::cellSize(r0, unit = "km")
sum_raster <- function(x) {
  as.numeric(terra::global(x, "sum", na.rm = TRUE)[1, 1])
}

valid_cells <- sum_raster(terra::ifel(valid0, 1, 0))
valid_area <- sum_raster(terra::ifel(valid0, cell_area, 0))
if (!is.finite(valid_area) || valid_area <= 0 || valid_cells <= 0) {
  stop("The reference raster has no valid environmental cells.")
}

audit <- inventory
audit$valid_cells <- NA_real_
audit$novel_cells <- NA_real_
audit$valid_area_km2 <- NA_real_
audit$novel_area_km2 <- NA_real_
audit$percent_novel_area <- NA_real_
audit$minimum_mess <- NA_real_
audit$maximum_mess <- NA_real_
audit$mask_difference_cells <- NA_real_

# CSV floating-point comparisons (relative tolerance); cell counts exact.
same_numeric <- function(a, b) {
  isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-6))
}

for (i in seq_len(nrow(inventory))) {
  r <- raster_list[[i]]
  if (!isTRUE(terra::compareGeom(r, r0, stopOnError = FALSE))) {
    stop("Geometry mismatch: ", inventory$id[i])
  }
  valid <- is.finite(r)
  nmask <- sum_raster(terra::ifel(valid != valid0, 1, 0))
  if (!is.finite(nmask) || nmask != 0) {
    stop("Valid environmental domain differs: ", inventory$id[i])
  }

  # A cell is environmentally novel only when finite MESS is strictly < 0.
  novel <- terra::ifel(valid, terra::ifel(r < 0, 1, 0), 0)
  n_novel <- sum_raster(novel)
  a_novel <- sum_raster(terra::ifel(novel == 1, cell_area, 0))
  p_novel <- 100 * a_novel / valid_area
  finite_r <- terra::ifel(valid, r, NA)
  mm <- terra::global(finite_r, c("min", "max"), na.rm = TRUE)

  audit$valid_cells[i] <- valid_cells
  audit$novel_cells[i] <- n_novel
  audit$valid_area_km2[i] <- valid_area
  audit$novel_area_km2[i] <- a_novel
  audit$percent_novel_area[i] <- p_novel
  audit$minimum_mess[i] <- as.numeric(mm[1, "min"])
  audit$maximum_mess[i] <- as.numeric(mm[1, "max"])
  audit$mask_difference_cells[i] <- nmask

  if (!is.finite(audit$minimum_mess[i]) ||
      !is.finite(audit$maximum_mess[i]) ||
      n_novel > valid_cells || a_novel > valid_area ||
      valid_cells != ref_summary$valid_cells[i] ||
      n_novel != ref_summary$novel_cells[i] ||
      !same_numeric(valid_area, ref_summary$valid_area_km2[i]) ||
      !same_numeric(a_novel, ref_summary$novel_area_km2[i]) ||
      !same_numeric(p_novel, ref_summary$percent_novel_area[i]) ||
      !same_numeric(audit$minimum_mess[i], ref_summary$minimum_mess[i])) {
    stop("The raster does not reproduce the Script 10 summary: ",
         inventory$id[i], "\nCheck the input raster and CSV versions.")
  }
  cat(sprintf("Validated %-30s | %6.2f%% novel | MESS %.2f to %.2f\n",
              inventory$id[i], p_novel, audit$minimum_mess[i],
              audit$maximum_mess[i]))
}

write.csv(audit, file.path(output_dir, "14_mess_map_audit.csv"),
          row.names = FALSE)

# ---------------------------------------------------------------------
# 4. Shared continuous colour scale, explicitly split at zero
# ---------------------------------------------------------------------

# Use a common scale covering all twelve rasters. MESS is bounded above
# by 100 by definition; round the observed negative bound down to tens.
# No finite values are dropped or clipped.
data_min <- min(audit$minimum_mess)
data_max <- max(audit$maximum_mess)
if (data_max > 100 + 1e-5) {
  stop("Unexpected MESS value above 100. Check input data.")
}

mess_min <- min(-10, floor(data_min / 10) * 10)
mess_max <- max(100, data_max)  # permits insignificant float rounding
stopifnot(mess_min < 0, mess_max > 0, mess_min <= data_min, mess_max >= data_max)

n_colors <- 256L
negative_colors <- grDevices::colorRampPalette(
  c("#8C2D04", "#D94801", "#F16913", "#FDBB84")
)(n_colors)
positive_colors <- grDevices::colorRampPalette(
  c("#DEEBF7", "#9ECAE1", "#4292C6", "#08519C")
)(n_colors)
na_color <- "#EEEEEE"

# MESS < 0 always gets orange, including scores very close to zero.
# MESS >= 0 always gets blue, including exactly zero.
score_to_color <- function(z) {
  out <- rep(na_color, length(z))
  neg <- which(is.finite(z) & z < 0)
  pos <- which(is.finite(z) & z >= 0)
  if (length(neg)) {
    idx <- 1L + floor((z[neg] - mess_min) /
                        (0 - mess_min) * (n_colors - 1L))
    out[neg] <- negative_colors[pmax(1L, pmin(n_colors, idx))]
  }
  if (length(pos)) {
    idx <- 1L + floor(z[pos] / mess_max * (n_colors - 1L))
    out[pos] <- positive_colors[pmax(1L, pmin(n_colors, idx))]
  }
  out
}

write.csv(data.frame(
  observed_min = data_min, observed_max = data_max,
  scale_min = mess_min, scale_max = mess_max,
  novelty_threshold = 0, novelty_rule = "MESS < 0",
  novel_percent_denominator = "finite environmental domain area (km2)"
), file.path(output_dir, "14_mess_color_scale.csv"), row.names = FALSE)

# ---------------------------------------------------------------------
# 5. Optional outlines and common map extent
# ---------------------------------------------------------------------

read_outline <- function(path, description) {
  if (is.null(path)) return(NULL)
  if (!file.exists(path)) {
    warning(description, " not found: ", path, " (omitted from figure).")
    return(NULL)
  }
  v <- terra::vect(path)
  if (is.na(terra::crs(v)) || !nzchar(terra::crs(v))) {
    stop("Missing CRS in ", description, ": ", path)
  }
  terra::project(v, terra::crs(r0))
}
calibration_outline <- if (show_calibration_outline) {
  read_outline(mask_file, "Calibration-area outline")
} else NULL
state_outline <- read_outline(state_file, "State boundaries")

e <- as.vector(terra::ext(r0))  # xmin, xmax, ymin, ymax
if (length(e) != 4L || any(!is.finite(e))) stop("Invalid raster extent.")
geographic <- terra::is.lonlat(r0)
aspect <- if (geographic) 1 / cos(mean(e[3:4]) * pi / 180) else 1

# Base rasterImage uses rows from TOP to BOTTOM. terra::as.matrix(...,
# wide = TRUE) has the same north-to-south row order, avoiding transposes

coord_label <- function(x, axis) {
  if (!geographic) return(format(x, trim = TRUE, scientific = FALSE))
  side <- if (axis == "x") ifelse(x < 0, " W", " E") else
    ifelse(x < 0, " S", " N")
  paste0(format(abs(x), trim = TRUE, scientific = FALSE), side)
}

x_ticks <- pretty(e[1:2], n = 3)
x_ticks <- x_ticks[x_ticks >= e[1] & x_ticks <= e[2]]
y_ticks <- pretty(e[3:4], n = 3)
y_ticks <- y_ticks[y_ticks >= e[3] & y_ticks <= e[4]]

draw_label <- function(label, vertical = FALSE, cex = 1.05) {
  graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  graphics::plot.new()
  graphics::plot.window(c(0, 1), c(0, 1))
  graphics::text(0.5, 0.5, label, font = 2, cex = cex,
                 srt = if (vertical) 90 else 0, col = "#252525")
}

draw_map <- function(i, draw_x, draw_y) {
  r <- raster_list[[i]]
  graphics::par(mar = c(1.35, 1.55, 0.85, 0.3),
                xaxs = "i", yaxs = "i", mgp = c(1, 0.25, 0),
                tcl = -0.18)
  graphics::plot.new()
  graphics::plot.window(xlim = e[1:2], ylim = e[3:4],
                        asp = aspect, xaxs = "i", yaxs = "i")

  vals <- terra::as.matrix(r, wide = TRUE)
  # Preserve all original cells: no resampling or interpolation.
  cols <- matrix(score_to_color(as.vector(vals)),
                 nrow = nrow(vals), ncol = ncol(vals))
  graphics::rasterImage(grDevices::as.raster(cols),
                        e[1], e[3], e[2], e[4], interpolate = FALSE)

  # Context only; no effect on calculations or original rasters.
  if (!is.null(state_outline)) {
    terra::plot(state_outline, add = TRUE, col = NA,
                border = "#717171", lwd = 0.35)
  }
  if (!is.null(calibration_outline)) {
    terra::plot(calibration_outline, add = TRUE, col = NA,
                border = "#525252", lwd = 0.4)
  }

  # Common data extent shown in every panel.
  graphics::rect(e[1], e[3], e[2], e[4], border = "#7A7A7A", lwd = 0.55)

  if (draw_x) graphics::axis(1, at = x_ticks,
      labels = coord_label(x_ticks, "x"), cex.axis = 0.63, lwd = 0,
      lwd.ticks = 0.55, col.axis = "#454545")
  if (draw_y) graphics::axis(2, at = y_ticks,
      labels = coord_label(y_ticks, "y"), cex.axis = 0.63, las = 1,
      lwd = 0, lwd.ticks = 0.55, col.axis = "#454545")

  graphics::mtext(sprintf("%.2f%% novel", audit$percent_novel_area[i]),
                  side = 3, line = 0.03, adj = 0.97, cex = 0.79,
                  font = 2, col = "#303030")
  invisible(NULL)
}

draw_legend <- function() {
  graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  graphics::plot.new()
  # Extra range on either side to avoid clipped endpoint labels.
  d <- mess_max - mess_min
  graphics::plot.window(c(mess_min - 0.07*d, mess_max + 0.07*d), c(0, 1))
  left <- mess_min
  right <- mess_max

  # True numerical widths on either side of zero.
  graphics::rasterImage(grDevices::as.raster(matrix(negative_colors, nrow = 1)),
                        left, 0.39, 0, 0.57, interpolate = FALSE)
  graphics::rasterImage(grDevices::as.raster(matrix(positive_colors, nrow = 1)),
                        0, 0.39, right, 0.57, interpolate = FALSE)
  graphics::rect(left, 0.39, right, 0.57, lwd = 0.6, border = "#555555")
  graphics::segments(0, 0.35, 0, 0.62, lwd = 1, col = "#252525")

  ticks <- sort(unique(c(left, pretty(c(left, right), n = 7), 0, right)))
  ticks <- ticks[ticks >= left & ticks <= right]
  graphics::segments(ticks, 0.39, ticks, 0.34, lwd = 0.6, col = "#555555")
  labels <- format(round(ticks, 4), trim = TRUE, scientific = FALSE)
  graphics::text(ticks, 0.29, labels, cex = 0.79)
  graphics::text((left + right)/2, 0.93, "Multivariate Environmental Similarity Surface (MESS)",
                 font = 2, cex = 1.02)
  graphics::text(left/2, 0.72, "Novel (MESS < 0)", cex = 0.88)
  graphics::text(right/2, 0.72, "Within sampled predictor ranges (MESS >= 0)", cex = 0.88)

  # NA is distinct from both near-zero colours.
  graphics::rect(left, 0.06, left + 0.025*d, 0.18,
                 col = na_color, border = "#858585", lwd = 0.55)
  graphics::text(left + 0.035*d, 0.12, "Outside valid environmental domain",
                 adj = 0, cex = 0.77)
  graphics::text(right, 0.12, "% novel = proportion of valid area (km2)",
                 adj = 1, cex = 0.77)
}

# ---------------------------------------------------------------------
# 6. Draw the figure: three SSP rows, four model-period columns
# ---------------------------------------------------------------------

draw_figure <- function() {
  m <- rbind(
    c(0, 1, 1, 2, 2),
    c(0, 3, 4, 5, 6),
    c(7, 8, 9, 10, 11),
    c(12, 13, 14, 15, 16),
    c(17, 18, 19, 20, 21),
    c(22, 22, 22, 22, 22)
  )
  graphics::layout(m, widths = c(0.24, 1, 1, 1, 1),
                   heights = c(0.17, 0.16, 1, 1, 1, 0.47))
  graphics::par(family = "sans", cex = 1, oma = c(0.1, 0.1, 0.1, 0.1),
                bg = "white", col = "#252525")
  draw_label(gcms[1], cex = 1.27)
  draw_label(gcms[2], cex = 1.27)
  for (p in rep(periods, times = 2L)) draw_label(p, cex = 1.02)

  for (row in seq_along(ssps)) {
    draw_label(unname(ssp_labels[ssps[row]]), vertical = TRUE, cex = 1.17)
    for (column in seq_len(4L)) {
      i <- (row - 1L) * 4L + column
      draw_map(i, draw_x = row == length(ssps), draw_y = column == 1L)
    }
  }
  draw_legend()
  invisible(NULL)
}

# ---------------------------------------------------------------------
# 7. Export publication-ready figures (PDF and 600-dpi TIFF)
# ---------------------------------------------------------------------

export_plot <- function(path, open_device) {
  open_device(path)
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(which = device), add = TRUE)
  draw_figure()
  invisible(NULL)
}

pdf_file <- file.path(output_dir, paste0(raster_stem, ".pdf"))
tiff_file <- file.path(output_dir, paste0(raster_stem, ".tiff"))

export_plot(pdf_file, function(f) {
  grDevices::pdf(f, width = fig_width_in, height = fig_height_in,
                 family = "Helvetica", useDingbats = FALSE,
                 bg = "white", onefile = TRUE)
})

if (!capabilities("tiff")) {
  warning("This R installation does not support TIFF. PDF was exported.")
} else {
  export_plot(tiff_file, function(f) {
    grDevices::tiff(f, width = fig_width_in, height = fig_height_in,
                    units = "in", res = fig_dpi,
                    compression = "lzw", bg = "white")
  })
}

# ---------------------------------------------------------------------
# 8. Final checks
# ---------------------------------------------------------------------

required_outputs <- c(pdf_file,
  file.path(output_dir, "14_mess_map_audit.csv"),
  file.path(output_dir, "14_mess_color_scale.csv"))
if (capabilities("tiff")) required_outputs <- c(required_outputs, tiff_file)

stopifnot(all(file.exists(required_outputs)),
          all(file.info(required_outputs)$size > 0))

cat("\nCompleted. Output directory:", output_dir, "\n")
cat("Valid cells:", format(valid_cells, scientific = FALSE),
    "| Valid area (km2):", sprintf("%.2f", valid_area), "\n")
cat("Shared MESS range:", mess_min, "to", mess_max, "\n")
print(audit[, c("gcm", "ssp", "period", "percent_novel_area",
                "minimum_mess", "maximum_mess")], row.names = FALSE)
cat("\nFiles generated:\n", paste(required_outputs, collapse = "\n"), "\n")

# Figure interpretation: Multivariate Environmental Similarity Surface (MESS) for
# the twelve future climate projections. Negative
# values indicate that at least one predictor lies outside its sampled
# current environmental reference range. Non-negative values indicate
# that predictors are within their sampled univariate ranges, but do
# not rule out novel environmental combinations. Percentages show the
# proportion of the valid environmental domain with negative MESS,
# weighted by geographic cell area. All maps use the same colour scale.
