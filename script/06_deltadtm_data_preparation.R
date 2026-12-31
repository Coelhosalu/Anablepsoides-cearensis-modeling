# =============================================================================
# 06 | DeltaDTM v1.1: tile selection, acquisition and preparation
# =============================================================================
# Select and acquire the sea-level-referenced terrain tiles needed to evaluate
# potential topographic exposure to sea-level rise (scripts 07 and 08).
#
# INPUTS
#   Results/suitability_change/binary/binary_*.tif (script 05)
#   Results/future/current/current.tif (reference climatic grid)
#   data/elevation/DeltaDTM_v1.1/DeltaDTM_v1_1_quadrículas_NE.geojson
#     (tile index; includes tile ID, filename, download URL and geographic bounds)
# OUTPUTS
#   data/elevation/DeltaDTM_v1.1/selected_tiles_suitable.csv
#   data/elevation/DeltaDTM_v1.1/tiles/*.tif (original elevation tiles)
#   Results/suitability_change/slr/preparation/
#     DeltaDTM_v1.1_MSL_mosaic_1arcsec.vrt
#     selected_tiles_footprints.gpkg
#     06_deltadtm_download_summary.csv
#     06_deltadtm_mosaic_metadata.csv
#     06_R_session_info.txt
# DATA SOURCE: DeltaDTM v1.1, sea-level-referenced edition
#   DOI: 10.17887/WUR01-GX7S1B; original model DOI: 10.4121/21997565.v4.
# =============================================================================

library(terra)

data_dir <- "data/elevation/DeltaDTM_v1.1"
tile_dir <- file.path(data_dir, "tiles")
output_dir <- "Results/suitability_change/slr/preparation"
binary_dir <- "Results/suitability_change/binary"
reference_path <- "Results/future/current/current.tif"
index_path <- file.path(data_dir, "DeltaDTM_v1_1_quadrículas_NE.geojson")
model_ids <- c("current", "ssp245_2041", "ssp245_2081",
               "ssp370_2041", "ssp370_2081", "ssp585_2041", "ssp585_2081")
binary_paths <- file.path(binary_dir, paste0("binary_", model_ids, ".tif"))

inputs <- c(reference_path, index_path, binary_paths)
if (!all(file.exists(inputs))) {
  stop("Missing input files: ", paste(inputs[!file.exists(inputs)], collapse = "; "))
}
for (d in c(tile_dir, output_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
options(timeout = max(900, getOption("timeout", 60)))
write_table <- function(x, name) write.csv(x, file.path(output_dir, name), row.names = FALSE)

# 1. Identify the union of suitable cells in the seven climate predictions ----
reference_raster <- terra::rast(reference_path)
binary_stack <- terra::rast(binary_paths)
names(binary_stack) <- model_ids
stopifnot(terra::is.lonlat(reference_raster),
          terra::nlyr(reference_raster) == 1L,
          terra::nlyr(binary_stack) == 7L,
          terra::compareGeom(reference_raster, binary_stack, stopOnError = FALSE))
for (i in seq_along(model_ids)) {
  f <- terra::freq(binary_stack[[i]])
  stopifnot(all(f$value %in% c(0, 1)),
            terra::global(is.na(binary_stack[[i]]) != is.na(reference_raster),
                          "sum", na.rm = TRUE)[1, 1] == 0)
}
# A cell is selected if suitable now or under at least one future ensemble.
suitability_union <- terra::ifel(terra::app(binary_stack, max, na.rm = FALSE) == 1,
                                 1, NA)
n_suitable <- terra::global(suitability_union, "sum", na.rm = TRUE)[1, 1]
stopifnot(is.finite(n_suitable), n_suitable > 0)

# 2. Select all DeltaDTM tile footprints intersecting suitable climate cells ---
tile_index <- terra::vect(index_path)
required <- c("tile", "filename", "url", "lat_min", "lat_max", "lon_min", "lon_max")
stopifnot(all(required %in% names(tile_index)))
if (!terra::same.crs(tile_index, reference_raster)) {
  tile_index <- terra::project(tile_index, terra::crs(reference_raster))
}
intersection <- terra::extract(suitability_union, tile_index, fun = max, na.rm = TRUE)
selected_idx <- which(!is.na(intersection[[2]]) & intersection[[2]] == 1)
stopifnot(length(selected_idx) > 0L)
selected_tiles <- tile_index[selected_idx, ]
selected_table <- terra::values(selected_tiles)
stopifnot(!anyNA(selected_table[, required]), !anyDuplicated(selected_table$tile),
          !anyDuplicated(selected_table$filename),
          all(startsWith(selected_table$url, "https://")),
          all(basename(selected_table$filename) == selected_table$filename))

# 3. Download missing tiles; validate dimensions, CRS and geographic bounds ----
# Preserve valid existing downloads. Use temporary files to avoid leaving
# incomplete TIFFs in the tile directory.
valid_tile <- function(path) {
  if (!file.exists(path)) return(FALSE)
  size <- file.info(path)$size
  if (!is.finite(size) || size < 45 * 1024^2) return(FALSE)
  x <- try(terra::rast(path), silent = TRUE)
  if (inherits(x, "try-error")) return(FALSE)
  terra::nlyr(x) == 1L && terra::nrow(x) == 3600L && terra::ncol(x) == 3600L &&
    all(abs(terra::res(x) - 1 / 3600) < 1e-7) && terra::same.crs(x, reference_raster)
}
tile_paths <- file.path(tile_dir, selected_table$filename)
for (i in seq_along(tile_paths)) {
  path <- tile_paths[i]
  if (!valid_tile(path)) {
    temporary <- sub("\\.tif$", ".partial.tif", path, ignore.case = TRUE)
    stopifnot(temporary != path)
    if (file.exists(temporary)) unlink(temporary)
    status <- tryCatch(
      utils::download.file(selected_table$url[i], temporary, method = "libcurl",
                           mode = "wb", quiet = FALSE),
      error = function(e) { message(conditionMessage(e)); 1L }
    )
    if (is.na(status) || status != 0L || !valid_tile(temporary)) {
      if (file.exists(temporary)) unlink(temporary)
      stop("Download failed validation: ", selected_table$tile[i])
    }
    if (file.exists(path)) unlink(path)
    stopifnot(file.rename(temporary, path))
  }
  x <- terra::rast(path)
  actual <- c(terra::xmin(x), terra::xmax(x), terra::ymin(x), terra::ymax(x))
  expected <- as.numeric(unlist(selected_table[i, c("lon_min", "lon_max",
                                                    "lat_min", "lat_max")],
                                use.names = FALSE))
  stopifnot(all(abs(actual - expected) < 0.001))
}
stopifnot(all(vapply(tile_paths, valid_tile, logical(1))))

write.csv(selected_table, file.path(data_dir, "selected_tiles_suitable.csv"), row.names = FALSE)
terra::writeVector(selected_tiles, file.path(output_dir, "selected_tiles_footprints.gpkg"),
                   overwrite = TRUE)
write_table(data.frame(tile = selected_table$tile, filename = selected_table$filename,
                       available = TRUE, footprint_matches_index = TRUE,
                       size_mb = round(file.info(tile_paths)$size / 1024^2, 2)),
            "06_deltadtm_download_summary.csv")

# 4. Build the original-resolution VRT without resampling ---------------------
tile_paths <- normalizePath(tile_paths, winslash = "/", mustWork = TRUE)
vrt_path <- file.path(output_dir, "DeltaDTM_v1.1_MSL_mosaic_1arcsec.vrt")
dem <- terra::vrt(tile_paths, filename = vrt_path, overwrite = TRUE)
stopifnot(terra::same.crs(dem, reference_raster),
          all(abs(terra::res(dem) - 1 / 3600) < 1e-7))
write_table(data.frame(tile_count = length(tile_paths), nrow = terra::nrow(dem),
                       ncol = terra::ncol(dem), resolution_x_degrees = terra::res(dem)[1],
                       resolution_y_degrees = terra::res(dem)[2],
                       xmin = terra::xmin(dem), xmax = terra::xmax(dem),
                       ymin = terra::ymin(dem), ymax = terra::ymax(dem),
                       crs = terra::crs(dem, proj = TRUE),
                       source_doi = "10.17887/WUR01-GX7S1B"),
            "06_deltadtm_mosaic_metadata.csv")
writeLines(capture.output(sessionInfo()), file.path(output_dir, "06_R_session_info.txt"))
message("Selected ", nrow(selected_table), " tiles; original-resolution DEM: ", vrt_path)
