# =============================================================================
# 07 | Potential topographic exposure to sea-level rise
# =============================================================================
# Identify terrestrial DeltaDTM cells with valid elevations > 0 and <= each
# projected sea-level increment. This is a static topographic exposure estimate,
#
# INPUTS (script 06)
#   data/elevation/DeltaDTM_v1.1/selected_tiles_suitable.csv
#   data/elevation/DeltaDTM_v1.1/tiles/*.tif
#   Results/suitability_change/slr/preparation/
#     DeltaDTM_v1.1_MSL_mosaic_1arcsec.vrt
#   data/coastline/GSHHG_v2.3.7/ (GSHHG full-resolution level-1 land polygons)
# OUTPUTS
#   Results/suitability_change/slr/exposure/regional/
#     # elevation_classes_<tile>.tif (terrestrial elevation classes)
#   Results/suitability_change/slr/exposure/slr_scenarios/
#     slr_<scenario>_<tile>.tif, slr_<scenario>.vrt, slr_parameters.csv
# =============================================================================

library(terra)

data_dir <- "data/elevation/DeltaDTM_v1.1"
tile_dir <- file.path(data_dir, "tiles")
output_dir <- "Results/suitability_change/slr/exposure"
regional_dir <- file.path(output_dir, "regional")
slr_dir <- file.path(output_dir, "slr_scenarios")
vrt_path <- "Results/suitability_change/slr/preparation/DeltaDTM_v1.1_MSL_mosaic_1arcsec.vrt"
index_file <- file.path(data_dir, "selected_tiles_suitable.csv")
stopifnot(file.exists(index_file), file.exists(vrt_path))
selected_table <- read.csv(index_file, stringsAsFactors = FALSE)
stopifnot(nrow(selected_table) > 0L, !anyDuplicated(selected_table$tile),
          all(c("tile", "filename") %in% names(selected_table)))
dem <- terra::rast(vrt_path)
stopifnot(terra::nlyr(dem) == 1L,
          all(abs(terra::res(dem) - 1 / 3600) < 1e-7))

# IPCC AR6 (Fox-Kemper et al., 2021, Table 9.9): median global mean
# sea-level change relative to 1995–2014, linked to the two climate periods.
slr_scenarios <- data.frame(
  model = c("ssp245_2041", "ssp245_2081", "ssp370_2041", "ssp370_2081",
            "ssp585_2041", "ssp585_2081"),
  year_slr = c(2050, 2100, 2050, 2100, 2050, 2100),
  slr_m = c(0.20, 0.56, 0.22, 0.68, 0.23, 0.77)
)
for (d in c(regional_dir, slr_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
write_options <- c("COMPRESS=LZW", "TILED=YES")

# 1. Prepare the GSHHG land mask only when regional rasters need rebuilding ---
# Set FALSE only to rebuild every class raster from the land polygons.
reuse_archived_classes <- TRUE
class_files <- file.path(regional_dir, paste0("elevation_classes_", selected_table$tile, ".tif"))
existing <- file.exists(class_files)
if (reuse_archived_classes && any(existing) && !all(existing)) {
  stop("Incomplete archived regional classes. Restore missing rasters, or set ",
       "reuse_archived_classes = FALSE to rebuild every selected tile.")
}
use_archive <- reuse_archived_classes && all(existing)

if (!use_archive) {
  coast_dir <- "data/coastline/GSHHG_v2.3.7"
  dir.create(coast_dir, recursive = TRUE, showWarnings = FALSE)
  archive <- file.path(coast_dir, "gshhg-shp-2.3.7.zip")
  url <- paste0("https://github.com/GenericMappingTools/gshhg-gmt/",
                "releases/download/2.3.7/gshhg-shp-2.3.7.zip")
  # Verify the integrity of the GSHHG archive using its MD5 checksum.
  expected_md5 <- "cb82015f8533f9611b4adba2c404ba44"
  valid_archive <- function(path) {
    file.exists(path) && identical(tolower(unname(tools::md5sum(path))), expected_md5)
  }
  if (!valid_archive(archive)) {
    options(timeout = max(1200, getOption("timeout", 60)))
    partial <- paste0(archive, ".partial")
    if (file.exists(partial)) unlink(partial)
    status <- utils::download.file(url, partial, method = "libcurl", mode = "wb")
    stopifnot(status == 0L, valid_archive(partial))
    if (file.exists(archive)) unlink(archive)
    stopifnot(file.rename(partial, archive))
  }
  members <- paste0("GSHHS_shp/f/GSHHS_f_L1.", c("shp", "shx", "dbf", "prj"))
  stopifnot(all(members %in% utils::unzip(archive, list = TRUE)$Name))
  utils::unzip(archive, files = members, exdir = coast_dir, overwrite = TRUE)
  land_path <- file.path(coast_dir, members[1])
  stopifnot(file.exists(land_path))
}

# 2. Classify terrestrial elevation at 1 arcsecond ----------------------------
# Classes 0–5 denote valid terrestrial elevation, class 6 denotes
# terrestrial NoData, and NA denotes areas outside the land mask.
# Newly generated rasters use classes 0 (elevation <= 0 m),
# 1 (elevation > 0 m) and 6 (NoData).
# SLR exposure is calculated directly from continuous elevation values.
make_classes <- function(dem_tile) {
  # Rasterize land polygons using the centre of each DEM cell.
  land <- terra::vect(land_path, extent = terra::ext(dem_tile))
  if (nrow(land) > 0L) {
    if (!terra::same.crs(land, dem_tile)) land <- terra::project(land, terra::crs(dem_tile))
    land <- terra::crop(land, terra::ext(dem_tile))
  }
  land_mask <- if (nrow(land) > 0L) {
    terra::rasterize(land, dem_tile, field = 1, background = 0, touches = FALSE)
  } else terra::init(terra::rast(dem_tile), 0)

  bands <- terra::ifel(is.na(dem_tile), 6,
                       terra::ifel(dem_tile <= 0, 0, 1))
  terra::ifel(land_mask == 1, bands, NA)
}

# 3. Calculate exposure per tile and scenario ---------------------------------
# 1 = potential additional exposure; 0 = other valid terrestrial elevation;
# NA = ocean or missing DEM. Cells <= 0 m are NOT counted as additional SLR.
for (i in seq_len(nrow(selected_table))) {
  tile <- selected_table$tile[i]
  dem_path <- file.path(tile_dir, selected_table$filename[i])
  stopifnot(file.exists(dem_path))
  dem_tile <- terra::rast(dem_path)
  stopifnot(terra::same.crs(dem_tile, dem),
            all(abs(terra::res(dem_tile) - 1 / 3600) < 1e-7))
  if (!use_archive) {
    classes <- make_classes(dem_tile)
    terra::writeRaster(classes, class_files[i], overwrite = TRUE,
                       datatype = "INT1U", gdal = write_options)
  }
  classes <- terra::rast(class_files[i])
  stopifnot(terra::compareGeom(dem_tile, classes, stopOnError = FALSE))
  f <- terra::freq(classes)
  if (!is.null(f) && nrow(f)) stopifnot(all(f$value %in% 0:6))
  # Valid terrestrial DEM must be real data, while class 6 must be missing.
  invalid <- terra::ifel(is.na(classes), 0, (classes == 6) != is.na(dem_tile))
  stopifnot(terra::global(invalid, "sum", na.rm = TRUE)[1, 1] == 0)

  for (j in seq_len(nrow(slr_scenarios))) {
    threshold <- slr_scenarios$slr_m[j]
    exposure <- terra::ifel(dem_tile > 0 & dem_tile <= threshold, 1, 0)
    exposure <- terra::mask(exposure, classes)
    exposure <- terra::mask(exposure, classes, maskvalues = 6, updatevalue = NA)
    filename <- file.path(slr_dir, paste0("slr_", slr_scenarios$model[j], "_", tile, ".tif"))
    terra::writeRaster(exposure, filename, overwrite = TRUE,
                       datatype = "INT1U", gdal = write_options)
  }
  message("Processed tile: ", tile)
}

# 4. Build original-resolution exposure mosaics and export SLR parameters -----
for (id in slr_scenarios$model) {
  files <- file.path(slr_dir, paste0("slr_", id, "_", selected_table$tile, ".tif"))
  stopifnot(all(file.exists(files)))
  terra::vrt(normalizePath(files, winslash = "/", mustWork = TRUE),
             filename = file.path(slr_dir, paste0("slr_", id, ".vrt")),
             overwrite = TRUE)
}
write.csv(slr_scenarios, file.path(slr_dir, "slr_parameters.csv"), row.names = FALSE)
message("Six SLR exposure scenarios created. Regional classes: ",
        if (use_archive) "archived" else "rebuilt; compare outputs with the archived analysis separately.")
