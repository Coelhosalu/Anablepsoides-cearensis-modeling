# =============================================================================
# 11b | Sensitivity of environmental novelty to the reference ranges
# =============================================================================
# Assess whether MESS novelty estimates depend on the sampled present-day
# environmental reference (20,000 cells). Compare MESS < 0 with novelty
# defined by the full present-day predictor ranges, within the entire domain
# and the ensemble/individual GCM suitability gain and stability areas.
#
# INPUTS
#   data/cmip6/ (12 future climate datasets), data/shapefiles/mapi_nemo.shp
#   Results/future/current/current.tif
#   Results/suitability_change/ (binary and transition rasters; 05)
#   Results/climate_extrapolation/mess/ (MESS rasters and reference ranges; 10)
#   Results/climate_novelty_agreement/ (GCM transitions and overlap tables; 11)
# OUTPUT
#   Results/climate_novelty_agreement/tables/11_reference_sensitivity_summary.csv
# =============================================================================

local({
  for (pkg in c("terra", "raster")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg)
  }
  p10 <- 0.73452246189117432
  area_tol <- 0.01 # km2; check sums, never apply to threshold comparisons
  suitability_dir <- file.path("Results", "suitability_change")
  mess_dir <- file.path("Results", "climate_extrapolation", "mess")
  out_dir <- file.path("Results", "climate_novelty_agreement")
  tables_dir <- file.path(out_dir, "tables")

  scenario <- data.frame(
    ssp = rep(c("245", "370", "585"), each = 2),
    period = rep(c("2041-2060", "2081-2100"), 3),
    year = rep(c("2041", "2081"), 3), stringsAsFactors = FALSE
  )
  scenario$id <- paste0("ssp", scenario$ssp, "_", scenario$year)
  gcm_table <- rbind(
    transform(scenario, gcm = "CNRM-ESM2-1"),
    transform(scenario, gcm = "MIROC6")
  )
  gcm_table$mess_file <- file.path(mess_dir, paste0(
    "mess_", gcm_table$gcm, "_ssp", gcm_table$ssp, "_",
    gcm_table$year, ".tif"
  ))
  gcm_table$ensemble_transition <- file.path(
    suitability_dir, "transitions", paste0("transition_", gcm_table$id, ".tif")
  )
  gcm_table$individual_transition <- file.path(
    out_dir, "gcm_transitions",
    paste0("transition_", gcm_table$gcm, "_", gcm_table$id, ".tif")
  )

  current_file <- file.path(suitability_dir, "binary", "binary_current.tif")
  current_continuous_file <- file.path("Results", "future", "current", "current.tif")
  transition_table_file <- file.path(suitability_dir, "tables", "climatic_transition_areas_km2.csv")
  individual_table_file <- file.path(tables_dir, "11_individual_gcm_transitions.csv")
  overlap_table_file <- file.path(tables_dir, "11_novelty_overlap_summary.csv")
  reference_range_file <- file.path(mess_dir, "10_mess_reference_range_audit.csv")
  shape_file <- file.path("data", "shapefiles", "mapi_nemo.shp")

  inputs <- unique(c(current_file, current_continuous_file,
    transition_table_file, individual_table_file, overlap_table_file,
    reference_range_file, shape_file, gcm_table$mess_file,
    gcm_table$ensemble_transition, gcm_table$individual_transition))
  if (!all(file.exists(inputs))) {
    stop("Missing input files:\n", paste(inputs[!file.exists(inputs)], collapse = "\n"))
  }

  # --------------------------------------------------------------------------
  # 1. Validate the reference domain and suitability transitions
  # --------------------------------------------------------------------------
  current <- terra::rast(current_file)
  continuous <- terra::rast(current_continuous_file)
  same_geom <- function(x) {
    isTRUE(terra::compareGeom(x, current, lyrs = FALSE, stopOnError = FALSE))
  }
  stopifnot(terra::nlyr(current) == 1L, terra::nlyr(continuous) == 1L,
            same_geom(continuous))
  domain <- !is.na(current)
  count_true <- function(x) {
    as.numeric(terra::global(terra::ifel(x, 1, 0), "sum", na.rm = TRUE)[1,1])
  }
  cell_area <- terra::cellSize(current, unit = "km")
  area_km2 <- function(mask) {
    as.numeric(terra::global(terra::ifel(domain & mask, cell_area, 0),
                             "sum", na.rm = TRUE)[1,1])
  }
  safe_percent <- function(a, b) if (b > 0) 100 * a / b else NA_real_
  stopifnot(count_true(domain) > 0,
            count_true(domain != is.finite(continuous)) == 0,
            count_true(domain & (current != terra::ifel(continuous > p10, 1, 0))) == 0)
  current_area <- area_km2(current == 1)
  domain_area <- area_km2(domain)
  stopifnot(is.finite(current_area), current_area > 0,
            is.finite(domain_area), domain_area >= current_area)

  ens <- read.csv(transition_table_file, stringsAsFactors = FALSE)
  ind <- read.csv(individual_table_file, stringsAsFactors = FALSE)
  ov <- read.csv(overlap_table_file, stringsAsFactors = FALSE)
  stopifnot(nrow(ens) == 6L, nrow(ind) == 12L, nrow(ov) == 12L,
            setequal(ens$model, scenario$id),
            !anyDuplicated(ens$model),
            all(abs(ens$current_suitable_km2 - current_area) <= area_tol),
            all(abs(ind$current_suitable_km2 - current_area) <= area_tol))
  key <- function(gcm, ssp, period) paste(gcm, ssp, period, sep = "|")
  keys <- key(gcm_table$gcm, gcm_table$ssp, gcm_table$period)
  ind_keys <- key(ind$gcm, ind$ssp, ind$period)
  ov_keys <- key(ov$gcm, ov$ssp, ov$period)
  stopifnot(!anyDuplicated(ind_keys), !anyDuplicated(ov_keys),
            setequal(keys, ind_keys), setequal(keys, ov_keys))

  reference_ranges <- read.csv(reference_range_file, stringsAsFactors = FALSE)
  bio_ids <- c(15, 16, 18, 4, 7)
  predictor_order <- paste0("BIO", bio_ids)
  reference_ranges <- reference_ranges[match(predictor_order, reference_ranges$variable), ]
  stopifnot(identical(reference_ranges$variable, predictor_order),
            all(is.finite(as.matrix(reference_ranges[,c("sample_min","sample_max","full_min","full_max")]))),
            all(reference_ranges$full_min <= reference_ranges$sample_min),
            all(reference_ranges$sample_min <= reference_ranges$sample_max),
            all(reference_ranges$sample_max <= reference_ranges$full_max))
  # Match the spatial preparation of the environmental predictors in script 10.
  extent_brasil <- raster::extent(-75.05, -33.75, -34.80, 5.25)
  mapi_nemo <- raster::shapefile(shape_file)

  check_area <- function(observed, expected, label) {
    if (length(observed) != 1L || length(expected) != 1L ||
        !is.finite(observed) || !is.finite(expected) ||
        abs(observed - expected) > area_tol) {
      stop("Area does not agree with the source table: ", label,
           " | observed=", observed, " | expected=", expected)
    }
  }

  # --------------------------------------------------------------------------
  # 2. Compare sampled and full-reference novelty for each GCM projection
  # --------------------------------------------------------------------------
  # Evaluate environmental novelty for each GCM, SSP and projection period.
  # Compare novelty based on sampled and full environmental reference ranges
  # across the entire modeling domain and areas of climatic suitability gain
  # and stability. Validate spatial consistency with MESS and transition
  # rasters, and quantify differences in area and percentage points.
  evaluate_one <- function(i) {
    sc <- gcm_table[i, ]
    cat("\nProcessing: ", sc$gcm, " ", sc$id, "\n", sep = "")
    folder <- file.path("data", "cmip6", paste0(
      "wc2.1_30s_bioc_", sc$gcm, "_ssp", sc$ssp, "_", sc$period
    ))
    f <- list.files(folder, pattern = "\\.tif$", full.names = TRUE, ignore.case = TRUE)
    if (length(f) != 1L) stop("Expected one 19-band climate file in ", folder)
    x <- raster::stack(f)
    stopifnot(raster::nlayers(x) == 19L)
    x <- x[[bio_ids]]
    names(x) <- predictor_order
    x <- raster::crop(x, extent_brasil)
    x <- raster::mask(x, mapi_nemo)
    x <- raster::crop(x, mapi_nemo)
    future_env <- terra::rast(x)
    stopifnot(same_geom(future_env),
              count_true((terra::app(is.finite(future_env), "sum") == 5) != domain) == 0)

    full_novel <- domain & FALSE
    sample_novel <- domain & FALSE
    for (j in seq_along(bio_ids)) {
      z <- future_env[[j]]
      full_novel <- full_novel | (domain & (
        z < reference_ranges$full_min[j] | z > reference_ranges$full_max[j]))
      sample_novel <- sample_novel | (domain & (
        z < reference_ranges$sample_min[j] | z > reference_ranges$sample_max[j]))
    }
    mess <- terra::rast(sc$mess_file)
    et <- terra::rast(sc$ensemble_transition)
    it <- terra::rast(sc$individual_transition)
    for (r in list(mess, et, it)) {
      stopifnot(terra::nlyr(r) == 1L, same_geom(r),
                count_true(is.finite(r) != domain) == 0)
    }
    for (r in list(et, it)) {
      stopifnot(count_true(domain & (r < 0 | r > 3 | r != round(r))) == 0,
                count_true(domain & ((r >= 2) != (current == 1))) == 0)
    }
    mess_novel <- domain & (mess < 0)
    stopifnot(count_true(domain & (mess_novel != sample_novel)) == 0,
              count_true(domain & full_novel & !mess_novel) == 0)
    masks <- list(
      entire_domain = domain,
      ensemble_gain = domain & (et == 1),
      ensemble_stability = domain & (et == 3),
      individual_gain = domain & (it == 1),
      individual_stability = domain & (it == 3)
    )
    erow <- ens[match(sc$id, ens$model), ]
    irow <- ind[match(keys[i], ind_keys), ]
    orow <- ov[match(keys[i], ov_keys), ]
    expected <- c(
      entire_domain = domain_area,
      ensemble_gain = erow$gain_km2,
      ensemble_stability = erow$stable_km2,
      individual_gain = irow$gain_km2,
      individual_stability = irow$stable_km2
    )
    check_area(area_km2(masks$ensemble_gain & mess_novel), orow$gain_novel_km2,
               paste(sc$gcm, sc$id, "ensemble gain MESS"))
    check_area(area_km2(masks$ensemble_stability & mess_novel), orow$stable_novel_km2,
               paste(sc$gcm, sc$id, "ensemble stability MESS"))

    do.call(rbind, lapply(names(masks), function(category) {
      mask <- masks[[category]]
      total <- area_km2(mask)
      check_area(total, expected[[category]], paste(sc$gcm, sc$id, category))
      ma <- area_km2(mask & mess_novel)
      fa <- area_km2(mask & full_novel)
      mp <- safe_percent(ma, total)
      fp <- safe_percent(fa, total)
      data.frame(
        gcm = sc$gcm, ssp = sc$ssp, period = sc$period,
        category = category, total_area_km2 = total,
        mess_novel_km2 = ma, full_range_novel_km2 = fa,
        mess_novel_percent = mp, full_range_novel_percent = fp,
        difference_percentage_points = mp - fp,
        mess_only_novel_km2 = area_km2(mask & mess_novel & !full_novel),
        full_only_novel_km2 = area_km2(mask & full_novel & !mess_novel),
        sampled_mask_differences = count_true(mask & (mess_novel != sample_novel))
      )
    }))
  }

  reference_sensitivity_summary <- do.call(rbind,
    lapply(seq_len(nrow(gcm_table)), evaluate_one))
  row.names(reference_sensitivity_summary) <- NULL
  # Full ranges contain the sampled ranges, so they cannot add novel cells.
  # MESS < 0 must also reproduce the sampled univariate novelty mask.
  stopifnot(nrow(reference_sensitivity_summary) == nrow(gcm_table) * 5L,
            all(reference_sensitivity_summary$sampled_mask_differences == 0),
            all(reference_sensitivity_summary$full_only_novel_km2 == 0),
            all(reference_sensitivity_summary$mess_novel_km2 <=
                reference_sensitivity_summary$total_area_km2 + area_tol))
  # Export the summary after validating all projections.
  outfile <- file.path(tables_dir, "11_reference_sensitivity_summary.csv")
  write.csv(reference_sensitivity_summary, outfile, row.names = FALSE)
  cat("\nENVIRONMENTAL NOVELTY WITHIN ENSEMBLE GAIN:\n")
  print(subset(reference_sensitivity_summary, category == "ensemble_gain"),
        row.names = FALSE)
  cat("\nREFERENCE-RANGE SENSITIVITY SUMMARY:\n")
  print(reference_sensitivity_summary, row.names = FALSE)
  cat("\nCurrent suitable area (km2):", current_area,
      "\nAll categories validated against the input rasters and area tables.\nSaved:", outfile, "\n")
})
