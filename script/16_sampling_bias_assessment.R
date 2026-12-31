# =============================================================================
# 16 | Spatial thinning and occurrence-distance assessment
# =============================================================================
# Characterize spatial redundancy among training occurrences and enumerate
# maximum-retention subsets for minimum geographic separations of 1, 5 and
# 10 km. All maximum-retention 5-km subsets are evaluated by script 18b.
# The distances are sensitivity settings, not independent sampling or dispersal
# thresholds. Thinning does not correct unknown background sampling effort.
#
# INPUTS
#   data/occurrences/occ_ce_total.csv
#   Results/future/current/current.tif, selected_model.rds (script 03)
# OUTPUTS (Results/sampling_bias_assessment/)
#   16_occurrence_index.csv, 16_nearest_neighbour.csv,
#   16_pairwise_distances_km.csv, 16_spatial_summary.csv,
#   16_thinning_summary.csv, 16_thinning_solutions.csv,
#   16_thinning_membership.csv, 16_nearest_neighbour_distances.pdf
# REQUIREMENTS: terra, dismo (saved MaxEnt model metadata).
# Run from the repository root after script 03.
# =============================================================================

local({

  # -------------------------------------------------------------------------
  # 16.1. Configuration
  # -------------------------------------------------------------------------
  occurrence_file <- file.path("data", "occurrences", "occ_ce_total.csv")
  current_file <- file.path("Results", "future", "current", "current.tif")
  output_dir <- file.path("Results", "sampling_bias_assessment")

  model_file <- file.path("Results", "future", "current", "selected_model.rds")
  if (!requireNamespace("dismo", quietly = TRUE)) stop("Install dismo.")
  if (!file.exists(model_file)) stop("Missing fitted model: ", model_file)
  fitted <- readRDS(model_file)
  stopifnot(methods::is(fitted, "MaxEnt"))
  expected_training_records <- nrow(fitted@presence)

  # Minimum geographic separation distances (km).
  # 1 km: approximately the WorldClim 30-arcsecond grid resolution.
  # 5 and 10 km: deliberately more restrictive sensitivity scenarios
  thinning_km <- c(1, 5, 10)

  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("Install the terra package first.")
  }
  stopifnot(file.exists(occurrence_file), file.exists(current_file))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # -------------------------------------------------------------------------
  # 16.2. Reproduce the original occurrence filtering
  # -------------------------------------------------------------------------
  raw <- read.csv(occurrence_file, sep = ";", header = TRUE,
                  stringsAsFactors = FALSE)
  stopifnot(ncol(raw) >= 3L)
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  occ <- data.frame(
    record_id = sprintf("OCC%02d", seq_len(nrow(raw))),
    source_row = seq_len(nrow(raw)),
    long = num(raw[[2]]),
    lat = num(raw[[3]]),
    stringsAsFactors = FALSE
  )

  r <- terra::rast(current_file)
  stopifnot(terra::nlyr(r) == 1L, terra::is.lonlat(r))

  valid_xy <- is.finite(occ$long) & is.finite(occ$lat) &
    abs(occ$long) <= 180 & abs(occ$lat) <= 90
  occ$cell <- NA_real_
  occ$valid_environment <- FALSE

  if (any(valid_xy)) {
    xy <- as.matrix(occ[valid_xy, c("long", "lat")])
    occ$cell[valid_xy] <- terra::cellFromXY(r, xy)
    z <- as.data.frame(terra::extract(r, xy))
    occ$valid_environment[valid_xy] <- is.finite(z[[ncol(z)]])
  }

  occ$status <- "invalid_coordinates"
  occ$status[valid_xy] <- "outside_valid_environment"
  eligible <- valid_xy & !is.na(occ$cell) & occ$valid_environment
  occ$status[eligible] <- "retained"
  eligible_id <- which(eligible)
  dup <- duplicated(occ$cell[eligible_id])
  occ$status[eligible_id[dup]] <- "duplicate_climate_cell"

  # Original script 03 retained the first record in each occupied raster cell.
  base <- occ[occ$status == "retained", , drop = FALSE]
  if (nrow(base) != expected_training_records) {
    write.csv(occ, file.path(output_dir, "16_occurrence_index.csv"),
              row.names = FALSE)
    stop("Reproduced ", nrow(base), " valid unique cells, but the original ",
         "MaxEnt output reports ", expected_training_records,
         " training records. Check the occurrence input before proceeding.")
  }

  # -------------------------------------------------------------------------
  # 16.3. Geographic distances (spherical great-circle distances)
  # -------------------------------------------------------------------------
  earth_radius_km <- 6371.0088
  gc_dist <- function(lon1, lat1, lon2, lat2) {
    rad <- pi / 180
    dlat <- (lat2 - lat1) * rad
    dlon <- (lon2 - lon1) * rad
    a <- sin(dlat / 2)^2 + cos(lat1 * rad) * cos(lat2 * rad) *
      sin(dlon / 2)^2
    2 * earth_radius_km * asin(sqrt(pmin(1, pmax(0, a))))
  }

  n <- nrow(base)
  if (n < 2L || n > 20L) {
    stop("This exact small-sample thinning audit is designed for 2-20 records.")
  }
  d <- outer(seq_len(n), seq_len(n), Vectorize(function(i, j) {
    gc_dist(base$long[i], base$lat[i], base$long[j], base$lat[j])
  }))
  dimnames(d) <- list(base$record_id, base$record_id)
  stopifnot(all(is.finite(d)), isTRUE(all.equal(d, t(d))),
            all(diag(d) == 0))

  dn <- d
  diag(dn) <- Inf
  nn <- apply(dn, 1, min)
  nn_id <- colnames(dn)[max.col(-dn, ties.method = "first")]
  base$nearest_record <- nn_id
  base$nearest_distance_km <- as.numeric(nn)

  pairs <- which(upper.tri(d), arr.ind = TRUE)
  pairwise <- data.frame(
    record_1 = rownames(d)[pairs[, 1]],
    record_2 = colnames(d)[pairs[, 2]],
    distance_km = d[pairs],
    stringsAsFactors = FALSE
  )
  pairwise <- pairwise[order(pairwise$distance_km), ]

  resolution <- terra::res(r)
  mid_lon <- median(base$long)
  mid_lat <- median(base$lat)
  width_km <- gc_dist(mid_lon, mid_lat, mid_lon + resolution[1], mid_lat)
  height_km <- gc_dist(mid_lon, mid_lat, mid_lon, mid_lat + resolution[2])
  spatial_summary <- data.frame(
    original_records = nrow(raw),
    valid_unique_cell_records = n,
    duplicates_same_cell = sum(occ$status == "duplicate_climate_cell"),
    raster_resolution_lon_arcsec = resolution[1] * 3600,
    raster_resolution_lat_arcsec = resolution[2] * 3600,
    approximate_cell_width_km_at_median_lat = width_km,
    approximate_cell_height_km_at_median_lat = height_km,
    min_pairwise_distance_km = min(pairwise$distance_km),
    median_nearest_neighbour_km = median(nn),
    mean_nearest_neighbour_km = mean(nn),
    max_nearest_neighbour_km = max(nn),
    max_pairwise_distance_km = max(pairwise$distance_km)
  )

  # -------------------------------------------------------------------------
  # 16.4. Exact distance-based thinning sensitivity
  # -------------------------------------------------------------------------
  # For each threshold, enumerate all largest feasible subsets satisfying
  # pairwise separation >= threshold. This avoids order-dependent greedy
  # deletion and retains the alternative solutions for later sensitivity.
  # A representative solution is chosen deterministically by the largest
  # minimum pairwise separation, then largest mean pairwise separation,
  # then enumeration order.
  subset_min <- function(idx) {
    if (length(idx) < 2L) return(NA_real_)
    x <- d[idx, idx, drop = FALSE]
    min(x[upper.tri(x)])
  }
  subset_mean <- function(idx) {
    if (length(idx) < 2L) return(NA_real_)
    x <- d[idx, idx, drop = FALSE]
    mean(x[upper.tri(x)])
  }
  possible_subsets <- function(threshold) {
    for (size in seq.int(n, 1L)) {
      sets <- combn(seq_len(n), size, simplify = FALSE)
      feasible <- vapply(sets, function(idx) {
        length(idx) == 1L || subset_min(idx) >= threshold
      }, logical(1))
      if (any(feasible)) return(sets[feasible])
    }
    stop("No feasible subset found.")
  }

  thinning_summary <- list()
  solutions_list <- list()
  membership_list <- list()

  for (threshold in c(0, thinning_km)) {
    condition <- if (threshold == 0) "one_per_climate_cell" else {
      paste0("min_", threshold, "_km")
    }
    sets <- if (threshold == 0) list(seq_len(n)) else possible_subsets(threshold)
    k <- length(sets[[1L]])
    mins <- vapply(sets, subset_min, numeric(1))
    means <- vapply(sets, subset_mean, numeric(1))
    # When only one record can be retained all distances are undefined.
    best <- if (k == 1L) 1L else order(-mins, -means)[1L]
    solution_ids <- sprintf("%s_%03d", condition, seq_along(sets))

    solutions_list[[condition]] <- data.frame(
      scenario = condition,
      threshold_km = threshold,
      solution_id = solution_ids,
      n_retained = k,
      min_pairwise_km = mins,
      mean_pairwise_km = means,
      retained_ids = vapply(sets, function(i) {
        paste(base$record_id[i], collapse = ";")
      }, character(1)),
      representative = seq_along(sets) == best,
      stringsAsFactors = FALSE
    )

    membership_list[[condition]] <- do.call(rbind, lapply(seq_along(sets), function(j) {
      data.frame(
        scenario = condition,
        solution_id = solution_ids[j],
        representative = j == best,
        record_id = base$record_id,
        retained = seq_len(n) %in% sets[[j]],
        stringsAsFactors = FALSE
      )
    }))

    thinning_summary[[condition]] <- data.frame(
      scenario = condition,
      minimum_distance_km = threshold,
      total_original_unique_cells = n,
      retained_records = k,
      removed_records = n - k,
      retained_percent = 100 * k / n,
      number_of_largest_feasible_subsets = length(sets),
      representative_min_pairwise_km = mins[best],
      stringsAsFactors = FALSE
    )
  }

  thinning_summary <- do.call(rbind, thinning_summary)
  solutions <- do.call(rbind, solutions_list)
  membership <- do.call(rbind, membership_list)

  # -------------------------------------------------------------------------
  # 16.5. Export diagnostics (coordinate files are for local analysis)
  # -------------------------------------------------------------------------
  write.csv(occ, file.path(output_dir, "16_occurrence_index.csv"), row.names = FALSE)
  write.csv(base, file.path(output_dir, "16_nearest_neighbour.csv"), row.names = FALSE)
  write.csv(pairwise, file.path(output_dir, "16_pairwise_distances_km.csv"), row.names = FALSE)
  write.csv(spatial_summary, file.path(output_dir, "16_spatial_summary.csv"), row.names = FALSE)
  write.csv(thinning_summary, file.path(output_dir, "16_thinning_summary.csv"), row.names = FALSE)
  write.csv(solutions, file.path(output_dir, "16_thinning_solutions.csv"), row.names = FALSE)
  write.csv(membership, file.path(output_dir, "16_thinning_membership.csv"), row.names = FALSE)

  # Diagnostic plot: distances rather than implying spatial independence.
  pdf(file.path(output_dir, "16_nearest_neighbour_distances.pdf"),
      width = 7, height = 4.5)
  o <- order(base$nearest_distance_km)
  par(mar = c(5, 4.5, 2, 1))
  barplot(base$nearest_distance_km[o], names.arg = base$record_id[o],
          col = "grey60", border = NA, las = 2,
          ylab = "Nearest-neighbour distance (km)",
          ylim = c(0, max(c(thinning_km, nn)) * 1.08))
  abline(h = thinning_km, lty = c(2, 3, 4), col = c("#0072B2", "#009E73", "#D55E00"))
  legend("topleft", legend = paste(thinning_km, "km"), lty = c(2, 3, 4),
         col = c("#0072B2", "#009E73", "#D55E00"), bty = "n")
  dev.off()

  cat("\nSPATIAL OCCURRENCE SUMMARY:\n")
  print(spatial_summary, row.names = FALSE)
  cat("\nNEAREST-NEIGHBOUR DISTANCES (km):\n")
  print(base[order(base$nearest_distance_km),
             c("record_id", "nearest_record", "nearest_distance_km")],
        row.names = FALSE)
  cat("\nTHINNING SENSITIVITY:\n")
  print(thinning_summary, row.names = FALSE)
  cat("\nCompleted. Results in:", output_dir, "\n")
  cat("Thinning distances are sensitivity scenarios, not proof of independence.\n")
})
