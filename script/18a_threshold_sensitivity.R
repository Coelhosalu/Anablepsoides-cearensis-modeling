# =============================================================================
# 18a | Selected-model P10 and climatic suitability verification
# =============================================================================
# Verify the full-precision P10 of the species-specific MaxEnt fit and the
# strict binary rule (prediction > P10). Independently reconcile the binary
# maps, continuous ensemble averages, climate-only transitions and persistent
# suitable areas (no dispersal) with the selected-model projections.
#
# INPUTS
#   Results/model_validation/17_full_model_reproduction.csv (17)
#   Results/future/ (current and 12 future individual predictions, six ensembles)
#   Results/suitability_change/ (binary maps and transition areas; 05)
# OUTPUTS (Results/model_configuration_sensitivity/threshold/)
#   18a_input_inventory.csv, 18a_thresholds.csv, 18a_current_suitability.csv,
#   18a_climatic_transitions.csv,
#   18a_persistent_suitability.csv, 18a_raster_audit.csv
# REQUIREMENTS: terra. Run from the repository root after scripts 05 and 17.
# =============================================================================

local({

  # -------------------------------------------------------------------------
  # 18A.1. Settings and reference inputs
  # -------------------------------------------------------------------------
  if (!requireNamespace("terra", quietly = TRUE)) stop("Install/load terra.")

  output_dir <- file.path("Results", "model_configuration_sensitivity", "threshold")
  reproduction_file <- file.path("Results", "model_validation",
                                 "17_full_model_reproduction.csv")
  current_file <- file.path("Results", "future", "current", "current.tif")
  binary_dir <- file.path("Results", "suitability_change", "binary")

  ensemble_tolerance <- 1e-6

  if (!file.exists(reproduction_file)) {
    stop("Run script 17 successfully first: missing ", reproduction_file)
  }
  reproduction <- read.csv(reproduction_file, check.names = FALSE)
  stopifnot(nrow(reproduction) == 1L,
            all(c("original_p10_enmeval_rule", "refit_p10_enmeval_rule",
                  "reproduction_passed") %in% names(reproduction)),
            isTRUE(as.logical(reproduction$reproduction_passed[1])))

  # Preserve full precision independently of the rounded numeric CSV fields.
  selected_p10 <- 0.73452246189117432
  stopifnot(
    abs(as.numeric(reproduction$original_p10_enmeval_rule[1]) - selected_p10) < 1e-14,
    abs(as.numeric(reproduction$refit_p10_enmeval_rule[1]) - selected_p10) < 1e-14
  )

  threshold_table <- data.frame(
    threshold_id = "selected_model_p10",
    threshold = selected_p10,
    threshold_full_precision = sprintf("%.17g", selected_p10),
    binary_rule = "prediction > threshold",
    origin = "Selected fitted MaxEnt model; training-derived P10",
    stringsAsFactors = FALSE
  )

  scenario <- data.frame(
    ssp = rep(c("245", "370", "585"), each = 2),
    year = rep(c("2041", "2081"), times = 3),
    period = rep(c("2041-2060", "2081-2100"), times = 3),
    stringsAsFactors = FALSE
  )
  scenario$id <- paste0("ssp", scenario$ssp, "_", scenario$year)

  ensemble_files <- c(
    "Results/future/ssp245/2041_new.grd",
    "Results/future/ssp245/2081_new.grd",
    "Results/future/ssp370/2041_new.grd",
    "Results/future/ssp370/2081_new.grd",
    "Results/future/ssp585/2041_new.grd",
    "Results/future/ssp585/2081_new.grd"
  )
  cnrm_files <- c(
    "Results/future/ssp245/ssp245.cnrm.2041.tif",
    "Results/future/ssp245/ssp245.cnrm.2081.tif",
    "Results/future/ssp370/ssp370.cnrm.2041.raw.tif",
    "Results/future/ssp370/ssp370.cnrm.2081.raw.raw.tif",
    "Results/future/ssp585/ssp585.cnrm.2041.raw.tif",
    "Results/future/ssp585/ssp585.cnrm.2081.raw.tif"
  )
  miroc_files <- c(
    "Results/future/ssp245/ssp245.miroc6.2041.tif",
    "Results/future/ssp245/ssp245.miroc6.2081.tif",
    "Results/future/ssp370/ssp370.miroc6.2041.raw.tif",
    "Results/future/ssp370/ssp370.miroc6.2081.raw.tif",
    "Results/future/ssp585/ssp585.miroc6.2041.raw.tif",
    "Results/future/ssp585/ssp585.miroc6.2081.raw.tif"
  )

  saved_current_binary <- file.path(binary_dir, "binary_current.tif")
  saved_future_binary <- file.path(binary_dir,
                                      paste0("binary_", scenario$id, ".tif"))

  inventory <- data.frame(
    role = c("current_continuous", "current_binary",
             rep(c("ensemble", "CNRM-ESM2-1", "MIROC6", "ensemble_binary"),
                 each = nrow(scenario))),
    id = c("current", "current", rep(scenario$id, 4)),
    path = c(current_file, saved_current_binary, ensemble_files, cnrm_files,
             miroc_files, saved_future_binary),
    stringsAsFactors = FALSE
  )
  inventory$exists <- file.exists(inventory$path)
  if (!all(inventory$exists)) {
    print(inventory[!inventory$exists, ], row.names = FALSE)
    stop("Required rasters missing. Check the audited script 05/11 paths.")
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(inventory, file.path(output_dir, "18a_input_inventory.csv"), row.names = FALSE)
  write.csv(threshold_table, file.path(output_dir, "18a_thresholds.csv"), row.names = FALSE)
  cat("\nTHRESHOLDS USED (full precision):\n")
  print(threshold_table, digits = 17, row.names = FALSE)

  # -------------------------------------------------------------------------
  # 18A.2. Common geographic domain and area weights
  # -------------------------------------------------------------------------
  current_r <- terra::rast(current_file)
  stopifnot(terra::nlyr(current_r) == 1L)
  current_all <- as.numeric(terra::values(current_r, mat = FALSE))
  valid <- is.finite(current_all)

  stopifnot(any(valid))
  current <- current_all[valid]
  stopifnot(all(current >= 0 & current <= 1))

  weights <- as.numeric(terra::values(
    terra::cellSize(current_r, unit = "km"), mat = FALSE
  ))[valid]
  stopifnot(length(weights) == length(current),
            all(is.finite(weights) & weights > 0))
  domain_area_km2 <- sum(weights)

  check_and_read <- function(path, binary = FALSE) {
    x <- terra::rast(path)
    if (terra::nlyr(x) != 1L ||
        !terra::compareGeom(x, current_r, stopOnError = FALSE)) {
      stop("Raster geometry differs from the current model: ", path)
    }
    z <- as.numeric(terra::values(x, mat = FALSE))
    if (!identical(is.finite(z), valid)) {
      stop("Valid-cell mask differs from the current model: ", path)
    }
    z <- z[valid]
    if (binary) {
      if (!all(z %in% c(0, 1))) stop("Invalid binary raster: ", path)
    } else {
      if (!all(z >= 0 & z <= 1)) stop("Invalid suitability range: ", path)
    }
    z
  }

  area <- function(mask) {
    stopifnot(length(mask) == length(weights), !anyNA(mask))
    sum(weights[mask])
  }
  pct <- function(num, denom) {
    if (denom > 0) 100 * num / denom else NA_real_
  }


  classify <- function(z) z > selected_p10
  current_binary <- classify(current)
  saved_current <- check_and_read(saved_current_binary, binary = TRUE) == 1
  stopifnot(identical(saved_current, current_binary))
  current_area <- area(current_binary)
  stopifnot(current_area > 0)
  current_summary <- data.frame(
    threshold_id = "selected_model_p10", threshold = selected_p10,
    domain_cells = length(current), domain_area_km2 = domain_area_km2,
    current_suitable_cells = sum(current_binary),
    current_suitable_km2 = current_area,
    percent_of_domain_suitable = pct(current_area, domain_area_km2),
    exactly_at_threshold_cells = sum(current == selected_p10),
    exactly_at_threshold_km2 = area(current == selected_p10)
  )

  # -------------------------------------------------------------------------
  # 18A.3. Ensemble transitions and no-dispersal persistence
  # -------------------------------------------------------------------------
  transition <- function(cb, fb) {
    now <- area(cb)
    future <- area(fb)
    gain <- area(!cb & fb)
    loss <- area(cb & !fb)
    stable <- area(cb & fb)

    stopifnot(isTRUE(all.equal(now, loss + stable, tolerance = 1e-10)),
              isTRUE(all.equal(future, gain + stable, tolerance = 1e-10)))
    c(current_suitable_km2 = now,
      future_suitable_km2 = future,
      gain_km2 = gain, loss_km2 = loss, stable_km2 = stable,
      gain_percent = pct(gain, now),
      loss_percent = pct(loss, now),
      stable_percent = pct(stable, now),
      net_balance_percent = pct(future - now, now))
  }

  trans_rows <- list()
  source_audits <- list()
  persistence <- list(all = current_binary, mid = current_binary, late = current_binary)

  for (i in seq_len(nrow(scenario))) {
    id <- scenario$id[i]
    z_ensemble <- check_and_read(ensemble_files[i])
    z_cnrm <- check_and_read(cnrm_files[i])
    z_miroc <- check_and_read(miroc_files[i])

    max_ensemble_diff <- max(abs(z_ensemble - (z_cnrm + z_miroc) / 2))
    stopifnot(max_ensemble_diff <= ensemble_tolerance)
    en <- classify(z_ensemble)
    saved <- check_and_read(saved_future_binary[i], binary = TRUE) == 1
    mismatches <- sum(saved != en)
    if (mismatches != 0L) stop("Binary classification mismatch: ", id)
    source_audits[[i]] <- data.frame(
      scenario = id, valid_cells = length(z_ensemble),
      ensemble_max_abs_difference = max_ensemble_diff,
      selected_binary_mismatch_cells = mismatches
    )

    trans_rows[[i]] <- cbind(
      data.frame(scenario = id, ssp = scenario$ssp[i],
                 period = scenario$period[i], model = "ensemble",
                 threshold_id = "selected_model_p10", threshold = selected_p10),
      as.data.frame(as.list(transition(current_binary, en)))
    )
    # Persistent areas are a subset of currently suitable cells.
    persistence$all <- persistence$all & en
    period_key <- if (scenario$year[i] == "2041") "mid" else "late"
    persistence[[period_key]] <- persistence[[period_key]] & en
  }
  transitions <- do.call(rbind, trans_rows)
  audit <- do.call(rbind, source_audits)
  persistent_areas <- vapply(persistence[c("all", "mid", "late")], area, numeric(1))
  persistent_summary <- data.frame(
    threshold_id = "selected_model_p10",
    period = c("all_six_projections", "2041-2060_all_ssps", "2081-2100_all_ssps"),
    persistent_km2 = unname(persistent_areas),
    percent_of_current_suitable = 100 * unname(persistent_areas) / current_area
  )

  # Reconcile the selected-P10 results with the script 05 CSV.
  source_table_file <- file.path("Results", "suitability_change", "tables",
                                 "climatic_transition_areas_km2.csv")
  stopifnot(file.exists(source_table_file))
  canonical <- read.csv(source_table_file)
  en_new <- transitions[transitions$model == "ensemble", , drop = FALSE]
  canonical <- canonical[match(en_new$scenario, canonical$model), , drop = FALSE]
  stopifnot(nrow(en_new) == 6L, !anyNA(canonical$model),
            identical(as.character(canonical$model), as.character(en_new$scenario)))
  for (field in c("current_suitable_km2", "future_suitable_km2",
                  "gain_km2", "loss_km2", "stable_km2")) {
    stopifnot(all(abs(en_new[[field]] - canonical[[field]]) <= 0.01))
  }
  cat("\nSelected-P10 ensemble results match script 05.\n")

  # -------------------------------------------------------------------------
  # 18A.4. Export verified metrics
  # -------------------------------------------------------------------------
  write.csv(current_summary, file.path(output_dir, "18a_current_suitability.csv"), row.names = FALSE)
  write.csv(transitions, file.path(output_dir, "18a_climatic_transitions.csv"), row.names = FALSE)
  write.csv(persistent_summary, file.path(output_dir, "18a_persistent_suitability.csv"), row.names = FALSE)
  write.csv(audit, file.path(output_dir, "18a_raster_audit.csv"), row.names = FALSE)

  cat("\nCURRENT SUITABILITY AT P10:\n")
  print(current_summary, row.names = FALSE)
  cat("\nENSEMBLE TRANSITIONS (CLIMATE ONLY):\n")
  print(transitions[transitions$model == "ensemble", ], row.names = FALSE)
  cat("\nPERSISTENT SUITABILITY:\n")
  print(persistent_summary, row.names = FALSE)
  cat("\nRASTER AUDIT:\n")
  print(audit, row.names = FALSE)

  cat("\nCompleted. Results in:", output_dir, "\n")
  cat("Climate-only comparisons; SLR and original maps were not recalculated.\n")
})
