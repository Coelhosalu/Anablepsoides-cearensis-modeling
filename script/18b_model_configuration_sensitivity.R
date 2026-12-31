# =============================================================================
# 18b | Model configuration and 5-km spatial thinning sensitivity
# =============================================================================
# Fit alternatives to the selected MaxEnt calibration using every finite-AICc
# configuration for current suitability and all maximum-retention 5-km subsets.
# Project a prespecified representative set under all future climates. Estimate
# transitions and GCM agreement using each fitted model's own training P10.
# Alternative configurations delimit sensitivity, not equally supported models.
#
# INPUTS
#   Results/future/current/selected_model.rds, current.tif (03)
#   Results/future/ (retained GCM projections and ensemble mean; 03)
#   Results/suitability_change/binary/ (05)
#   Results/model_calibration_audit/15_candidate_model_audit.csv (15)
#   Results/sampling_bias_assessment/16_occurrence_index.csv,
#     16_thinning_membership.csv (16)
#   Results/model_validation/17_full_model_reproduction.csv (17)
#   Results/discu/current/bio*.grd or data/worldclim_alt_present/*.tif
#   data/cmip6/ (12 retained future climate datasets)
# OUTPUTS (Results/model_configuration_sensitivity/configuration_exact/)
#   18b_model_design.csv, 18b_occurrence_match_audit.csv,
#   18b_current_model_sensitivity.csv, 18b_current_sensitivity_ranges.csv,
#   18b_future_model_sensitivity.csv, 18b_future_gcm_agreement.csv,
#   18b_future_ensemble_ranges.csv, 18b_future_reference_audit.csv;
#   fitted models and logs in fits_*/
# REQUIREMENTS: terra, dismo, ENMeval, maxent.jar. Run after 03, 05, 15-17.
# Current predictions are unclamped; future predictions use clamping.
# Average the two continuous GCM projections before thresholding the ensemble.
# =============================================================================

local({

  # -------------------------------------------------------------------------
  # 18B.1. Settings and inputs
  # -------------------------------------------------------------------------
  batch_size <- 50000L             # computational batch size
  score_tolerance <- 1e-6
  relative_environment_tolerance <- 1e-7
  p10_tol <- 1e-14 # CSV metadata comparison only

  output_dir <- file.path("Results", "model_configuration_sensitivity",
                          "configuration_exact")
  model_file <- file.path("Results", "future", "current", "selected_model.rds")
  candidate_file <- file.path("Results", "model_calibration_audit",
                              "15_candidate_model_audit.csv")
  occurrence_file <- file.path("Results", "sampling_bias_assessment",
                               "16_occurrence_index.csv")
  membership_file <- file.path("Results", "sampling_bias_assessment",
                               "16_thinning_membership.csv")
  threshold_file <- file.path("Results", "model_validation",
                              "17_full_model_reproduction.csv")
  current_file <- file.path("Results", "future", "current", "current.tif")

  for (p in c("terra", "dismo", "ENMeval")) {
    if (!requireNamespace(p, quietly = TRUE)) stop("Package needed: ", p)
  }
  required <- c(model_file, candidate_file, occurrence_file,
                membership_file, threshold_file, current_file)
  if (!all(file.exists(required))) {
    stop("Missing inputs:\n", paste(required[!file.exists(required)], collapse = "\n"))
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

  fit_dir <- tempfile("fits_", tmpdir = output_dir)
  dir.create(fit_dir, recursive = TRUE)

  original <- readRDS(model_file)
  stopifnot(methods::is(original, "MaxEnt"))
  occ <- as.data.frame(original@presence)
  bg <- as.data.frame(original@absence)
  predictor_names <- c("wc2.1_30s_bio_15", "wc2.1_30s_bio_16",
                       "wc2.1_30s_bio_18", "wc2.1_30s_bio_4",
                       "wc2.1_30s_bio_7")
  stopifnot(nrow(occ) >= 3L, nrow(bg) == 1000L,
            setequal(names(occ), predictor_names),
            setequal(names(bg), predictor_names))
  occ <- occ[, predictor_names, drop = FALSE]
  bg <- bg[, predictor_names, drop = FALSE]
  stopifnot(all(is.finite(as.matrix(occ))), all(is.finite(as.matrix(bg))))

  # The same ENMeval training-presence threshold rule as script 17.
  p10_fun <- getFromNamespace("calc.10p.trainThresh", "ENMeval")
  reproduction <- read.csv(threshold_file)
  stopifnot(nrow(reproduction) == 1L,
            isTRUE(as.logical(reproduction$reproduction_passed[1])))
  # Exact P10 used for all reference binary rasters (script 05).
  reference_p10 <- 0.73452246189117432
  stopifnot(abs(as.numeric(reproduction$original_p10_enmeval_rule[1]) - reference_p10) < p10_tol,
            abs(as.numeric(reproduction$refit_p10_enmeval_rule[1]) - reference_p10) < p10_tol)

  ref <- terra::rast(current_file)
  stopifnot(terra::nlyr(ref) == 1L)
  ref_all <- as.numeric(terra::values(ref, mat = FALSE))
  valid <- is.finite(ref_all)
  stopifnot(any(valid))
  ref_current <- ref_all[valid]
  weights <- as.numeric(terra::values(
    terra::cellSize(ref, unit = "km"), mat = FALSE
  ))[valid]
  stopifnot(all(is.finite(weights) & weights > 0))
  area <- function(mask) {
    stopifnot(length(mask) == length(weights), !anyNA(mask))
    sum(weights[mask])
  }
  pct <- function(a, b) if (b > 0) 100 * a / b else NA_real_
  auc_pb <- function(p, b) mean(vapply(p, function(z) {
    mean(b < z) + 0.5 * mean(b == z)
  }, numeric(1)))

  # -------------------------------------------------------------------------
  # 18B.2. Recover the exact environmental grid and match geographic records
  # -------------------------------------------------------------------------
  bio_ids <- c(15L, 16L, 18L, 4L, 7L)
  saved_bio <- file.path("Results", "discu", "current",
                         sprintf("bio%02d.grd", bio_ids))
  if (all(file.exists(saved_bio))) {
    current_paths <- saved_bio
  } else {
    files <- list.files(file.path("data", "worldclim_alt_present"),
                        pattern = "\\.tif$", full.names = TRUE, ignore.case = TRUE)
    current_paths <- vapply(bio_ids, function(b) {
      # The scientific identity is checked by the suffix in the actual name.
      pat <- paste0("_0?", b, "\\.tif$")
      f <- files[grepl(pat, basename(files), ignore.case = TRUE)]
      if (length(f) != 1L) {
        stop("Could not uniquely identify current BIO", b, ".")
      }
      f
    }, character(1))
  }

  read_environment <- function(x, label) {
    stopifnot(terra::nlyr(x) == 5L)
    if (!terra::compareGeom(x, ref, lyrs = FALSE, stopOnError = FALSE)) {
      x <- terra::crop(x, ref, snap = "near")
    }
    if (!terra::compareGeom(x, ref, lyrs = FALSE, stopOnError = FALSE)) {
      stop("Environmental grid does not match the original raster: ", label)
    }
    names(x) <- predictor_names
    m <- terra::values(x, mat = TRUE)
    z <- as.data.frame(m[valid, , drop = FALSE])
    names(z) <- predictor_names
    if (!all(is.finite(as.matrix(z)))) {
      stop("Missing/non-finite environment inside original domain: ", label)
    }
    list(raster = x, data = z)
  }

  current_env <- read_environment(terra::rast(current_paths), "current")
  current_data <- current_env$data

  # Match RDS occurrence rows to the geographical records from script 16.
  geo <- read.csv(occurrence_file, stringsAsFactors = FALSE)
  geo <- geo[geo$status == "retained", , drop = FALSE]
  stopifnot(nrow(geo) == nrow(occ), !anyDuplicated(geo$record_id))
  cells <- terra::cellFromXY(ref, as.matrix(geo[, c("long", "lat")]))
  domain_indices <- match(cells, which(valid))
  stopifnot(!anyNA(domain_indices), !anyDuplicated(domain_indices))
  extracted <- as.matrix(current_data[domain_indices, , drop = FALSE])
  stored <- as.matrix(occ)

  # Maximum relative numerical difference over the five predictor values.
  delta_env <- outer(seq_len(nrow(geo)), seq_len(nrow(occ)), Vectorize(function(i, j) {
    a <- extracted[i, ]
    b <- stored[j, ]
    max(abs(a - b) / pmax(1, abs(a), abs(b)))
  }))
  matches <- delta_env <= relative_environment_tolerance
  if (!all(rowSums(matches) == 1L) || !all(colSums(matches) == 1L)) {
    write.csv(delta_env, file.path(output_dir, "18b_occurrence_match_diagnostic.csv"))
    stop("Geographic records could not be matched unambiguously to RDS ",
         "training rows. Inspect the diagnostic; do not guess row order.")
  }
  geo_to_rds <- max.col(matches, ties.method = "first")
  match_audit <- data.frame(
    record_id = geo$record_id, training_row = geo_to_rds,
    max_relative_environment_difference =
      delta_env[cbind(seq_len(nrow(geo)), geo_to_rds)],
    stringsAsFactors = FALSE
  )
  write.csv(match_audit, file.path(output_dir, "18b_occurrence_match_audit.csv"),
            row.names = FALSE)
  cat("\nOCCURRENCE MATCH AUDIT:\n")
  print(match_audit, row.names = FALSE)

  # -------------------------------------------------------------------------
  # 18B.3. Define alternatives before examining prediction outcomes
  # -------------------------------------------------------------------------
  ca <- read.csv(candidate_file, check.names = FALSE)
  stopifnot(all(c("fc", "rm", "tune.args", "AICc", "ncoef", "auc.train",
                  "auc.val.avg", "or.10p.avg") %in% names(ca)))
  ca <- ca[is.finite(ca$AICc), , drop = FALSE]
  stopifnot(nrow(ca) > 0L, !anyDuplicated(ca$tune.args))
  ca <- ca[order(ca$AICc), , drop = FALSE]
  reference_id <- "fc.L_rm.0.5"
  stopifnot(ca$tune.args[1] == reference_id)

  config <- data.frame(
    model_id = ca$tune.args, family = "full_data_configuration",
    fc = ca$fc, rm = ca$rm, n_training = nrow(occ),
    original_AICc = ca$AICc,
    original_delta_AICc = ca$AICc - min(ca$AICc),
    original_ncoef = ca$ncoef,
    original_auc_train = ca$auc.train,
    original_auc_validation = ca$auc.val.avg,
    original_omission_p10 = ca$or.10p.avg,
    stringsAsFactors = FALSE
  )
  training_sets <- setNames(rep(list(seq_len(nrow(occ))), nrow(config)),
                            config$model_id)

  # All equally maximum-retention 5-km solutions (no performance-based choice).
  member <- read.csv(membership_file, stringsAsFactors = FALSE)
  member <- member[member$scenario == "min_5_km", , drop = FALSE]
  subset_ids <- unique(member$solution_id)
  stopifnot(length(subset_ids) > 0L)

  for (sid in subset_ids) {
    m <- member[member$solution_id == sid, , drop = FALSE]
    stopifnot(nrow(m) == nrow(geo), !anyDuplicated(m$record_id),
              setequal(m$record_id, geo$record_id))
    kept <- m$record_id[as.logical(m$retained)]
    idx <- sort(match_audit$training_row[match(kept, match_audit$record_id)])
    stopifnot(length(idx) >= 3L, !anyNA(idx), !anyDuplicated(idx))
    label <- paste0("thin5_", sid)
    training_sets[[label]] <- idx
    config <- rbind(config, data.frame(
      model_id = label, family = "thinned_5km", fc = "L", rm = 0.5,
      n_training = length(idx), original_AICc = NA_real_,
      original_delta_AICc = NA_real_, original_ncoef = NA_integer_,
      original_auc_train = NA_real_, original_auc_validation = NA_real_,
      original_omission_p10 = NA_real_, stringsAsFactors = FALSE
    ))
  }


  best_lq <- ca$tune.args[ca$fc == "LQ"][1]
  best_lq_regularized <- ca$tune.args[ca$fc == "LQ" & ca$rm >= 2][1]
  best_lqh <- ca$tune.args[ca$fc == "LQH"][1]
  representative_ids <- unique(c(
    reference_id, "fc.L_rm.1", "fc.L_rm.2", "fc.L_rm.4",
    best_lq, best_lq_regularized, best_lqh,
    config$model_id[config$family == "thinned_5km"]
  ))
  stopifnot(all(representative_ids %in% config$model_id))
  config$future_selected <- config$model_id %in% representative_ids

  write.csv(config, file.path(output_dir, "18b_model_design.csv"), row.names = FALSE)
  cat("\nMODEL SENSITIVITY DESIGN:\n")
  print(config[, c("model_id", "family", "fc", "rm", "n_training",
                   "original_delta_AICc", "future_selected")], row.names = FALSE)

  # -------------------------------------------------------------------------
  # 18B.4. Helpers for fitting and predicting
  # -------------------------------------------------------------------------
  fit_model <- function(fc, rm, indices, id) {
    args <- c("noremoveDuplicates", "noautofeature", paste0("betamultiplier=", rm))
    features <- c(L = "linear", Q = "quadratic", H = "hinge",
                  P = "product", T = "threshold")
    for (f in names(features)) {
      if (!grepl(f, fc, fixed = TRUE)) args <- c(args, paste0("no", features[f]))
    }
    folder <- file.path(fit_dir, id)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    x <- rbind(occ[indices, , drop = FALSE], bg)
    p <- c(rep(1, length(indices)), rep(0, nrow(bg)))
    mod <- dismo::maxent(x = x, p = p, args = args, path = folder)
    stopifnot(methods::is(mod, "MaxEnt"))
    mod
  }

  predict_batch <- function(mod, x, clamp = FALSE) {
    args <- c("outputformat=cloglog",
              if (clamp) "doclamp=true" else "doclamp=false")
    total <- nrow(x)
    stopifnot(total > 0L)
    p <- numeric(total)
    for (s in seq.int(1L, total, by = batch_size)) {
      idx <- s:min(s + batch_size - 1L, total)
      batch <- as.numeric(dismo::predict(
        mod, x[idx, , drop = FALSE], args = args
      ))
      stopifnot(length(batch) == length(idx))
      p[idx] <- batch
    }
    stopifnot(all(is.finite(p)), all(p >= 0 & p <= 1))
    p
  }

  ncoef <- function(mod) {
    parts <- strsplit(as.character(mod@lambdas), ",", fixed = TRUE)
    labels <- vapply(parts, function(x) trimws(x[1]), character(1))
    nuisance <- labels %in% c("linearPredictorNormalizer", "densityNormalizer",
                              "numBackgroundPoints", "entropy")
    coeff <- vapply(parts[!nuisance], function(x) {
      if (length(x) >= 2) suppressWarnings(as.numeric(trimws(x[2]))) else NA_real_
    }, numeric(1))
    if (anyNA(coeff)) stop("Could not parse model feature coefficients.")
    sum(coeff != 0)
  }

  binary <- function(p, threshold) p > threshold
  # Omission in ENMeval is defined with '<'; report exact ties separately.
  reference_binary <- binary(ref_current, reference_p10)
  # Require exact agreement with the stored reference map.
  saved_current <- terra::rast(file.path("Results", "suitability_change", "binary", "binary_current.tif"))
  stopifnot(terra::nlyr(saved_current) == 1L,
            terra::compareGeom(saved_current, ref, stopOnError = FALSE))
  saved_values <- as.numeric(terra::values(saved_current, mat = FALSE))
  stopifnot(identical(is.finite(saved_values), valid),
            all(saved_values[valid] %in% c(0, 1)),
            all((saved_values[valid] == 1) == reference_binary))

  # Verify reconstructed present environment and prediction method before
  # using the candidate models. Saved raster is float-rounded.
  original_current <- predict_batch(original, current_data, clamp = FALSE)
  current_diff <- max(abs(original_current - ref_current))
  cat("\nREFERENCE CURRENT PREDICTION AUDIT:", current_diff, "\n")
  if (current_diff > score_tolerance) {
    stop("Original model does not reproduce the saved current raster.")
  }
  # Reconstructed Java scores may differ by rounding at an exact threshold tie.
  # Use the validated reference raster for the binary classification.
  mismatch <- binary(original_current, reference_p10) != reference_binary
  if (any(mismatch & ref_current != reference_p10)) {
    stop("Reference current prediction differs away from exact P10 ties.")
  }

  models <- list()
  thresholds <- setNames(numeric(nrow(config)), config$model_id)
  current_masks <- list()
  rows <- list()

  # -------------------------------------------------------------------------
  # 18B.5. Fit alternatives and compare ALL current projections
  # -------------------------------------------------------------------------
  for (i in seq_len(nrow(config))) {
    id <- config$model_id[i]
    cat("\nCurrent-model sensitivity:", i, "of", nrow(config), id, "\n")
    idx <- training_sets[[id]]

    if (id == reference_id) {
      mod <- original
      p_current <- ref_current
    } else {
      mod <- fit_model(config$fc[i], config$rm[i], idx, id)
      p_current <- predict_batch(mod, current_data, clamp = FALSE)
      saveRDS(mod, file.path(fit_dir, paste0(id, ".rds")))
    }

    p_train <- predict_batch(mod, occ[idx, , drop = FALSE])
    p_bg <- predict_batch(mod, bg)
    threshold <- as.numeric(p10_fun(p_train))
    stopifnot(length(threshold) == 1L, is.finite(threshold),
              threshold >= 0, threshold <= 1)
    if (id == reference_id &&
        abs(threshold - reference_p10) > p10_tol) {
      stop("Original model P10 differs from script 17.")
    }
    # Use the exact training-derived reference threshold.
    if (id == reference_id) threshold <- reference_p10
    thresholds[id] <- threshold

    b <- binary(p_current, threshold)
    current_masks[[id]] <- b
    models[[id]] <- mod

    original_auc <- config$original_auc_train[i]
    auc_fit <- auc_pb(p_train, p_bg)
    k <- ncoef(mod)
    original_coef <- config$original_ncoef[i]
    auc_delta <- auc_fit - original_auc
    if ((!is.na(auc_delta) && abs(auc_delta) > score_tolerance) ||
        (!is.na(original_coef) && k != original_coef)) {
      warning("Candidate refit differs from original training diagnostics: ", id)
    }

    omitted_idx <- setdiff(seq_len(nrow(occ)), idx)
    p_removed <- if (length(omitted_idx)) {
      predict_batch(mod, occ[omitted_idx, , drop = FALSE])
    } else numeric(0)

    rows[[i]] <- cbind(config[i, , drop = FALSE], data.frame(
      model_p10 = threshold, fitted_ncoef = k,
      recalculated_auc_train_pb = auc_fit,
      auc_train_minus_original = auc_delta,
      ncoef_matches_original = if (is.na(original_coef)) NA else k == original_coef,
      training_omission_p10 = mean(p_train < threshold),
      n_training_ties_p10 = sum(p_train == threshold),
      n_spatially_excluded_records = length(p_removed),
      n_excluded_below_p10 = if (length(p_removed)) sum(p_removed < threshold) else NA_integer_,
      current_suitable_km2 = area(b),
      current_area_difference_km2 = area(b) - area(reference_binary),
      current_area_difference_percent = pct(area(b) - area(reference_binary),
                                             area(reference_binary)),
      current_jaccard_percent = pct(area(b & reference_binary),
                                     area(b | reference_binary)),
      continuous_mean_abs_difference = mean(abs(p_current - ref_current)),
      continuous_max_abs_difference = max(abs(p_current - ref_current)),
      exact_threshold_tie_cells = sum(p_current == threshold)
    ))
    write.csv(do.call(rbind, rows[seq_len(i)]),
              file.path(output_dir, "18b_current_model_sensitivity.csv"), row.names = FALSE)
  }

  current_summary <- do.call(rbind, rows)
  cat("\nCURRENT MODEL SENSITIVITY:\n")
  print(current_summary[, c("model_id", "family", "n_training", "model_p10",
                           "fitted_ncoef", "original_auc_validation",
                           "current_suitable_km2", "current_area_difference_percent",
                           "current_jaccard_percent", "continuous_mean_abs_difference")],
        row.names = FALSE)

  ## Do not interpret current models with high AICc as equally plausible.
  current_ranges <- do.call(rbind, lapply(split(current_summary, current_summary$family),
                                         function(z) {
    data.frame(family = z$family[1], n_models = nrow(z),
               p10_min = min(z$model_p10), p10_max = max(z$model_p10),
               suitable_min_km2 = min(z$current_suitable_km2),
               suitable_max_km2 = max(z$current_suitable_km2),
               jaccard_min_percent = min(z$current_jaccard_percent, na.rm = TRUE),
               jaccard_max_percent = max(z$current_jaccard_percent, na.rm = TRUE))
  }))
  write.csv(current_ranges, file.path(output_dir, "18b_current_sensitivity_ranges.csv"),
            row.names = FALSE)
  cat("\nCURRENT SENSITIVITY RANGES:\n")
  print(current_ranges, row.names = FALSE)

  # -------------------------------------------------------------------------
  # 18B.6. Future sensitivity: original clamped projections as reference
  # -------------------------------------------------------------------------
  {
    sc <- data.frame(
      ssp = rep(c("245", "370", "585"), each = 2),
      year = rep(c("2041", "2081"), 3),
      period = rep(c("2041-2060", "2081-2100"), 3),
      stringsAsFactors = FALSE
    )
    sc$id <- paste0("ssp", sc$ssp, "_", sc$year)
    ensemble_paths <- c(
      "Results/future/ssp245/2041_new.grd", "Results/future/ssp245/2081_new.grd",
      "Results/future/ssp370/2041_new.grd", "Results/future/ssp370/2081_new.grd",
      "Results/future/ssp585/2041_new.grd", "Results/future/ssp585/2081_new.grd"
    )
    cnrm_paths <- c(
      "Results/future/ssp245/ssp245.cnrm.2041.tif",
      "Results/future/ssp245/ssp245.cnrm.2081.tif",
      "Results/future/ssp370/ssp370.cnrm.2041.raw.tif",
      "Results/future/ssp370/ssp370.cnrm.2081.raw.raw.tif",
      "Results/future/ssp585/ssp585.cnrm.2041.raw.tif",
      "Results/future/ssp585/ssp585.cnrm.2081.raw.tif"
    )
    miroc_paths <- c(
      "Results/future/ssp245/ssp245.miroc6.2041.tif",
      "Results/future/ssp245/ssp245.miroc6.2081.tif",
      "Results/future/ssp370/ssp370.miroc6.2041.raw.tif",
      "Results/future/ssp370/ssp370.miroc6.2081.raw.tif",
      "Results/future/ssp585/ssp585.miroc6.2041.raw.tif",
      "Results/future/ssp585/ssp585.miroc6.2081.raw.tif"
    )

    read_original <- function(path) {
      stopifnot(file.exists(path))
      r <- terra::rast(path)
      stopifnot(terra::nlyr(r) == 1L,
                terra::compareGeom(r, ref, stopOnError = FALSE))
      z <- as.numeric(terra::values(r, mat = FALSE))
      stopifnot(identical(is.finite(z), valid))
      z[valid]
    }

    future_data <- function(gcm, ssp, period) {
      folder <- file.path("data", "cmip6",
                           paste0("wc2.1_30s_bioc_", gcm, "_ssp", ssp, "_", period))
      f <- list.files(folder, pattern = "\\.tif$", full.names = TRUE, ignore.case = TRUE)
      if (length(f) != 1L) stop("Expected one 19-band GeoTIFF in ", folder)
      r <- terra::rast(f)
      stopifnot(terra::nlyr(r) == 19L)
      read_environment(r[[bio_ids]], paste(gcm, ssp, period))$data
    }

    transition <- function(cb, fb) {
      now <- area(cb); fut <- area(fb)
      gain <- area(!cb & fb); loss <- area(cb & !fb); stable <- area(cb & fb)
      stopifnot(isTRUE(all.equal(now, loss + stable, tolerance = 1e-10)),
                isTRUE(all.equal(fut, gain + stable, tolerance = 1e-10)))
      c(current_suitable_km2 = now, future_suitable_km2 = fut,
        gain_km2 = gain, loss_km2 = loss, stable_km2 = stable,
        stable_percent = pct(stable, now),
        net_balance_percent = pct(fut - now, now))
    }

    future_ids <- config$model_id[config$future_selected]
    frows <- list(); grow <- list(); audits <- list()
    for (i in seq_len(nrow(sc))) {
      id_scenario <- sc$id[i]
      cat("\nFuture scenario:", id_scenario, "\n")
      cn_data <- future_data("CNRM-ESM2-1", sc$ssp[i], sc$period[i])
      mi_data <- future_data("MIROC6", sc$ssp[i], sc$period[i])
      original_cn <- read_original(cnrm_paths[i])
      original_mi <- read_original(miroc_paths[i])
      original_en <- read_original(ensemble_paths[i])

      # Confirm both future input layers and the clamped prediction method
      # against stored ORIGINAL rasters before predicting alternative fits.
      audit_cn <- max(abs(predict_batch(original, cn_data, clamp = TRUE) - original_cn))
      audit_mi <- max(abs(predict_batch(original, mi_data, clamp = TRUE) - original_mi))
      audit_en <- max(abs((original_cn + original_mi) / 2 - original_en))
      saved_en <- terra::rast(file.path("Results", "suitability_change", "binary",
                                     paste0("binary_", id_scenario, ".tif")))
      stopifnot(terra::nlyr(saved_en) == 1L,
                terra::compareGeom(saved_en, ref, stopOnError = FALSE))
      saved <- as.numeric(terra::values(saved_en, mat = FALSE))
      stopifnot(identical(is.finite(saved), valid),
                all(saved[valid] %in% c(0, 1)),
                all((saved[valid] == 1) == binary(original_en, reference_p10)))
      audits[[i]] <- data.frame(scenario = id_scenario,
                                cnrm_max_abs_difference = audit_cn,
                                miroc_max_abs_difference = audit_mi,
                                ensemble_max_abs_difference = audit_en)
      write.csv(do.call(rbind, audits[seq_len(i)]),
                file.path(output_dir, "18b_future_reference_audit.csv"), row.names = FALSE)
      if (max(audit_cn, audit_mi, audit_en) > score_tolerance) {
        stop("Reference future prediction mismatch: ", id_scenario,
             ". Check audited climate layer and clamping settings.")
      }

      for (id in future_ids) {
        cat("  ", id, "\n", sep = "")
        info <- config[config$model_id == id, ]
        t <- thresholds[id]
        cb <- current_masks[[id]]

        if (id == reference_id) {
          # Use the validated stored reference predictions (script 05).
          cn <- original_cn; mi <- original_mi; en <- original_en
        } else {
          cn <- predict_batch(models[[id]], cn_data, clamp = TRUE)
          mi <- predict_batch(models[[id]], mi_data, clamp = TRUE)
          # Average continuous predictions first, then apply each model's P10.
          en <- (cn + mi) / 2
        }
        pred <- list("CNRM-ESM2-1" = cn, MIROC6 = mi, ensemble = en)
        original_scores <- list("CNRM-ESM2-1" = original_cn,
                                MIROC6 = original_mi, ensemble = original_en)
        for (g in names(pred)) {
          fb <- binary(pred[[g]], t)
          rb <- binary(original_scores[[g]], reference_p10)
          frows[[length(frows) + 1L]] <- cbind(
            data.frame(model_id = id, family = info$family,
                       scenario = id_scenario, ssp = sc$ssp[i], period = sc$period[i],
                       gcm = g, training_n = info$n_training, model_p10 = t,
                       original_delta_AICc = info$original_delta_AICc),
            as.data.frame(as.list(transition(cb, fb))),
            data.frame(
              jaccard_to_reference_percent = pct(area(fb & rb), area(fb | rb)),
              continuous_mean_abs_difference = mean(abs(pred[[g]] - original_scores[[g]]))
            )
          )
        }

        bc <- binary(cn, t); bm <- binary(mi, t); be <- binary(en, t)
        grow[[length(grow) + 1L]] <- data.frame(
          model_id = id, family = info$family, scenario = id_scenario,
          gcm_jaccard_percent = pct(area(bc & bm), area(bc | bm)),
          ensemble_supported_by_both_percent = pct(area(be & bc & bm), area(be))
        )
      }

      # Save completed scenarios progressively.
      future_summary <- do.call(rbind, frows)
      write.csv(future_summary, file.path(output_dir, "18b_future_model_sensitivity.csv"),
                row.names = FALSE)
      write.csv(do.call(rbind, grow), file.path(output_dir, "18b_future_gcm_agreement.csv"),
                row.names = FALSE)
      rm(cn_data, mi_data)
      invisible(gc())
    }

    ens <- future_summary[future_summary$gcm == "ensemble", , drop = FALSE]
    # Separate configuration changes from spatial-thinning changes.
    future_ranges <- do.call(rbind, lapply(
      split(ens, list(ens$scenario, ens$family), drop = TRUE), function(z) {
        data.frame(
          scenario = z$scenario[1], family = z$family[1], n_models = nrow(z),
          future_min_km2 = min(z$future_suitable_km2),
          future_max_km2 = max(z$future_suitable_km2),
          net_min_percent = if (all(is.na(z$net_balance_percent))) NA_real_
            else min(z$net_balance_percent, na.rm = TRUE),
          net_max_percent = if (all(is.na(z$net_balance_percent))) NA_real_
            else max(z$net_balance_percent, na.rm = TRUE),
          stable_min_km2 = min(z$stable_km2),
          stable_max_km2 = max(z$stable_km2),
          gain_min_km2 = min(z$gain_km2),
          gain_max_km2 = max(z$gain_km2)
        )
      }))
    write.csv(future_ranges, file.path(output_dir, "18b_future_ensemble_ranges.csv"),
              row.names = FALSE)

    cat("\nREFERENCE FUTURE PREDICTION AUDIT:\n")
    print(do.call(rbind, audits), row.names = FALSE)
    cat("\nREFERENCE ENSEMBLE TRANSITIONS:\n")
    print(ens[ens$model_id == reference_id,
              c("scenario", "current_suitable_km2", "future_suitable_km2",
                "gain_km2", "loss_km2", "stable_km2", "net_balance_percent")],
          row.names = FALSE)
    cat("\nFUTURE ENSEMBLE SENSITIVITY RANGES:\n")
    print(future_ranges, row.names = FALSE)
  }

  writeLines(c(
    capture.output(sessionInfo()), "",

    "Future scope: prespecified representative configurations",

    paste("Reference P10:", sprintf("%.17g", reference_p10)),
    paste("Numerical score tolerance:", score_tolerance),
    paste("Relative matching tolerance:", relative_environment_tolerance),
    paste("Future prediction: clamped; current: unclamped; rule: score > model P10"),
    paste("Present predictor sources:", paste(current_paths, collapse = "; "))
  ), file.path(fit_dir, "session_info.txt"))

  cat("\nCompleted. Results in:", output_dir, "\n")
  cat("Alternative fitted models and logs in:", fit_dir, "\n")
  cat("All outputs are sensitivity diagnostics; not a new model-selection exercise.\n")
  cat("No original calibration outputs or binary rasters were modified.\n")
})
