# =============================================================================
# 15 | Model calibration and data provenance
# =============================================================================
# Summarize the candidate MaxEnt configurations, availability of finite AICc,
# selected calibration, occurrence and background records, and available
# validation-group metadata. Distinguish verified calibration information
# from information unavailable in the stored evaluation object.
#
# INPUTS
#   Results/future/current/current_mapi.nemo.csv, Opt_current.csv (script 03)
#   Results/future/current/current.tif, selected_model.rds (when available)
#   data/occurrences/occ_ce_total.csv
#   ENMeval object e.mx.l from script 03 (when available, for fitted-model and
#     partition metadata); occ_total and bg.ne from the calibration session
# OUTPUTS (Results/model_calibration_audit/)
#   15_occurrence_audit.csv, 15_candidate_model_audit.csv,
#   15_candidate_model_summary.csv, 15_original_selected_model.csv,
#   15_model_provenance.csv, 15_missing_configurations.csv
# REQUIREMENTS: ENMeval/dismo for model metadata; terra for the grid audit.
# Run from the repository root after script 03.
# =============================================================================

local({

  # -------------------------------------------------------------------------
  # 15.1. Input and output paths (from script 03)
  # -------------------------------------------------------------------------
  results_file <- file.path(
    "Results", "future", "current", "current_mapi.nemo.csv"
  )
  selected_file <- file.path(
    "Results", "future", "current", "Opt_current.csv"
  )
  occurrence_file <- file.path("data", "occurrences", "occ_ce_total.csv")
  current_file <- file.path("Results", "future", "current", "current.tif")
  selected_model_file <- file.path("Results", "future", "current", "selected_model.rds")
  output_dir <- file.path("Results", "model_calibration_audit")

  model_id <- "fc.L_rm.0.5"
  expected_fc <- c("L", "LQ", "H", "LQH")
  expected_rm <- seq(0.5, 4, by = 0.5)
  expected_grid <- expand.grid(
    fc = expected_fc, rm = expected_rm, stringsAsFactors = FALSE
  )

  get_session_object <- function(name) {
    get0(name, envir = .GlobalEnv, inherits = FALSE, ifnotfound = NULL)
  }

  read_slot <- function(x, name) {
    if (!is.null(x) && isS4(x) && name %in% methods::slotNames(x)) {
      return(methods::slot(x, name))
    }
    NULL
  }

  as_number <- function(x) suppressWarnings(as.numeric(as.character(x)))

  key <- function(x) {
    paste(trimws(as.character(x$fc)), as_number(x$rm), sep = "|")
  }

  validate_table <- function(x, source) {
    x <- as.data.frame(x, stringsAsFactors = FALSE)
    required <- c("fc", "rm", "AICc", "ncoef")
    if (!all(required %in% names(x))) {
      stop(source, " lacks columns: ",
           paste(setdiff(required, names(x)), collapse = ", "))
    }
    if (nrow(x) == 0L) stop("Empty evaluation table: ", source)
    x$fc <- trimws(as.character(x$fc))
    x$rm <- as_number(x$rm)
    # Keep missing or non-finite AICc values rather than dropping them.
    x$AICc <- as_number(x$AICc)
    x$ncoef <- as_number(x$ncoef)
    if (any(is.na(x$fc) | !nzchar(x$fc) | !is.finite(x$rm)) ||
        anyDuplicated(key(x))) {
      stop("Missing or duplicated configuration identifiers in ", source)
    }
    x
  }

  row_count <- function(x) {
    if (is.null(x) || is.null(dim(x))) return(NA_integer_)
    as.integer(nrow(x))
  }

  # -------------------------------------------------------------------------
  # 15.2. Read the calibration results and check consistency
  # -------------------------------------------------------------------------
  e <- get_session_object("e.mx.l")
  session_results <- NULL
  csv_results <- NULL

  if (!is.null(e)) {
    if (!requireNamespace("ENMeval", quietly = TRUE)) {
      stop("Install/load ENMeval to read the evaluation object e.mx.l.")
    }
    if (!methods::is(e, "ENMevaluation")) {
      stop("Object e.mx.l exists, but is not an ENMevaluation object.")
    }
    session_results <- validate_table(
      read_slot(e, "results"), "e.mx.l@results"
    )
  }

  if (file.exists(results_file)) {
    csv_results <- validate_table(
      read.csv(results_file, check.names = FALSE), results_file
    )
  }

  if (is.null(session_results) && is.null(csv_results)) {
    stop("Calibration results unavailable. Load e.mx.l or provide: ", results_file)
  }

  sources_match <- NA
  if (!is.null(session_results) && !is.null(csv_results)) {
    ks <- key(session_results)
    kc <- key(csv_results)
    if (!setequal(ks, kc)) {
      stop("Session and CSV contain different model configurations. ",
           "Use the CSV and object from the same calibration.")
    }
    csv_sorted <- csv_results[match(ks, kc), , drop = FALSE]
    common_metrics <- intersect(
      c("AICc", "ncoef", "delta.AICc", "auc.train", "auc.val.avg",
        "or.10p.avg", "or.mtp.avg", "cbi.val.avg"),
      intersect(names(session_results), names(csv_sorted))
    )
    sources_match <- all(vapply(common_metrics, function(v) {
      isTRUE(all.equal(as_number(session_results[[v]]),
                       as_number(csv_sorted[[v]]),
                       tolerance = 1e-8, check.attributes = FALSE))
    }, logical(1)))
    if (!sources_match) {
      stop("Session and CSV evaluation metrics differ. ",
           "Use the CSV and object from the same calibration.")
    }
  }

  if (!is.null(session_results)) {
    tab <- session_results
    result_source <- "e.mx.l@results"
    if (isTRUE(sources_match)) result_source <- "e.mx.l@results + matching CSV"
  } else {
    tab <- csv_results
    result_source <- results_file
    warning("CSV-only audit: training occurrence count and fitted model ",
            "identity cannot be verified from the ENMeval object.")
  }

  tab$expected_configuration <- key(tab) %in% key(expected_grid)
  tab$valid_AICc <- is.finite(tab$AICc)
  tab$delta_AICc_recomputed <- NA_real_
  tab$minimum_AICc <- FALSE

  if (any(tab$valid_AICc)) {
    min_aicc <- min(tab$AICc[tab$valid_AICc])
    tab$delta_AICc_recomputed[tab$valid_AICc] <-
      tab$AICc[tab$valid_AICc] - min_aicc
    tab$minimum_AICc[tab$valid_AICc] <-
      tab$AICc[tab$valid_AICc] == min_aicc
  }

  # -------------------------------------------------------------------------
  # 15.3. Occurrences, background and jackknife groups
  # -------------------------------------------------------------------------
  e_occs <- read_slot(e, "occs")
  e_bg <- read_slot(e, "bg")
  e_occ_grp <- read_slot(e, "occs.grp")

  # Session objects provide an additional record of the calibration inputs.
  session_occs <- get_session_object("occ_total")
  session_bg <- get_session_object("bg.ne")

  n_fit <- row_count(e_occs)
  n_background_fit <- row_count(e_bg)

  n_raw <- n_coord_complete <- n_coord_unique <- n_cells_unique <-
    n_outside_grid <- n_outside_valid_domain <- NA_integer_

  if (file.exists(occurrence_file)) {
    occ_raw <- read.csv(occurrence_file, header = TRUE, sep = ";")
    if (ncol(occ_raw) < 3L) stop("Unexpected occurrence CSV structure.")
    # Same coordinate columns as script 03.
    coord <- as.data.frame(lapply(occ_raw[, 2:3, drop = FALSE], as_number))
    n_raw <- nrow(coord)
    complete_xy <- is.finite(coord[[1]]) & is.finite(coord[[2]])
    xy <- as.matrix(coord[complete_xy, , drop = FALSE])
    n_coord_complete <- nrow(xy)
    n_coord_unique <- nrow(unique(xy))

    if (file.exists(current_file) && nrow(xy) > 0L) {
      if (requireNamespace("terra", quietly = TRUE)) {
        current <- terra::rast(current_file)
        stopifnot(terra::nlyr(current) == 1L)
        cells <- terra::cellFromXY(current, xy)
        values <- as.data.frame(terra::extract(current, xy))
        # A single-layer raster; the last column holds predicted suitability.
        pred <- values[[ncol(values)]]
        n_cells_unique <- length(unique(cells[!is.na(cells)]))
        n_outside_grid <- sum(is.na(cells))
        n_outside_valid_domain <- sum(!is.na(cells) & !is.finite(pred))
      } else {
        warning("terra unavailable: raster-cell audit skipped.")
      }
    }
  } else {
    warning("Occurrence CSV not found: ", occurrence_file)
  }

  n_groups <- if (length(e_occ_grp)) length(unique(e_occ_grp[!is.na(e_occ_grp)])) else NA_integer_
  group_sizes <- if (length(e_occ_grp)) {
    paste(as.integer(table(e_occ_grp)), collapse = ";")
  } else NA_character_

  occurrence_audit <- data.frame(
    metric = c("raw_occurrence_records",
               "complete_coordinate_records",
               "unique_coordinate_pairs",
               "unique_cells_within_current_raster_extent",
               "records_outside_current_raster_extent",
               "records_inside_extent_without_finite_suitability",
               "occ_total_rows_in_session",
               "occs_rows_in_ENMeval_object",
               "bg.ne_rows_in_session",
               "bg_rows_in_ENMeval_object",
               "occurrence_validation_groups"),
    value = c(n_raw, n_coord_complete, n_coord_unique, n_cells_unique,
              n_outside_grid, n_outside_valid_domain,
              row_count(session_occs), n_fit,
              row_count(session_bg), n_background_fit, n_groups),
    stringsAsFactors = FALSE
  )

  if (!is.na(n_fit) && !is.na(row_count(session_occs)) &&
      n_fit != row_count(session_occs)) {
    warning("occ_total and ENMeval occurrence counts differ.")
  }

  # -------------------------------------------------------------------------
  # 15.4. Diagnose availability of AICc and fitted model objects
  # -------------------------------------------------------------------------
  tab$aicc_n_minus_k_minus_1 <- NA_real_
  if (!is.na(n_fit)) tab$aicc_n_minus_k_minus_1 <- n_fit - tab$ncoef - 1

  tab$aicc_status <- ifelse(tab$valid_AICc, "finite",
                           "non-finite: cause not established")
  incompatible <- !tab$valid_AICc &
    !is.na(tab$aicc_n_minus_k_minus_1) &
    tab$aicc_n_minus_k_minus_1 <= 0
  tab$aicc_status[incompatible] <- "non-finite: n <= k + 1"

  tab$fitted_model_object_present <- NA
  fit_models <- read_slot(e, "models")
  if (!is.null(fit_models) && !is.null(names(fit_models)) &&
      "tune.args" %in% names(tab)) {
    tab$fitted_model_object_present <- vapply(
      as.character(tab$tune.args),
      function(id) !is.na(id) && id %in% names(fit_models) &&
        !is.null(fit_models[[id]]),
      logical(1)
    )
  }

  # Check original selected model from script 03, without fitting/predicting.
  tab$original_projection_configuration <- tab$fc == "L" & tab$rm == 0.5
  selected <- tab[tab$original_projection_configuration, , drop = FALSE]
  if (nrow(selected) != 1L) {
    warning("Expected exactly one L / RM 0.5 row; found ", nrow(selected))
  }

  opt_csv_match <- NA
  if (file.exists(selected_file)) {
    opt <- read.csv(selected_file, check.names = FALSE)
    if (all(c("fc", "rm") %in% names(opt))) {
      opt_csv_match <- nrow(opt) == 1L && key(opt)[1] == "L|0.5"
      if (isFALSE(opt_csv_match)) {
        warning("Opt_current.csv does not contain exclusively L / RM 0.5.")
      }
    }
  }

  selected_lambda_match <- NA
  original_fit <- if (!is.null(fit_models)) fit_models[[model_id]] else NULL
  selected_in_session <- if (file.exists(selected_model_file)) {
    if (!requireNamespace("dismo", quietly = TRUE)) stop("Install dismo to read the MaxEnt model.")
    readRDS(selected_model_file)
  } else get_session_object("selected_model")
  lambdas_original <- read_slot(original_fit, "lambdas")
  lambdas_session <- read_slot(selected_in_session, "lambdas")
  if (!is.null(lambdas_original) && !is.null(lambdas_session)) {
    selected_lambda_match <- identical(
      as.character(lambdas_original), as.character(lambdas_session)
    )
    if (isFALSE(selected_lambda_match)) {
      warning("The ENMeval model and the fitted projection model have different lambdas.")
    }
  }

  # -------------------------------------------------------------------------
  # 15.5. Summary across all model configurations and by feature class
  # -------------------------------------------------------------------------
  summarize <- function(x, fc) {
    classes <- if (fc == "ALL") expected_fc else fc
    predefined <- expected_grid[expected_grid$fc %in% classes, , drop = FALSE]
    data.frame(
      feature_class = fc,
      expected_configurations = nrow(predefined),
      result_rows = nrow(x),
      expected_configurations_with_results = sum(x$expected_configuration),
      expected_configurations_missing = sum(!key(predefined) %in% key(x)),
      unexpected_configurations = sum(!x$expected_configuration),
      finite_AICc = sum(x$valid_AICc),
      nonfinite_AICc = sum(!x$valid_AICc),
      invalid_AICc_n_le_k_plus_1 = sum(x$aicc_status == "non-finite: n <= k + 1"),
      fitted_model_objects_present = if (all(is.na(x$fitted_model_object_present))) {
        NA_integer_
      } else sum(x$fitted_model_object_present, na.rm = TRUE),
      minimum_AICc_models = sum(x$minimum_AICc),
      stringsAsFactors = FALSE
    )
  }

  summary <- do.call(rbind, c(
    list(summarize(tab, "ALL")),
    lapply(expected_fc, function(fc) summarize(tab[tab$fc == fc, , drop = FALSE], fc))
  ))
  if (any(!tab$expected_configuration) || !all(key(expected_grid) %in% key(tab))) {
    warning("The recovered table does not match the full planned 32-model grid.")
  }

  missing_grid <- expected_grid[!key(expected_grid) %in% key(tab), , drop = FALSE]

  scalar_slot <- function(name) {
    v <- read_slot(e, name)
    if (length(v) == 1L) as.character(v) else NA_character_
  }

  provenance <- data.frame(
    evaluation_source = result_source,
    algorithm = scalar_slot("algorithm"),
    partition_method = scalar_slot("partition.method"),
    calibration_doClamp = scalar_slot("doClamp"),
    session_csv_match = sources_match,
    verified_ENMeval_occurrences = n_fit,
    verified_ENMeval_background = n_background_fit,
    validation_group_sizes = group_sizes,
    original_projection_id = model_id,
    selected_configuration_has_finite_aicc =
      if (nrow(selected) == 1) selected$valid_AICc else NA,
    selected_configuration_is_min_aicc =
      if (nrow(selected) == 1) selected$minimum_AICc else NA,
    opt_current_csv_matches_config = opt_csv_match,
    selected_model_lambdas_match_ENMeval = selected_lambda_match,
    stringsAsFactors = FALSE
  )

  # -------------------------------------------------------------------------
  # 15.6. Export calibration and provenance tables
  # -------------------------------------------------------------------------
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(occurrence_audit, file.path(output_dir, "15_occurrence_audit.csv"), row.names = FALSE)
  write.csv(tab, file.path(output_dir, "15_candidate_model_audit.csv"), row.names = FALSE)
  write.csv(summary, file.path(output_dir, "15_candidate_model_summary.csv"), row.names = FALSE)
  write.csv(selected, file.path(output_dir, "15_original_selected_model.csv"), row.names = FALSE)
  write.csv(provenance, file.path(output_dir, "15_model_provenance.csv"), row.names = FALSE)
  write.csv(missing_grid, file.path(output_dir, "15_missing_configurations.csv"), row.names = FALSE)

  cat("\nOCCURRENCE AND BACKGROUND AUDIT:\n")
  print(occurrence_audit, row.names = FALSE)
  cat("\nCANDIDATE MODEL SUMMARY:\n")
  print(summary, row.names = FALSE)
  cat("\nORIGINAL SELECTED MODEL (L / RM 0.5):\n")
  cols <- intersect(c("fc", "rm", "ncoef", "AICc", "delta.AICc",
                      "auc.train", "auc.val.avg", "auc.val.sd",
                      "or.10p.avg", "or.mtp.avg", "cbi.val.avg",
                      "valid_AICc", "minimum_AICc"),
                    names(selected))
  print(selected[, cols, drop = FALSE], row.names = FALSE)
  cat("\nMODEL PROVENANCE:\n")
  print(provenance, row.names = FALSE)
  cat("\nCompleted. Results in:", output_dir, "\n")
  cat("NA means unavailable / not verified, not zero.\n")
  cat("This audit does not establish validation independence or model robustness.\n")
})
