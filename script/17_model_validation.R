# =============================================================================
# 17 | Leave-one-out validation of the selected MaxEnt model
# =============================================================================
# Refit the selected species-specific calibration (linear features, RM 0.5)
# and verify prediction agreement with the stored model. Reconstruct
# leave-one-out validation using fixed model settings and background.
# Report presence-background AUC and fold-specific MTP/P10 omission rates.
#
# INPUTS
#   Results/future/current/selected_model.rds, current_mapi.nemo.csv (03)
# OUTPUTS (Results/model_validation/)
#   17_input_audit.csv, 17_full_model_reproduction.csv,
#   17_jackknife_fold_results.csv, 17_jackknife_background_scores.csv,
#   17_jackknife_training_scores.csv, 17_jackknife_summary.csv,
#   17_original_validation_comparison.csv, fitted models and Java logs
# Background points are not verified absences; jackknife folds overlap.
# =============================================================================

local({

  # -------------------------------------------------------------------------
  # 17.1. Settings and recover the saved MaxEnt model
  # -------------------------------------------------------------------------
  original_rds <- file.path("Results", "future", "current", "selected_model.rds")
  enmeval_csv <- file.path("Results", "future", "current", "current_mapi.nemo.csv")
  output_dir <- file.path("Results", "model_validation")

  n_background_requested <- 1000L
  expected_predictors <- c(
    "wc2.1_30s_bio_15", "wc2.1_30s_bio_16", "wc2.1_30s_bio_18",
    "wc2.1_30s_bio_4", "wc2.1_30s_bio_7"
  )
  reproduction_tolerance <- 1e-6

  if (!requireNamespace("dismo", quietly = TRUE)) {
    stop("Install dismo and configure maxent.jar.")
  }
  if (!requireNamespace("ENMeval", quietly = TRUE)) {
    stop("ENMeval is needed for its original 10-percent training threshold rule.")
  }
  if (!file.exists(original_rds)) stop("Missing saved model: ", original_rds)
  original <- readRDS(original_rds)
  stopifnot(methods::is(original, "MaxEnt"))

  occ <- as.data.frame(original@presence)
  bg <- as.data.frame(original@absence)

  stopifnot(nrow(occ) >= 3L, nrow(bg) == n_background_requested)
  stopifnot(setequal(names(occ), expected_predictors),
            setequal(names(bg), expected_predictors))

  # Preserve predictor order in the original model's presence table.
  bg <- bg[, names(occ), drop = FALSE]
  stopifnot(all(vapply(occ, is.numeric, logical(1))),
            all(vapply(bg, is.numeric, logical(1))),
            all(is.finite(as.matrix(occ))),
            all(is.finite(as.matrix(bg))))

  # These are IDs of rows in the MaxEnt environmental data object, not
  # geographic OCC IDs from script 16.
  presence_id <- sprintf("P%02d", seq_len(nrow(occ)))

  stat <- function(model, name) {
    x <- model@results
    i <- match(name, rownames(x))
    if (is.na(i)) NA_real_ else as.numeric(x[i, 1])
  }

  input_audit <- data.frame(
    training_presences_reported = stat(original, "X.Training.samples"),
    training_presences_stored = nrow(occ),
    input_background_stored = nrow(bg),
    java_background_reported = stat(original, "X.Background.points"),
    original_reported_training_auc = stat(original, "Training.AUC"),
    original_reported_p10 = stat(original, "X10.percentile.training.presence.Cloglog.threshold"),
    feature_class = "L",
    regularization_multiplier = 0.5,
    validation_clamping = FALSE,
    stringsAsFactors = FALSE
  )
  if (!is.na(input_audit$training_presences_reported)) {
    stopifnot(input_audit$training_presences_reported == nrow(occ))
  }

  # Original ENMeval maxent.jar settings for L, RM 0.5:
  fit_args <- c(
    "noremoveDuplicates", "noautofeature", "noquadratic", "nohinge",
    "noproduct", "nothreshold", "betamultiplier=0.5"
  )
  # Original script 03 used doClamp = FALSE for ENMeval. Keep that mode
  prediction_args <- c("outputformat=cloglog", "doclamp=false")

  # Derive ENMeval P10 separately from the training data of each fold.
  p10_fun <- getFromNamespace(
    "calc.10p.trainThresh",
    "ENMeval"
  )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

  # Separate folders for fits; never write into original model directory.
  fit_dir <- tempfile(pattern = "jackknife_fits_", tmpdir = output_dir)
  dir.create(fit_dir, recursive = TRUE)
  write.csv(input_audit, file.path(output_dir, "17_input_audit.csv"), row.names = FALSE)
  cat("\nORIGINAL MODEL INPUT AUDIT:\n")
  print(input_audit, row.names = FALSE)

  # Record the software versions and explicit settings.
  writeLines(c(
    capture.output(sessionInfo()),
    "",
    paste("dismo:", as.character(utils::packageVersion("dismo"))),
    paste("ENMeval:", as.character(utils::packageVersion("ENMeval"))),
    paste("Training arguments:", paste(fit_args, collapse = "; ")),
    paste("Prediction arguments:", paste(prediction_args, collapse = "; ")),
    paste("Prediction reproduction tolerance:", reproduction_tolerance)
  ), file.path(fit_dir, "session_info.txt"))

  # -------------------------------------------------------------------------
  # 17.2. Fit and prediction helpers
  # -------------------------------------------------------------------------
  fit_maxent <- function(train_indices, subdir) {
    x <- rbind(occ[train_indices, , drop = FALSE], bg)
    labels <- c(rep(1, length(train_indices)), rep(0, nrow(bg)))
    folder <- file.path(fit_dir, subdir)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    mod <- dismo::maxent(x = x, p = labels, args = fit_args, path = folder)
    stopifnot(methods::is(mod, "MaxEnt"))
    n_reported <- stat(mod, "X.Training.samples")
    if (!is.na(n_reported)) stopifnot(n_reported == length(train_indices))
    mod
  }

  predict_scores <- function(model, newdata) {
    p <- as.numeric(dismo::predict(model, newdata, args = prediction_args))
    stopifnot(length(p) == nrow(newdata),
              all(is.finite(p)), all(p >= 0 & p <= 1))
    p
  }

  auc_pb <- function(p, b) {
    stopifnot(length(p) > 0L, length(b) > 0L)
    mean(vapply(p, function(z) {
      mean(b < z) + 0.5 * mean(b == z)
    }, numeric(1)))
  }

  # -------------------------------------------------------------------------
  # 17.3. Reproduce the original full fit before jackknife
  # -------------------------------------------------------------------------
  cat("\nRefitting L/RM 0.5 on all ", nrow(occ), " presences...\n", sep = "")
  full_refit <- fit_maxent(seq_len(nrow(occ)), "full_model_check")
  original_occ_score <- predict_scores(original, occ)
  original_bg_score <- predict_scores(original, bg)
  refit_occ_score <- predict_scores(full_refit, occ)
  refit_bg_score <- predict_scores(full_refit, bg)

  diff_score <- abs(c(original_occ_score - refit_occ_score,
                      original_bg_score - refit_bg_score))

  full_fit_audit <- data.frame(
    original_reported_auc = stat(original, "Training.AUC"),
    refit_reported_auc = stat(full_refit, "Training.AUC"),
    original_recomputed_auc_pb = auc_pb(original_occ_score, original_bg_score),
    refit_recomputed_auc_pb = auc_pb(refit_occ_score, refit_bg_score),
    original_reported_p10 = stat(original, "X10.percentile.training.presence.Cloglog.threshold"),
    refit_reported_p10 = stat(full_refit, "X10.percentile.training.presence.Cloglog.threshold"),
    original_p10_enmeval_rule = as.numeric(p10_fun(original_occ_score)),
    refit_p10_enmeval_rule = as.numeric(p10_fun(refit_occ_score)),
    original_p10_full_precision = sprintf("%.17g", as.numeric(p10_fun(original_occ_score))),
    refit_p10_full_precision = sprintf("%.17g", as.numeric(p10_fun(refit_occ_score))),
    identical_lambda_text = identical(as.character(original@lambdas),
                                      as.character(full_refit@lambdas)),
    max_abs_prediction_difference = max(diff_score),
    mean_abs_prediction_difference = mean(diff_score),
    reproduction_tolerance = reproduction_tolerance,
    reproduction_passed = max(diff_score) <= reproduction_tolerance
  )
  write.csv(full_fit_audit, file.path(output_dir, "17_full_model_reproduction.csv"),
            row.names = FALSE)
  cat("\nFULL MODEL REPRODUCTION AUDIT:\n")
  print(full_fit_audit, row.names = FALSE)

  if (!full_fit_audit$reproduction_passed) {
    stop("Full-model prediction check failed; do not interpret new jackknife ",
         "results as a reproduction of the original settings. ",
         "Inspect 17_full_model_reproduction.csv before proceeding.")
  }

  # -------------------------------------------------------------------------
  # 17.4. Jackknife: one withheld presence at a time
  # -------------------------------------------------------------------------
  n <- nrow(occ)
  fold_rows <- vector("list", n)
  bg_scores <- vector("list", n)
  train_scores <- vector("list", n)

  for (i in seq_len(n)) {
    train_idx <- setdiff(seq_len(n), i)
    id <- presence_id[i]
    cat("Jackknife fold", i, "of", n, "- withheld", id, "\n")

    m <- fit_maxent(train_idx, paste0("fold_", id))
    p_train <- predict_scores(m, occ[train_idx, , drop = FALSE])
    p_test <- predict_scores(m, occ[i, , drop = FALSE])
    p_bg <- predict_scores(m, bg)

    # MTP/P10 are calculated only from training presences within this fold.
    thr_mtp <- min(p_train)
    thr_p10 <- as.numeric(p10_fun(p_train))
    stopifnot(length(thr_p10) == 1L, is.finite(thr_p10),
              thr_p10 >= thr_mtp, thr_p10 <= max(p_train))

    train_auc <- auc_pb(p_train, p_bg)
    test_auc <- auc_pb(p_test, p_bg)

    fold_rows[[i]] <- data.frame(
      fold = i,
      withheld_id = id,
      n_train = length(train_idx),
      n_test = 1L,
      n_background = nrow(bg),
      test_cloglog = p_test,
      threshold_mtp = thr_mtp,
      threshold_p10 = thr_p10,
      auc_train_pb = train_auc,
      auc_validation_pb = test_auc,
      auc_difference_signed = train_auc - test_auc,
      auc_difference_absolute = abs(train_auc - test_auc),
      omitted_mtp = as.integer(p_test < thr_mtp),
      omitted_p10 = as.integer(p_test < thr_p10),
      tie_mtp = p_test == thr_mtp,
      tie_p10 = p_test == thr_p10,
      stringsAsFactors = FALSE
    )

    bg_scores[[i]] <- data.frame(fold = i, background_id = seq_len(nrow(bg)),
                                cloglog = p_bg)
    train_scores[[i]] <- data.frame(fold = i, presence_id = presence_id[train_idx],
                                   cloglog = p_train)
  }

  folds <- do.call(rbind, fold_rows)
  bg_pool <- do.call(rbind, bg_scores)
  train_pool <- do.call(rbind, train_scores)
  stopifnot(nrow(folds) == n,
            !anyDuplicated(folds$withheld_id),
            nrow(bg_pool) == n * nrow(bg),
            all(folds$omitted_p10 >= folds$omitted_mtp))

  write.csv(folds, file.path(output_dir, "17_jackknife_fold_results.csv"), row.names = FALSE)
  write.csv(bg_pool, file.path(output_dir, "17_jackknife_background_scores.csv"), row.names = FALSE)
  write.csv(train_pool, file.path(output_dir, "17_jackknife_training_scores.csv"), row.names = FALSE)

  validation_summary <- data.frame(
    n_folds = n,
    n_withheld_presences = nrow(folds),
    unique_input_background_rows = nrow(bg),
    pooled_background_predictions = nrow(bg_pool),
    mean_validation_auc_pb = mean(folds$auc_validation_pb),
    sd_validation_auc_pb = stats::sd(folds$auc_validation_pb),
    min_validation_auc_pb = min(folds$auc_validation_pb),
    max_validation_auc_pb = max(folds$auc_validation_pb),
    mean_training_auc_pb = mean(folds$auc_train_pb),
    mean_auc_difference_signed = mean(folds$auc_difference_signed),
    mean_auc_difference_absolute = mean(folds$auc_difference_absolute),
    n_omitted_mtp = sum(folds$omitted_mtp),
    omission_mtp = mean(folds$omitted_mtp),
    sd_mtp_binary_fold_flags = stats::sd(folds$omitted_mtp),
    n_omitted_p10 = sum(folds$omitted_p10),
    omission_p10 = mean(folds$omitted_p10),
    sd_p10_binary_fold_flags = stats::sd(folds$omitted_p10)
  )

  # The dispersion is descriptive, not a standard error or independent CI:
  # jackknife fits overlap and use the same background.
  write.csv(validation_summary, file.path(output_dir, "17_jackknife_summary.csv"),
            row.names = FALSE)

  # -------------------------------------------------------------------------
  # 17.5. Compare reconstructed jackknife metrics to original ENMeval
  # -------------------------------------------------------------------------
  original_metrics <- c("auc.val.avg", "auc.val.sd", "or.mtp.avg",
                        "or.mtp.sd", "or.10p.avg", "or.10p.sd")
  new_metrics <- c(mean(folds$auc_validation_pb), stats::sd(folds$auc_validation_pb),
                   mean(folds$omitted_mtp), stats::sd(folds$omitted_mtp),
                   mean(folds$omitted_p10), stats::sd(folds$omitted_p10))
  old_metrics <- rep(NA_real_, length(original_metrics))

  if (file.exists(enmeval_csv)) {
    previous <- read.csv(enmeval_csv, check.names = FALSE)
    previous <- previous[previous$fc == "L" & previous$rm == 0.5, , drop = FALSE]
    if (nrow(previous) != 1L) {
      warning("Could not identify exactly one original L/RM 0.5 result row.")
    } else {
      old_metrics <- vapply(original_metrics, function(metric) {
        if (metric %in% names(previous)) as.numeric(previous[[metric]][1])
        else NA_real_
      }, numeric(1))
    }
  }

  metric_comparison <- data.frame(
    metric = original_metrics,
    ENMeval_original = old_metrics,
    reconstructed = new_metrics,
    difference = new_metrics - old_metrics,
    stringsAsFactors = FALSE
  )
  write.csv(metric_comparison, file.path(output_dir, "17_original_validation_comparison.csv"),
            row.names = FALSE)

  cat("\nJACKKNIFE FOLD RESULTS:\n")
  print(folds, row.names = FALSE)
  cat("\nJACKKNIFE VALIDATION SUMMARY:\n")
  print(validation_summary, row.names = FALSE)
  cat("\nCOMPARISON WITH ORIGINAL ENMEVAL:\n")
  print(metric_comparison, row.names = FALSE)
  cat("\nCompleted. Results in:", output_dir, "\n")
  cat("MaxEnt validation models and logs in:", fit_dir, "\n")
  cat("Model configuration was fixed, not reselected inside each fold.\n")
  cat("Presence-background validation is not spatially independent or based on true absences.\n")
})
