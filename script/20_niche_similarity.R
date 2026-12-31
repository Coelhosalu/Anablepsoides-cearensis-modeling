# =============================================================================
# 20 | Climatic niche overlap, equivalency and similarity
# =============================================================================
# Quantify pairwise climatic niche overlap (Schoener's D) among the three
# species included in the species-cluster models using PCA-env
# (Broennimann et al., 2012; Warren et al., 2008). Compare species-specific
# environmental backgrounds with a shared regional background descriptively.
# Perform equivalency and directional similarity tests (999 permutations),
# with Holm adjustment within each test family. Small samples limit inference.
#
# INPUTS
#   data/occurrences/occ_ce_total.csv, occ_anablepsoides_total.csv
#   data/worldclim_alt_present/ (five WorldClim 2.1 predictors)
#   data/shapefiles/nordeste.shp, feow_hydrosheds.shp
# OUTPUTS (Results/niche_similarity/)
#   20_occurrence_audit.csv, 20_occurrence_summary.csv,
#   20_approved_reference_areas.csv, 20_background_summary.csv,
#   20_pca_variance.csv, 20_pca_loadings.csv, 20_pca_niche_space.pdf,
#   20_niche_overlap.csv, 20_randomization_summary.csv,
#   20_randomization_null_distributions.csv, 20_niche_analysis.rds,
#   20_run_summary.csv and associated input-validation tables
# REQUIREMENTS: terra, ecospat. Run from the repository root.
# =============================================================================

# 1. Settings ---------------------------------------------------------------
root_20 <- "."
occ_dir_20 <- file.path(root_20, "data", "occurrences")
env_dir_20 <- file.path(root_20, "data", "worldclim_alt_present")
shp_dir_20 <- file.path(root_20, "data", "shapefiles")
output_dir_20 <- file.path(root_20, "Results", "niche_similarity")

focal_file_20 <- file.path(occ_dir_20, "occ_ce_total.csv")
cluster_file_20 <- file.path(occ_dir_20, "occ_anablepsoides_total.csv")
regional_file_20 <- file.path(shp_dir_20, "nordeste.shp")

# Freshwater Ecoregions of the World (Abell et al., 2008).
# The FEOW source coordinates used in this analysis are geographic WGS84.
ecoregion_file_20 <- file.path(shp_dir_20, "feow_hydrosheds.shp")
ecoregion_field_20 <- NULL  # Identify the FEOW ID/name field automatically.
reference_reason_20 <- "Occupied freshwater ecoregions within the shared regional domain"

seed_20 <- 20261229L
n_global_20 <- 30000L  
n_local_20 <- 10000L  
grid_R_20 <- 100L     
n_reps_20 <- 999L      
shared_D_sensitivity_20 <- TRUE  # compare D using shared regional background
species_20 <- c("cearensis", "vieirai", "bahianus")
vars_original_20 <- paste0("wc2.1_30s_bio_", c(15, 16, 18, 4, 7))
vars_20 <- c("BIO15", "BIO16", "BIO18", "BIO4", "BIO7")

# 2. Helpers ----------------------------------------------------------------
if (!requireNamespace("terra", quietly = TRUE)) stop("Install package terra.")
dir.create(output_dir_20, recursive = TRUE, showWarnings = FALSE)
write_20 <- function(x, filename) {
  utils::write.csv(x, file.path(output_dir_20, filename),
                   row.names = FALSE, na = "NA")
}

read_occ_20 <- function(file, focal = FALSE) {
  d <- utils::read.csv(file, sep = ";", header = TRUE,
                       check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(d) < 3L || nrow(d) < 1L ||
      !identical(tolower(trimws(names(d)[2:3])), c("long", "lat"))) {
    stop("Expected the original columns 2:3 (long, lat) in ", file)
  }
  label <- trimws(as.character(d[[1]]))
  sp <- rep(NA_character_, nrow(d))
  if (focal) {
    sp[] <- "cearensis"   
  } else {
    for (s in species_20) {
      sp[grepl(paste0("\\b", s, "\\b"), label, ignore.case = TRUE)] <- s
    }
    if (anyNA(sp)) stop("Unrecognized species label(s) in ", file, ": ",
                        paste(unique(label[is.na(sp)]), collapse = ", "))
  }
  x <- suppressWarnings(as.numeric(as.character(d[[2]])))
  y <- suppressWarnings(as.numeric(as.character(d[[3]])))
  if (any(!is.finite(x) | !is.finite(y) | abs(x) > 180 | abs(y) > 90)) {
    stop("Invalid decimal-degree coordinates in ", file)
  }
  data.frame(species = sp, source_label = label, long = x, lat = y,
             source_file = basename(file), source_row = seq_len(nrow(d)),
             stringsAsFactors = FALSE)
}

pts_20 <- function(d, target_crs) {
  p <- terra::vect(d[, c("long", "lat"), drop = FALSE],
                   geom = c("long", "lat"), crs = "EPSG:4326")
  terra::project(p, target_crs)
}
finite_rows_20 <- function(x) {
  rowSums(!is.finite(as.matrix(x))) == 0L
}
extract_env_20 <- function(r, p) {
  e <- as.data.frame(terra::extract(r, p, ID = FALSE))
  if (nrow(e) != nrow(p) || !all(vars_20 %in% names(e))) {
    stop("Environmental extraction failed or changed row order.")
  }
  e[, vars_20, drop = FALSE]
}
sample_env_20 <- function(r, size, seed) {
  set.seed(seed)
  n_request <- min(size, terra::ncell(r))
  s <- as.data.frame(terra::spatSample(
    r, size = n_request, method = "random", replace = FALSE, na.rm = TRUE,
    as.df = TRUE, values = TRUE, cells = TRUE, exhaustive = TRUE
  ))
  if (!all(c("cell", vars_20) %in% names(s))) stop("Unexpected spatSample output.")
  s <- s[finite_rows_20(s[, vars_20, drop = FALSE]) &
           !duplicated(s$cell), , drop = FALSE]
  if (nrow(s) < 1000L) {
    stop("Fewer than 1,000 valid background cells sampled; inspect area/mask.")
  }
  if (nrow(s) < size) warning("Background sample smaller than requested: ", nrow(s))
  s[, vars_20, drop = FALSE]
}
check_crs_20 <- function(x, path) {
  if (is.na(terra::crs(x)) || !nzchar(terra::crs(x))) {
    stop("Missing CRS: ", path)
  }
}

run_20 <- function() {
  # 3. Input and occurrence audit -------------------------------------------
  required <- c(focal_file_20, cluster_file_20, regional_file_20, ecoregion_file_20)
  if (any(!file.exists(required))) {
    stop("Missing input(s): ", paste(required[!file.exists(required)], collapse = ", "))
  }
  focal <- read_occ_20(focal_file_20, focal = TRUE)
  cluster <- read_occ_20(cluster_file_20)
  # Use all focal occurrences from the species-specific model and the two congeners from the pooled calibration.
  occ <- rbind(focal, cluster[cluster$species != "cearensis", , drop = FALSE])
  occ$record_id <- sprintf("O%03d", seq_len(nrow(occ)))

  files <- list.files(env_dir_20, pattern = "\\.tif$", full.names = TRUE,
                      ignore.case = TRUE)
  if (!length(files)) stop("No current raster files found in ", env_dir_20)
  allenv <- terra::rast(files)
  if (!all(vars_original_20 %in% names(allenv))) {
    print(names(allenv))
    stop("Original five predictor layers not identified. Inspect layer names.")
  }
  # Use the same layer names/order as in the original calibration script.
  env <- allenv[[vars_original_20]]
  names(env) <- vars_20
  check_crs_20(env, env_dir_20)

  regional <- terra::vect(regional_file_20)
  check_crs_20(regional, regional_file_20)
  regional <- terra::project(regional, terra::crs(env))
  regional <- terra::makeValid(regional)
  env <- terra::crop(env, regional)
  env <- terra::mask(env, regional, touches = FALSE)

  p <- pts_20(occ, terra::crs(env))
  ev <- extract_env_20(env, p)
  occ$cell <- terra::cellFromXY(env, terra::crds(p))
  occ$valid_environment <- !is.na(occ$cell) & finite_rows_20(ev)
  occ$duplicate_species_cell <- duplicated(paste(occ$species, occ$cell, sep = ":"))
  occ$used <- occ$valid_environment & !occ$duplicate_species_cell
  write_20(cbind(occ, ev), "20_occurrence_audit.csv")

  count <- do.call(rbind, lapply(species_20, function(s) {
    k <- occ$species == s
    data.frame(species = s, raw_rows = sum(k),
      invalid_environment = sum(k & !occ$valid_environment),
      duplicate_valid_cell = sum(k & occ$valid_environment & occ$duplicate_species_cell),
      unique_valid_cells = sum(k & occ$used))
  }))
  write_20(count, "20_occurrence_summary.csv")
  cat("\nOCCURRENCE AUDIT:\n")
  print(count, row.names = FALSE)
  if (any(!occ$valid_environment)) {
    stop("Occurrence(s) outside valid common domain. Review; do not silently discard.")
  }
  if (any(count$unique_valid_cells < 3L)) stop("Too few distinct cells for bivariate KDE.")
  occ <- occ[occ$used, , drop = FALSE]
  p <- pts_20(occ, terra::crs(env))
  ev <- extract_env_20(env, p)

  # 4. Identify occupied freshwater ecoregions --------------------
  if (!file.exists(ecoregion_file_20)) {
    cat("\nProvide the freshwater ecoregion layer in ecoregion_file_20.\n")
    return(invisible(NULL))
  }
  eco <- terra::vect(ecoregion_file_20)
  terra::crs(eco) <- "EPSG:4326"
  check_crs_20(eco, ecoregion_file_20)
  eco <- terra::project(eco, terra::crs(env))
  eco <- terra::makeValid(eco)
  eco <- terra::crop(eco, terra::ext(regional))
  if (nrow(eco) < 1L) stop("Ecoregion layer does not intersect the regional domain.")
  attrs <- as.data.frame(eco)
  field_names <- names(attrs)
  inv <- data.frame(field = field_names,
    distinct_values = vapply(attrs, function(x) length(unique(x[!is.na(x)])), integer(1)),
    examples = vapply(attrs, function(x) {
      paste(utils::head(unique(as.character(x[!is.na(x)])), 5L), collapse = " | ")
    }, character(1)), stringsAsFactors = FALSE)
  write_20(inv, "20_ecoregion_fields.csv")
  fld <- ecoregion_field_20
  if (is.null(fld)) {
    priority <- c("ECO_NAME", "ECOREGION_NAME", "ECOREGION", "FEOW_NAME",
                  "ECO_ID", "FEOW_ID", "ECOREGION_ID")
    hits <- match(priority, toupper(field_names))
    hits <- hits[!is.na(hits)]
    if (length(hits)) fld <- field_names[hits[1L]]
  }
  if (is.null(fld) || !fld %in% field_names) {
    cat("\nSet ecoregion_field_20 using 20_ecoregion_fields.csv.\n")
    cat("Inspect the FEOW ecoregion identifier/name fields.\n")
    print(inv, row.names = FALSE)
    return(invisible(NULL))
  }
  eco_id <- trimws(as.character(attrs[[fld]]))
  if (anyNA(eco_id) || any(!nzchar(eco_id)) || length(unique(eco_id)) < 2L) {
    cat("\nThe chosen layer/field does not identify separate ecoregions.\n",
        "Use the original freshwater ecoregion polygons with a valid ID/name field.\n")
    return(invisible(NULL))
  }
  # Inventory of all ecoregions overlapping the vicinity, preserving their IDs.
  write_20(data.frame(ecoregion_id = sort(unique(eco_id))),
           "20_available_ecoregions.csv")


  # Identify intersections between occurrences and ecoregions
  stopifnot(nrow(p) == nrow(occ))

  hit <- terra::relate(
    p,
    eco,
    relation = "intersects",
    pairs = TRUE,
    na.rm = TRUE
  )

  stopifnot(is.matrix(hit), ncol(hit) == 2L)

  # Check occurrences without corresponding ecoregions
  unmatched <- setdiff(
    seq_len(nrow(occ)),
    unique(hit[, 1])
  )

  if (length(unmatched) > 0L) {
    write_20(
      occ[unmatched, , drop = FALSE],
      "20_unmatched_occurrences.csv"
    )

    stop("Some occurrences do not intersect an ecoregion.")
  }

  # Associate occurrences with their respective ecoregions
  links <- do.call(rbind, lapply(seq_len(nrow(occ)), function(i) {

    ids <- unique(eco_id[hit[hit[, 1] == i, 2]])

    data.frame(
      record_id = occ$record_id[i],
      species = occ$species[i],
      ecoregion_id = ids,
      n_intersected_ecoregions = length(ids)
    )
  }))


  proposed <- aggregate(record_id ~ species + ecoregion_id, links,
                         FUN = function(x) length(unique(x)))
  names(proposed)[3] <- "n_occurrence_cells"
  write_20(proposed, "20_candidate_accessible_ecoregions.csv")
  cat("\nOCCUPIED SPECIES-SPECIFIC REFERENCE ECOREGIONS:\n")
  print(proposed, row.names = FALSE)

  # 5. Shared PCA and separate environmental availability samples ------------
  if (!requireNamespace("ecospat", quietly = TRUE)) stop("Install package ecospat.")
  if (!"overlap.alternative" %in% names(formals(ecospat::ecospat.niche.equivalency.test)) ||
      !all(c("rand.type", "overlap.alternative") %in%
           names(formals(ecospat::ecospat.niche.similarity.test)))) {
    stop("Installed ecospat lacks the required test arguments. Check package version.")
  }
  if (n_reps_20 < 1L || grid_R_20 < 10L) stop("Invalid test settings.")

  chosen <- setNames(lapply(species_20, function(s)
    unique(proposed$ecoregion_id[proposed$species == s])), species_20)
  if (!is.list(chosen) || !setequal(names(chosen), species_20) ||
      any(lengths(chosen) == 0L) ||
      !all(unlist(chosen, use.names = FALSE) %in% eco_id)) {
    stop("Invalid reference IDs. Consult 20_available_ecoregions.csv.")
  }
  chosen_table <- do.call(rbind, lapply(species_20, function(s)
    data.frame(species = s, ecoregion_id = unique(as.character(chosen[[s]])),
               rationale = reference_reason_20)))
  write_20(chosen_table, "20_approved_reference_areas.csv")
  if (!nzchar(trimws(reference_reason_20))) stop("Describe the reference-area rationale.")

  global_bg <- sample_env_20(env, n_global_20, seed_20)
  local_bg <- setNames(vector("list", length(species_20)), species_20)
  references <- vector("list", length(species_20))
  for (i in seq_along(species_20)) {
    s <- species_20[i]
    m <- eco[eco_id %in% chosen[[s]], ]
    # Restrict ecoregion backgrounds to original region, with identical grid/vars.
    m_env <- terra::mask(terra::crop(env, m), m, touches = FALSE)
    occ_s <- occ[occ$species == s, , drop = FALSE]
    es <- extract_env_20(m_env, pts_20(occ_s, terra::crs(m_env)))
    if (any(!finite_rows_20(es))) {
      stop("An occurrence of ", s, " falls outside its species-specific background mask.")
    }
    local_bg[[s]] <- sample_env_20(m_env, n_local_20, seed_20 + i)
    references[[i]] <- data.frame(species = s, occurrence_cells = nrow(occ_s),
      sampled_background_cells = nrow(local_bg[[s]]),
      ecoregion_ids = paste(chosen[[s]], collapse = "; "),
      rationale = reference_reason_20)
  }
  write_20(do.call(rbind, references), "20_background_summary.csv")


  if (any(apply(global_bg, 2, stats::sd) <= 0)) stop("Constant PCA predictor.")
  pca <- stats::prcomp(global_bg, center = TRUE, scale. = TRUE)
  variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  write_20(data.frame(axis = paste0("PC", seq_along(variance)),
                       variance_percent = variance,
                       cumulative_percent = cumsum(variance)),
           "20_pca_variance.csv")
  write_20(data.frame(variable = rownames(pca$rotation),
                       pca$rotation, row.names = NULL), "20_pca_loadings.csv")
  scores <- function(x) {
    as.data.frame(stats::predict(pca, newdata = x)[, 1:2, drop = FALSE])
  }
  global_scores <- scores(global_bg)
  local_scores <- lapply(local_bg, scores)
  occ_scores <- setNames(lapply(species_20, function(s)
    scores(ev[occ$species == s, , drop = FALSE])), species_20)

  glob <- do.call(rbind, c(list(global_scores), local_scores, occ_scores))
  write_20(data.frame(record_id = occ$record_id, species = occ$species,
    scores(ev)), "20_occurrence_pca_scores.csv")
  cat("\nExplained variance PC1 + PC2 (%): ", sum(variance[1:2]), "\n")
  for (s in species_20) {
    if (qr(scale(as.matrix(occ_scores[[s]]), center = TRUE, scale = FALSE))$rank < 2L) {
      stop("Bivariate occurrence PCA scores are degenerate for ", s)
    }
  }

  # 6. Niche densities and overlap ------------------------------------------
  grid <- function(bg, sp) {
    ecospat::ecospat.grid.clim.dyn(glob = glob, glob1 = bg, sp = sp,
                                  R = grid_R_20, th.sp = 0, th.env = 0)
  }
  z <- setNames(lapply(species_20, function(s) grid(local_scores[[s]], occ_scores[[s]])),
                species_20)
  # Diagnostic: common regional background, same PCA and grid.
  z_shared <- if (shared_D_sensitivity_20) {
    setNames(lapply(species_20, function(s) grid(global_scores, occ_scores[[s]])),
             species_20)
  } else NULL
  pairs <- combn(species_20, 2L, simplify = FALSE)
  D <- function(a, b) {
    d <- ecospat::ecospat.niche.overlap(a, b, cor = TRUE)$D
    if (length(d) != 1L || !is.finite(d) || d < -1e-8 || d > 1 + 1e-8) {
      stop("Invalid corrected Schoener D.")
    }
    d
  }
  overlap <- do.call(rbind, lapply(pairs, function(pair) {
    a <- pair[1L]; b <- pair[2L]
    data.frame(species_1 = a, species_2 = b,
      n_1 = nrow(occ_scores[[a]]), n_2 = nrow(occ_scores[[b]]),
      D_separate_reference = D(z[[a]], z[[b]]),
      D_shared_reference = if (!is.null(z_shared)) D(z_shared[[a]], z_shared[[b]]) else NA_real_)
  }))
  write_20(overlap, "20_niche_overlap.csv")
  cat("\nSCHOENER D (availability-corrected):\n")
  print(overlap, row.names = FALSE)

  grDevices::pdf(file.path(output_dir_20, "20_pca_niche_space.pdf"), width = 8, height = 6)
  tryCatch({
    cols <- c(cearensis = "#B13C3C", vieirai = "#176B61", bahianus = "#345EA8")
    graphics::plot(global_scores$PC1, global_scores$PC2, pch = 16,
      cex = 0.22, col = "grey85",
      xlab = sprintf("PC1 (%.1f%%)", variance[1]),
      ylab = sprintf("PC2 (%.1f%%)", variance[2]),
      main = "Common climatic PCA")
    for (s in species_20) graphics::points(occ_scores[[s]], pch = 21, bg = cols[s], cex = 1.1)
    graphics::legend("topright", legend = paste("A.", species_20), pt.bg = cols, pch = 21,
                     bty = "n")
  }, finally = grDevices::dev.off())

  # 7. Equivalency and directional similarity tests -------------------------
  # Equivalency: lower-tail D tests whether observed overlap is lower than
  # randomized species labels. Failure to reject is NOT proof of equivalence.
  # Similarity: upper-tail D tests whether observed overlap is higher than
  # expected from niche repositioning within the background of species 2.
  # rand.type=2 randomizes only z2; reverse order for the opposite direction.
  tests <- list(); nulls <- list(); k <- 0L
  run_test <- function(a, b, kind, index) {
    set.seed(seed_20 + 1000L + index)
    observed <- D(z[[a]], z[[b]])
    warnings_seen <- character()
    ans <- tryCatch(withCallingHandlers({
      if (kind == "equivalency") {
        ecospat::ecospat.niche.equivalency.test(
          z[[a]], z[[b]], rep = n_reps_20, intersection = 0,
          overlap.alternative = "lower", ncores = 1)
      } else {
        ecospat::ecospat.niche.similarity.test(
          z[[a]], z[[b]], rep = n_reps_20, intersection = 0, rand.type = 2,
          overlap.alternative = "higher", ncores = 1)
      }
    }, warning = function(w) {
      warnings_seen <<- unique(c(warnings_seen, conditionMessage(w)))
      invokeRestart("muffleWarning")
    }), error = function(e) e)
    null <- numeric()
    p <- reported_D <- NA_real_
    status <- "complete"
    error_text <- ""
    if (inherits(ans, "error")) {
      status <- "failed"
      error_text <- conditionMessage(ans)
    } else {
      if (!is.null(ans$sim$D)) null <- as.numeric(ans$sim$D)
      if (length(ans$obs$D) == 1L) reported_D <- as.numeric(ans$obs$D)
      if (length(null) != n_reps_20 || any(!is.finite(null)) ||
          !is.finite(reported_D) || abs(reported_D - observed) > 1e-8) {
        status <- "invalid_or_incomplete_null"
      } else if (length(ans$p.D) != 1L || !is.finite(ans$p.D)) {
        status <- "invalid_p_value"
      } else {
        
        tail_count <- if (kind == "equivalency") sum(null <= observed) else sum(null >= observed)
        p <- (1 + tail_count) / (1 + n_reps_20)
        if (abs(p - ans$p.D) > 1e-8) {
          status <- "p_value_mismatch"
          p <- NA_real_
        }
      }
    }
    list(summary = data.frame(test = kind, species_1 = a, species_2 = b,
      randomized_species = if (kind == "equivalency") "pooled labels" else b,
      alternative = if (kind == "equivalency") "lower" else "higher",
      observed_D = observed, requested_replicates = n_reps_20,
      finite_null_replicates = sum(is.finite(null)), p_D = p,
      status = status, warning = paste(warnings_seen, collapse = " | "),
      error = error_text, stringsAsFactors = FALSE),
      null = data.frame(test_id = rep(index, length(null)),
        replicate = seq_along(null), D = null))
  }
  for (pair in pairs) {
    a <- pair[1L]; b <- pair[2L]
    for (job in list(c(a, b, "equivalency"), c(a, b, "similarity"),
                     c(b, a, "similarity"))) {
      k <- k + 1L
      cat("\nTest ", k, "/9: ", paste(job, collapse = " / "), "\n", sep = "")
      tt <- run_test(job[1L], job[2L], job[3L], k)
      tests[[k]] <- cbind(test_id = k, tt$summary)
      nulls[[k]] <- tt$null
      # Save after each test to safeguard long runs; complete status requires all nine.
      result <- do.call(rbind, tests)
      write_20(result, "20_randomization_summary.csv")
      write_20(do.call(rbind, nulls), "20_randomization_null_distributions.csv")
    }
  }

  result$p_D_holm <- NA_real_
  for (kind in c("equivalency", "similarity")) {
    sel <- which(result$test == kind & result$status == "complete")
    if (length(sel)) {
      result$p_D_holm[sel] <- stats::p.adjust(result$p_D[sel], method = "holm",
        n = if (kind == "equivalency") 3L else 6L)
    }
  }
  write_20(result, "20_randomization_summary.csv")
  saveRDS(list(pca = pca, global_scores = glob, local_scores = local_scores,
               occurrence_scores = occ_scores, density_grids = z,
               shared_density_grids = z_shared, reference_ids = chosen,
               overlap = overlap, tests = result, null_distributions = nulls),
          file.path(output_dir_20, "20_niche_analysis.rds"))
  write_20(data.frame(seed = seed_20, PCA_background_cells = nrow(global_bg),
    R = grid_R_20, replicates = n_reps_20,
    ecospat_version = as.character(utils::packageVersion("ecospat")),
    terra_version = as.character(utils::packageVersion("terra")),
    pc1_pc2_variance_percent = sum(variance[1:2]),
    completed_tests = sum(result$status == "complete"),
    expected_tests = 9L,
    run_status = if (all(result$status == "complete")) "complete" else "incomplete_randomization_tests",
    note = "Small occurrence samples; ecological niche similarity, not phylogenetic conservatism"),
    "20_run_summary.csv")
  cat("\nNICHE RANDOMIZATION TESTS:\n")
  print(result[, c("test", "species_1", "species_2", "observed_D", "p_D", "p_D_holm",
                   "status")], row.names = FALSE)
  cat("\nResults: ", output_dir_20, "\n", sep = "")
  if (any(result$status != "complete")) warning("At least one randomization test is incomplete; its p-value is not reported.")
  invisible(list(overlap = overlap, tests = result))
}

niche_results_20 <- run_20()
