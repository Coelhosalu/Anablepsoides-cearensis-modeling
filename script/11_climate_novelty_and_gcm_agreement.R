# =============================================================================
# 11 | Environmental novelty, individual GCM transitions and spatial agreement
# =============================================================================
# Quantify the overlap of novel climates (MESS < 0) with ensemble suitable-area
# gains and stability, and assess uncertainty using individual GCM transitions,
# spatial agreement (Jaccard similarity) and support for ensemble suitability.
#
# INPUTS
#   Results/future/ (continuous CNRM-ESM2-1 and MIROC6 projections)
#   Results/suitability_change/ (binary and transition rasters, area tables; 05)
#   Results/climate_extrapolation/mess/ (MESS rasters and summaries; 10)
# OUTPUTS (Results/climate_novelty_agreement/)
#   tables/11_novelty_overlap_summary.csv
#   tables/11_gcm_agreement_summary.csv, 11_individual_gcm_transitions.csv
#   tables/11_input_inventory.csv, 11_raster_validation.csv,
#     11_transition_validation.csv
#   novelty_overlap/, gcm_binary/, gcm_agreement/, gcm_transitions/ (GeoTIFFs)
# =============================================================================

# -------------------------------------------------------------------
# 1. Packages, parameters and directories
# -------------------------------------------------------------------
if (!requireNamespace("terra", quietly = TRUE)) {
  stop("Install terra before running script 11.")
}
library(terra)

p10_threshold <- 0.73452246189117432      # Script 05: suitable if prediction > P10
area_tolerance_km2 <- 0.01 
mess_tolerance <- 1e-5  

suitability_dir <- file.path("Results", "suitability_change")
climate_dir <- file.path("Results", "climate_extrapolation")
mess_dir <- file.path(climate_dir, "mess")
output_dir <- file.path("Results", "climate_novelty_agreement")
tables_dir <- file.path(output_dir, "tables")
novelty_dir <- file.path(output_dir, "novelty_overlap")
agreement_dir <- file.path(output_dir, "gcm_agreement")
gcm_transitions_dir <- file.path(output_dir, "gcm_transitions")

for (d in c(tables_dir, novelty_dir, agreement_dir, gcm_transitions_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# -------------------------------------------------------------------
# 2. Define the exact input files and verify their availability
# -------------------------------------------------------------------
# The two climate models are evaluated under three SSPs and two periods.
# File names correspond to the projections and MESS surfaces used in the analysis.
scenario_table <- data.frame(
  scenario = c("ssp245_2041", "ssp245_2081", "ssp370_2041",
               "ssp370_2081", "ssp585_2041", "ssp585_2081"),
  ssp = rep(c("245", "370", "585"), each = 2),
  year = rep(c("2041", "2081"), 3),
  period = rep(c("2041-2060", "2081-2100"), 3),
  cnrm_file = c(
    "Results/future/ssp245/ssp245.cnrm.2041.tif",
    "Results/future/ssp245/ssp245.cnrm.2081.tif",
    "Results/future/ssp370/ssp370.cnrm.2041.raw.tif",
    "Results/future/ssp370/ssp370.cnrm.2081.raw.raw.tif",
    "Results/future/ssp585/ssp585.cnrm.2041.raw.tif",
    "Results/future/ssp585/ssp585.cnrm.2081.raw.tif"
  ),
  miroc_file = c(
    "Results/future/ssp245/ssp245.miroc6.2041.tif",
    "Results/future/ssp245/ssp245.miroc6.2081.tif",
    "Results/future/ssp370/ssp370.miroc6.2041.raw.tif",
    "Results/future/ssp370/ssp370.miroc6.2081.raw.tif",
    "Results/future/ssp585/ssp585.miroc6.2041.raw.tif",
    "Results/future/ssp585/ssp585.miroc6.2081.raw.tif"
  ),
  stringsAsFactors = FALSE
)

scenario_table$binary_file <- file.path(
  suitability_dir, "binary",
  paste0("binary_", scenario_table$scenario, ".tif")
)
scenario_table$transition_file <- file.path(
  suitability_dir, "transitions",
  paste0("transition_", scenario_table$scenario, ".tif")
)
current_binary_file <- file.path(suitability_dir, "binary", "binary_current.tif")

# Define one row per GCM, SSP and projection period.
gcm_table <- rbind(
  data.frame(scenario_table[, c("scenario", "ssp", "year", "period")],
             gcm = "CNRM-ESM2-1", prediction_file = scenario_table$cnrm_file),
  data.frame(scenario_table[, c("scenario", "ssp", "year", "period")],
             gcm = "MIROC6", prediction_file = scenario_table$miroc_file)
)
row.names(gcm_table) <- NULL

gcm_table$mess_file <- file.path(
  mess_dir, paste0("mess_", gcm_table$gcm, "_ssp", gcm_table$ssp,
                   "_", gcm_table$year, ".tif")
)

# Saved tables are independent checks on the raster outputs.
transition_table_file <- file.path(suitability_dir, "tables",
                                   "climatic_transition_areas_km2.csv")
ensemble_audit_file <- file.path(suitability_dir, "tables",
                                 "ensemble_mean_audit.csv")
mess_table_file <- file.path(mess_dir, "10_mess_all_projections.csv")
reference_range_file <- file.path(mess_dir, "10_mess_reference_range_audit.csv")

make_inventory <- function(role, scenario, gcm, path) {
  data.frame(role = role, scenario = scenario, gcm = gcm, path = path,
             stringsAsFactors = FALSE)
}

raster_inventory <- rbind(
  make_inventory("current_binary", "current", NA_character_, current_binary_file),
  make_inventory("ensemble_binary", scenario_table$scenario, NA_character_,
                 scenario_table$binary_file),
  make_inventory("ensemble_transition", scenario_table$scenario, NA_character_,
                 scenario_table$transition_file),
  make_inventory("gcm_prediction", gcm_table$scenario, gcm_table$gcm,
                 gcm_table$prediction_file),
  make_inventory("mess", gcm_table$scenario, gcm_table$gcm, gcm_table$mess_file)
)
stopifnot(nrow(raster_inventory) == 37L, !anyDuplicated(raster_inventory$path))

table_inventory <- make_inventory(
  "audit_table", NA_character_, NA_character_,
  c(transition_table_file, ensemble_audit_file, mess_table_file, reference_range_file)
)
input_inventory <- rbind(raster_inventory, table_inventory)
input_inventory$available <- file.exists(input_inventory$path)
write.csv(input_inventory, file.path(tables_dir, "11_input_inventory.csv"),
          row.names = FALSE)

if (!all(input_inventory$available)) {
  stop("Missing input files:\n",
       paste(input_inventory$path[!input_inventory$available], collapse = "\n"))
}

cat("\nAll 37 rasters and 4 source tables found.\n")

transition_source <- read.csv(transition_table_file, stringsAsFactors = FALSE)
ensemble_source <- read.csv(ensemble_audit_file, stringsAsFactors = FALSE)
mess_source <- read.csv(mess_table_file, stringsAsFactors = FALSE)
reference_range_source <- read.csv(reference_range_file, stringsAsFactors = FALSE)

mess_source$scenario <- paste0("ssp", mess_source$ssp, "_", substr(mess_source$period, 1, 4))
key <- function(scenario, gcm) paste(scenario, gcm, sep = "|")
stopifnot(
  nrow(transition_source) == 6L,
  setequal(transition_source$model, scenario_table$scenario),
  nrow(ensemble_source) == 6L,
  setequal(ensemble_source$model, scenario_table$scenario),
  all(ensemble_source$validated),
  all(ensemble_source$mask_differences == 0),
  all(ensemble_source$max_difference < 1e-6),
  nrow(mess_source) == 12L,
  setequal(key(mess_source$scenario, mess_source$gcm),
           key(gcm_table$scenario, gcm_table$gcm)),
  nrow(reference_range_source) == 5L,
  setequal(reference_range_source$variable, c("BIO15", "BIO16", "BIO18", "BIO4", "BIO7"))
)

# -------------------------------------------------------------------
# 3. Validate raster geometry, coverage, classes and source totals
# -------------------------------------------------------------------
# Use the current binary raster as the explicit evaluation domain.
current_binary <- terra::rast(current_binary_file)
stopifnot(terra::nlyr(current_binary) == 1L)
domain <- !is.na(current_binary)

count_true <- function(x) {
  as.numeric(terra::global(terra::ifel(x, 1, 0), "sum", na.rm = TRUE)[1, 1])
}

expected_cells <- count_true(domain)
stopifnot(expected_cells > 0, all(mess_source$valid_cells == expected_cells))
cell_area <- terra::cellSize(current_binary, unit = "km")
area_km2 <- function(mask) {
  as.numeric(terra::global(terra::ifel(mask, cell_area, 0), "sum", na.rm = TRUE)[1, 1])
}

current_area_km2 <- area_km2(domain & current_binary == 1)
stopifnot(all(abs(transition_source$current_suitable_km2 - current_area_km2) <= area_tolerance_km2))

# 3.1. Audit each raster
# Missing/non-finite cells within the current domain always fail.
# Any finite MESS values outside that domain are reported and excluded;
audit_raster <- function(i) {
  entry <- raster_inventory[i, ]
  x <- terra::rast(entry$path)
  geometry_ok <- terra::nlyr(x) == 1L && terra::compareGeom(
    current_binary, x, stopOnError = FALSE, res = TRUE
  )
  ans <- data.frame(entry, geometry_ok = geometry_ok,
                    valid_cells_in_domain = NA_real_, missing_in_domain = NA_real_,
                    finite_outside_domain = NA_real_, minimum = NA_real_, maximum = NA_real_,
                    novel_cells = NA_real_, novel_area_km2 = NA_real_,
                    value_check = FALSE, source_check = FALSE, validated = FALSE)
  if (!geometry_ok) return(ans)

  finite <- is.finite(x)
  valid <- domain & finite
  ans$valid_cells_in_domain <- count_true(valid)
  ans$missing_in_domain <- count_true(domain & !finite)
  ans$finite_outside_domain <- count_true(!domain & finite)
  x_valid <- terra::ifel(valid, x, NA)
  bounds <- terra::global(x_valid, c("min", "max"), na.rm = TRUE)
  ans$minimum <- bounds$min[1]
  ans$maximum <- bounds$max[1]
  ans$value_check <- all(is.finite(c(ans$minimum, ans$maximum)))
  ans$source_check <- TRUE

  if (entry$role %in% c("current_binary", "ensemble_binary")) {
    ans$value_check <- ans$value_check && count_true(valid & x != 0 & x != 1) == 0
  } else if (entry$role == "ensemble_transition") {
    ans$value_check <- ans$value_check &&
      count_true(valid & x != 0 & x != 1 & x != 2 & x != 3) == 0
  } else if (entry$role == "gcm_prediction") {
    ans$value_check <- ans$value_check && ans$minimum >= 0 && ans$maximum <= 1
  } else if (entry$role == "mess") {
    # Reconcile with the 12-projection MESS table from script 10.
    src <- mess_source[mess_source$scenario == entry$scenario &
                        mess_source$gcm == entry$gcm, ]
    novel <- valid & x < 0
    ans$novel_cells <- count_true(novel)
    ans$novel_area_km2 <- area_km2(novel)
    ans$source_check <- nrow(src) == 1L &&
      ans$valid_cells_in_domain == src$valid_cells &&
      ans$novel_cells == src$novel_cells &&
      abs(ans$novel_area_km2 - src$novel_area_km2) <= area_tolerance_km2 &&
      abs(ans$minimum - src$minimum_mess) <= mess_tolerance
  }

  ans$validated <- ans$geometry_ok && ans$value_check && ans$source_check &&
    ans$valid_cells_in_domain == expected_cells && ans$missing_in_domain == 0 &&
    (entry$role == "mess" || ans$finite_outside_domain == 0)
  ans
}

raster_validation <- do.call(rbind, lapply(seq_len(nrow(raster_inventory)), function(i) {
  cat("Checking raster", i, "of", nrow(raster_inventory), ": ",
      basename(raster_inventory$path[i]), "\n", sep = " ")
  audit_raster(i)
}))
row.names(raster_validation) <- NULL
write.csv(raster_validation, file.path(tables_dir, "11_raster_validation.csv"), row.names = FALSE)

cat("\nRaster validation:\n")
print(raster_validation[, c("role", "scenario", "gcm", "geometry_ok",
                             "missing_in_domain", "finite_outside_domain", "validated")],
      row.names = FALSE)
if (!all(raster_validation$validated)) {
  stop("Raster validation failed. Inspect 11_raster_validation.csv before progressing.")
}

# 3.2. Verify that each transition raster agrees with the binary suitability maps.
# Script 05 uses: 2 * current_binary + future_binary.
# Class 0 = unsuitable both; 1 = gain; 2 = loss; 3 = stability.
audit_transition <- function(i) {
  s <- scenario_table[i, ]
  b <- terra::rast(s$binary_file)
  t <- terra::rast(s$transition_file)
  src <- transition_source[transition_source$model == s$scenario, ]
  mismatch <- count_true(domain & (t != (2 * current_binary + b)))
  gain <- area_km2(domain & t == 1)
  loss <- area_km2(domain & t == 2)
  stable <- area_km2(domain & t == 3)
  max_diff <- max(abs(c(gain - src$gain_km2, loss - src$loss_km2, stable - src$stable_km2)))
  data.frame(scenario = s$scenario, classification_mismatches = mismatch,
             gain_km2 = gain, loss_km2 = loss, stable_km2 = stable,
             max_source_difference_km2 = max_diff,
             validated = mismatch == 0 && max_diff <= area_tolerance_km2)
}

transition_validation <- do.call(rbind, lapply(seq_len(nrow(scenario_table)), audit_transition))
write.csv(transition_validation, file.path(tables_dir, "11_transition_validation.csv"), row.names = FALSE)
cat("\nTransition validation:\n")
print(transition_validation, row.names = FALSE)
stopifnot(all(transition_validation$validated))

cat("\nInput rasters and transition areas validated.\n")
cat("Evaluation cells:", expected_cells, "\n")
cat("Current suitable area (km2):", current_area_km2, "\n")

# ===================================================================
# 4. Climatic novelty within ensemble gain and stability areas
# ===================================================================

# Calculate percentages safely
safe_percent <- function(numerator, denominator) {
  if (denominator == 0) return(NA_real_)
  100 * numerator / denominator
}

# -------------------------------------------------------------------
# 4.1. Calculate spatial overlap
# -------------------------------------------------------------------

calculate_novelty_overlap <- function(i) {
  scenario <- gcm_table[i, ]
  cat("\nProcessing:",
      scenario$gcm,
      scenario$scenario, "\n")
  # Read the validated MESS raster
  mess <- terra::rast(scenario$mess_file)
  # Read ensemble transition raster
  transition_file <- scenario_table$transition_file[
    scenario_table$scenario == scenario$scenario
  ]
  transition <- terra::rast(transition_file)
  stopifnot(
    terra::compareGeom(
      mess, transition,
      stopOnError = FALSE
    )
  )
  # Define spatial classes
  gain <- domain & (transition == 1)
  stable <- domain & (transition == 3)
  novel <- domain & (mess < 0)
  # Total geographic area
  gain_area <- area_km2(gain)
  stable_area <- area_km2(stable)
  # Areas under novel climatic conditions
  gain_novel <- area_km2(gain & novel)
  stable_novel <- area_km2(stable & novel)
  stopifnot(
    gain_novel <= gain_area + area_tolerance_km2,
    stable_novel <= stable_area + area_tolerance_km2
  )
  # Novelty overlap classification
  # 0 = other areas
  # 1 = gain under analogous climate
  # 2 = gain under novel climate
  # 3 = stability under analogous climate
  # 4 = stability under novel climate
  overlap_map <- terra::ifel(
    domain,
    terra::ifel(
      gain,
      1 + novel,
      terra::ifel(
        stable,
        3 + novel,
        0
      )
    ),
    NA
  )
  terra::writeRaster(
    overlap_map,
    filename = file.path(
      novelty_dir,
      paste0(
        "novelty_overlap_",
        scenario$gcm, "_",
        scenario$scenario, ".tif"
      )
    ),
    datatype = "INT1U",
    overwrite = TRUE
  )
  data.frame(
    gcm = scenario$gcm,
    ssp = scenario$ssp,
    period = scenario$period,
    gain_area_km2 = gain_area,
    gain_novel_km2 = gain_novel,
    gain_novel_percent = safe_percent(
      gain_novel, gain_area
    ),
    stable_area_km2 = stable_area,
    stable_novel_km2 = stable_novel,
    stable_novel_percent = safe_percent(
      stable_novel, stable_area
    ),
    future_suitable_novel_percent = safe_percent(
      gain_novel + stable_novel,
      gain_area + stable_area
    )
  )
}

# -------------------------------------------------------------------
# 4.2. Run all 12 combinations
# -------------------------------------------------------------------

novelty_overlap_summary <- do.call(
  rbind,
  lapply(
    seq_len(nrow(gcm_table)),
    calculate_novelty_overlap
  )
)

row.names(novelty_overlap_summary) <- NULL

stopifnot(nrow(novelty_overlap_summary) == 12L)

print(novelty_overlap_summary, row.names = FALSE)

write.csv(
  novelty_overlap_summary,
  file.path(
    tables_dir,
    "11_novelty_overlap_summary.csv"
  ),
  row.names = FALSE
)

# ===================================================================
# 5. Binarize individual GCM predictions
# ===================================================================

gcm_binary_dir <- file.path(
  output_dir, "gcm_binary"
)

dir.create(
  gcm_binary_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

gcm_table$binary_file <- file.path(
  gcm_binary_dir,
  paste0(
    "binary_",
    gcm_table$gcm, "_",
    gcm_table$scenario, ".tif"
  )
)

for (i in seq_len(nrow(gcm_table))) {
  prediction <- terra::rast(
    gcm_table$prediction_file[i]
  )
  binary <- terra::ifel(
    domain,
    terra::ifel(prediction > p10_threshold, 1, 0),
    NA
  )
  stopifnot(
    count_true(!is.na(binary)) == expected_cells
  )
  terra::writeRaster(
    binary,
    filename = gcm_table$binary_file[i],
    datatype = "INT1U",
    overwrite = TRUE
  )
}

cat("\nAll 12 individual GCM predictions binarized.\n")


# ===================================================================
# 6. Spatial agreement between GCMs
# ===================================================================

# Agreement classes:
# 0 = both unsuitable
# 1 = suitable only in MIROC6
# 2 = suitable only in CNRM
# 3 = both suitable

calculate_gcm_agreement <- function(i) {
  scenario <- scenario_table[i, ]
  cnrm <- terra::rast(
    gcm_table$binary_file[
      gcm_table$scenario == scenario$scenario &
        gcm_table$gcm == "CNRM-ESM2-1"
    ]
  )
  miroc <- terra::rast(
    gcm_table$binary_file[
      gcm_table$scenario == scenario$scenario &
        gcm_table$gcm == "MIROC6"
    ]
  )
  ensemble <- terra::rast(scenario$binary_file)
  # Spatial agreement
  agreement <- terra::ifel(
    domain,
    2 * cnrm + miroc,
    NA
  )
  both_unsuitable <- area_km2(domain & agreement == 0)
  miroc_only <- area_km2(domain & agreement == 1)
  cnrm_only <- area_km2(domain & agreement == 2)
  both_suitable <- area_km2(domain & agreement == 3)
  suitable_union <- cnrm_only +
    miroc_only + both_suitable
  # Evaluate ensemble suitability
  ensemble_area <- area_km2(domain & ensemble == 1)
  supported_by_both <- area_km2(
    domain & ensemble == 1 & agreement == 3
  )
  supported_by_one <- area_km2(
    domain & ensemble == 1 &
      (agreement == 1 | agreement == 2)
  )
  supported_by_neither <- area_km2(
    domain & ensemble == 1 & agreement == 0
  )
  # Validate geographic area totals
  stopifnot(
    abs(
      supported_by_both +
        supported_by_one +
        supported_by_neither -
        ensemble_area
    ) <= area_tolerance_km2
  )
  terra::writeRaster(
    agreement,
    filename = file.path(
      agreement_dir,
      paste0("agreement_", scenario$scenario, ".tif")
    ),
    datatype = "INT1U",
    overwrite = TRUE
  )
  data.frame(
    scenario = scenario$scenario,
    both_unsuitable_km2 = both_unsuitable,
    cnrm_only_km2 = cnrm_only,
    miroc_only_km2 = miroc_only,
    both_suitable_km2 = both_suitable,
    suitable_union_km2 = suitable_union,
    jaccard_percent = safe_percent(
      both_suitable, suitable_union
    ),
    ensemble_suitable_km2 = ensemble_area,
    ensemble_supported_by_both_percent = safe_percent(
      supported_by_both, ensemble_area
    ),
    ensemble_supported_by_one_percent = safe_percent(
      supported_by_one, ensemble_area
    ),
    ensemble_supported_by_neither_km2 = supported_by_neither
  )
}

gcm_agreement_summary <- do.call(
  rbind,
  lapply(
    seq_len(nrow(scenario_table)),
    calculate_gcm_agreement
  )
)

print(gcm_agreement_summary, row.names = FALSE)

write.csv(
  gcm_agreement_summary,
  file.path(
    tables_dir,
    "11_gcm_agreement_summary.csv"
  ),
  row.names = FALSE
)

# ===================================================================
# 7. Individual GCM suitability transitions
# ===================================================================

calculate_individual_transitions <- function(i) {
  scenario <- gcm_table[i, ]
  future_binary <- terra::rast(
    scenario$binary_file
  )
  mess <- terra::rast(
    scenario$mess_file
  )
  # Same transition classification as script 05
  transition <- terra::ifel(
    domain,
    2 * current_binary + future_binary,
    NA
  )
  gain <- domain & (transition == 1)
  loss <- domain & (transition == 2)
  stable <- domain & (transition == 3)
  novel <- domain & (mess < 0)
  gain_km2 <- area_km2(gain)
  loss_km2 <- area_km2(loss)
  stable_km2 <- area_km2(stable)
  future_km2 <- area_km2(
    domain & future_binary == 1
  )
  gain_novel_km2 <- area_km2(gain & novel)
  stable_novel_km2 <- area_km2(stable & novel)
  # Validate areas
  stopifnot(
    abs(
      loss_km2 + stable_km2 -
        current_area_km2
    ) <= area_tolerance_km2,
    abs(
      gain_km2 + stable_km2 -
        future_km2
    ) <= area_tolerance_km2
  )
  # Export classified raster
  terra::writeRaster(
    transition,
    filename = file.path(
      gcm_transitions_dir,
      paste0(
        "transition_",
        scenario$gcm, "_",
        scenario$scenario, ".tif"
      )
    ),
    datatype = "INT1U",
    overwrite = TRUE
  )
  data.frame(
    gcm = scenario$gcm,
    ssp = scenario$ssp,
    period = scenario$period,
    current_suitable_km2 = current_area_km2,
    future_suitable_km2 = future_km2,
    gain_km2 = gain_km2,
    loss_km2 = loss_km2,
    stable_km2 = stable_km2,
    gain_percent = safe_percent(
      gain_km2, current_area_km2
    ),
    loss_percent = safe_percent(
      loss_km2, current_area_km2
    ),
    stable_percent = safe_percent(
      stable_km2, current_area_km2
    ),
    net_balance_percent = safe_percent(
      gain_km2 - loss_km2,
      current_area_km2
    ),
    gain_novel_percent = safe_percent(
      gain_novel_km2, gain_km2
    ),
    stable_novel_percent = safe_percent(
      stable_novel_km2, stable_km2
    )
  )
}

individual_gcm_transitions <- do.call(
  rbind,
  lapply(
    seq_len(nrow(gcm_table)),
    calculate_individual_transitions
  )
)

row.names(individual_gcm_transitions) <- NULL

stopifnot(
  nrow(individual_gcm_transitions) == 12L
)

print(individual_gcm_transitions, row.names = FALSE)

write.csv(
  individual_gcm_transitions,
  file.path(
    tables_dir,
    "11_individual_gcm_transitions.csv"
  ),
  row.names = FALSE
)
message("Results saved to: ", output_dir)
