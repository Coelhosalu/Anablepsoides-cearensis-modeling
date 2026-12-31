# =============================================================================
# 01 | Environmental predictor selection
# =============================================================================
# Screen climatic predictors for collinearity within the species-specific
# calibration region, using Pearson's r and stepwise variance inflation factors.
# The final five predictors are used in all four MaxEnt modeling rounds (02/03).
#
# INPUTS (paths relative to the repository root)
#   data/worldclim_alt_present/*.tif  WorldClim 2.1, 30 arc-sec; 19 BIO + elevation
#   data/shapefiles/mapi_nemo.shp      freshwater ecoregion calibration mask
# OUTPUTS
#   Results/distribution/Dis-Pearson-Correlationship.csv
#   Results/distribution/Dis-VIF-Correlationship.csv
#   Results/distribution/Dis-VIF-collinearity-problem.csv
#   Results/distribution/Dis-VIF-results.csv
# REQUIREMENTS: raster, terra, usdm. Run from the repository root.
# =============================================================================

library(raster)
library(terra)
library(usdm)

output_dir <- "Results/distribution"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load predictors and restrict them to the original calibration region ----
climate_files <- list.files("data/worldclim_alt_present",
                            pattern = "\\.tif$", full.names = TRUE)
stopifnot(length(climate_files) > 0L)
sta <- raster::stack(climate_files)
stopifnot(raster::nlayers(sta) == 20L)

mapi.nemo <- raster::shapefile("data/shapefiles/mapi_nemo.shp")
stopifnot(raster::compareCRS(sta, mapi.nemo))
extent_brasil <- raster::extent(-75.05, -33.75, -34.80, 5.25)
bio_cropped <- raster::crop(sta, extent_brasil)
envs.ne <- raster::crop(raster::mask(bio_cropped, mapi.nemo), mapi.nemo)

# 2. Pairwise Pearson correlations ------------------------------------------
cor <- raster::layerStats(envs.ne, "pearson", na.rm = TRUE)
write.csv(cor[["pearson correlation coefficient"]],
          file.path(output_dir, "Dis-Pearson-Correlationship.csv"),
          row.names = FALSE)

# 3. Stepwise VIF (threshold = 3) --------------------------------------------
candidate_positions <- c(1, 4, 6, 7, 8, 10, 11, 13, 14, 16, 19)
sta.selec <- envs.ne[[candidate_positions]]
set.seed(1)
vif <- usdm::vifstep(terra::rast(sta.selec), th = 3)
write.csv(vif@corMatrix,
          file.path(output_dir, "Dis-VIF-Correlationship.csv"), row.names = FALSE)
write.csv(vif@excluded,
          file.path(output_dir, "Dis-VIF-collinearity-problem.csv"), row.names = FALSE)
write.csv(vif@results,
          file.path(output_dir, "Dis-VIF-results.csv"), row.names = FALSE)

# 4. Document the retained set ------------------------------------------------
# BIO19 and elevation were excluded due to their negligible contribution in preliminary calibrations. The five retained predictors are used in scripts 02 and 03.
final_vars <- c("wc2.1_30s_bio_15", "wc2.1_30s_bio_16",
                "wc2.1_30s_bio_18", "wc2.1_30s_bio_4",
                "wc2.1_30s_bio_7")
stopifnot(all(final_vars %in% vif@results$Variables))

final_positions <- match(final_vars, names(envs.ne))
final_cor <- cor[["pearson correlation coefficient"]][final_positions, final_positions]
stopifnot(all(is.finite(final_cor)), all(abs(final_cor[upper.tri(final_cor)]) < 0.7))
envs.final <- envs.ne[[final_vars]]

message("Final predictors: ", paste(names(envs.final), collapse = ", "))
