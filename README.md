# *Anablepsoides cearensis* — Ecological niche modeling and climate projections

**Author:** Salu Coêlho da Silva

This repository contains the R scripts, occurrence records, spatial data and model outputs used to investigate the geographic distribution, climatic suitability, future climate change exposure and conservation of *Anablepsoides cearensis*, a non-annual killifish endemic to the coast of Ceará, northeastern Brazil. It includes three sequential species-cluster models used to support field surveys, a species-specific model based on 11 validated occurrences, and analyses of climatic suitability, potential sea-level rise exposure, model uncertainty and catchment-based conservation metrics.

## 1. Repository structure

Paths are relative to the repository root. Directory and file names are case-sensitive on some operating systems.

| Directory | Contents |
|---|---|
| `script/` | Numbered R scripts for model calibration, projections, diagnostics and supporting analyses. |
| `data/occurrences/` | Occurrence datasets for the four modeling rounds and field-record provenance. |
| `data/shapefiles/` | Spatial calibration domains and other geographic inputs. Large external layers must be obtained separately (Section 3). |
| `data/worldclim_alt_present/` | Current WorldClim 2.1 bioclimatic variables and elevation; download separately. |
| `data/cmip6/` | Future WorldClim 2.1 CMIP6 projections; download separately. |
| `data/elevation/DeltaDTM_v1.1/` | Tile index, original elevation tiles and tile inventory for potential sea-level rise exposure. Large elevation files are downloaded separately. |
| `data/coastline/GSHHG_v2.3.7/` | Full-resolution global shoreline data used to define terrestrial areas; download separately. |
| `Results/distribution/` | Environmental selection outputs and three species-cluster model predictions and evaluation tables. |
| `Results/future/` | Selected species-specific model, present-day prediction, individual GCM projections and continuous ensemble predictions. |
| `Results/discu/` | Selected climatic predictor layers used for interpretation and diagnostics. |
| `Results/` (other subdirectories) | Climatic transitions, persistence, sea-level rise exposure, MESS, model validation, sensitivity analyses, comparisons and conservation estimates. |

## 2. Analytical scripts

Each script contains a header describing its purpose, required inputs, outputs and package requirements. Run the scripts from the repository root rather than from the `script/` directory.

| Script | Purpose |
|---|---|
| `01_environmental_selection.R` | Screen environmental predictors for collinearity using Pearson correlations and variance inflation factors. |
| `02_distribution_models.R` | Calibrate and project the three sequential MaxEnt species-cluster models for *A. cearensis*, *A. vieirai* and *A. bahianus*. |
| `03_current_future_projections.R` | Calibrate and save the final species-specific MaxEnt model, project current suitability and twelve individual future climates, and average the two GCM predictions for each scenario and period. |
| `05_suitability_binarization_and_change.R` | Apply the selected model's full-precision 10th-percentile training-presence threshold (P10); quantify climatic suitability, loss, gain, stability and persistence. |
| `06_deltadtm_data_preparation.R` | Select and acquire DeltaDTM v1.1 tiles intersecting suitable areas and prepare a native-resolution terrain mosaic. |
| `07_sea_level_rise_exposure.R` | Estimate potential topographic exposure to projected sea-level rise using the terrain model and a terrestrial mask. |
| `08_integrated_climate_slr.R` | Integrate climatic suitability transitions and potential sea-level rise exposure. |
| `09_figure5_graph_block.R` | Prepare tabular and graphical summaries of the combined climate and sea-level rise results. |
| `10_climate_extrapolation_diagnostics.R` | Calculate multivariate environmental similarity surfaces (MESS) for the twelve individual future climate projections. |
| `11_climate_novelty_and_gcm_agreement.R` | Quantify climatic novelty in projected suitability transitions and spatial agreement between the two GCMs. |
| `11b_reference_sensitivity.R` | Compare estimates of climatic novelty based on sampled and full-domain environmental reference ranges. |
| `12_clamping_sensitivity.R` | Assess the effect of MaxEnt clamping on current and future predictions and suitability transitions. |
| `13_response_curve_diagnostics.R` | Examine predictor response curves and climatic conditions associated with differences between future projections. |
| `14_mess_visualization.R` | Assemble the MESS visualization for the twelve future projections. |
| `15_model_calibration_audit.R` | Summarize candidate model configurations, selected calibration, occurrence and background data, and available evaluation metadata. |
| `16_sampling_bias_assessment.R` | Characterize the spatial distribution of occurrences and identify alternative spatially thinned occurrence subsets. |
| `17_model_validation.R` | Reproduce the selected MaxEnt fit and reconstruct leave-one-out validation using presence-background AUC and fold-specific omission rates. |
| `18a_threshold_sensitivity.R` | Verify the selected P10 threshold and reconcile binary maps, ensemble averages, climatic transitions and persistent suitable area. |
| `18b_model_configuration_sensitivity.R` | Fit alternative MaxEnt configurations and maximum-retention 5-km spatially thinned subsets; assess sensitivity of present and future suitability to these alternatives. |
| `19_field_survey_evaluation.R` | Evaluate suitability at field-confirmed records added following the two survey stages using the preceding species-cluster predictions. |
| `20_niche_similarity.R` | Quantify climatic niche overlap, equivalency and similarity among the three species used in the species-cluster models. |
| `21_model_comparison.R` | Compare selected model metrics and suitable areas among the three species-cluster models and the final species-specific model. |
| `22_conservation_assessment.R` | Calculate suitable area within occupied HydroBASINS level-8 catchments and compare catchment-based spatial envelopes with complementary suitability-based envelopes. |

The modeled areas represent climatic suitability, not confirmed occupancy. Sea-level rise analyses estimate static topographic exposure, not hydrodynamic inundation or marine connectivity. The spatial envelopes in script 22 reproduce and complement the catchment-based approach used in the previous Brazilian conservation assessment; they are not independent standardized estimates of EOO, AOO or AOH.

## 3. External data sources and file preparation

Large external climate, terrain, shoreline and geographic datasets are not distributed through this repository. Obtain them from the original providers, retain the required files and directory names, and follow their respective terms of use. The study-specific occurrence datasets and spatial calibration inputs should be retained in the repository.

### 3.1. Current climate — WorldClim 2.1

Current climatic variables represent the 1970–2000 climatology at a spatial resolution of 30 arc-seconds. Download all 19 bioclimatic layers and the elevation layer for the initial environmental predictor screening (script 01). Extract the 20 GeoTIFF files directly into `data/worldclim_alt_present/`. Preserve the original WorldClim filenames (for example, `wc2.1_30s_bio_4.tif`).

The five predictors retained for the four modeling rounds are:

- BIO4 — Temperature Seasonality
- BIO7 — Temperature Annual Range
- BIO15 — Precipitation Seasonality
- BIO16 — Precipitation of Wettest Quarter
- BIO18 — Precipitation of Warmest Quarter

Source: [WorldClim 2.1](https://www.worldclim.org/data/worldclim21.html) (Fick & Hijmans, 2017).

### 3.2. Future climate — WorldClim 2.1 CMIP6

Download the downscaled 30-arc-second bioclimatic projections for the following combinations:

- Global climate models: CNRM-ESM2-1 and MIROC6.
- Shared Socioeconomic Pathways: SSP2-4.5, SSP3-7.0 and SSP5-8.5.
- Future periods: 2041–2060 and 2081–2100.

The complete design comprises 12 individual future climate datasets (2 GCMs × 3 SSPs × 2 periods) and six two-GCM continuous ensemble projections. Each input folder must contain one GeoTIFF with the 19 bioclimatic bands in their original order. The scripts retain the same five predictors used for present-day modeling.

Source: [WorldClim CMIP6, 30 arc-seconds](https://www.worldclim.org/data/cmip6/cmip6_clim30s.html).

Extract the files into `data/cmip6/` using the following folder naming convention:

```text
wc2.1_30s_bioc_<GCM>_<SSP>_<period>/
```

For example:

```text
data/cmip6/wc2.1_30s_bioc_CNRM-ESM2-1_ssp245_2041-2060/
data/cmip6/wc2.1_30s_bioc_MIROC6_ssp585_2081-2100/
```

Use `ssp245`, `ssp370` and `ssp585` in file and folder names and `2041-2060` and `2081-2100` for the periods. The output filenames in `Results/future/` must also remain unchanged because downstream scripts reference them explicitly.

### 3.3. Terrain and shoreline data

**DeltaDTM v1.1.** The mean-sea-level-referenced edition (MDT HYBRID–CNES–CLS2022) at 1 arc-second resolution is used for potential topographic exposure to sea-level rise (Seeger & Minderhoud, 2026). Obtain data from [the dataset DOI](https://doi.org/10.17887/WUR01-GX7S1B). The original terrain model is available at [its dataset DOI](https://doi.org/10.4121/21997565.v4).

Script 06 uses the study-specific tile index `data/elevation/DeltaDTM_v1.1/DeltaDTM_v1_1_quadrículas_NE.geojson`, containing tile identifiers, filenames, download URLs and geographic bounds. This small input must be available before running script 06; the script then selects and downloads required tiles into `data/elevation/DeltaDTM_v1.1/tiles/`. Retain the original tile filenames. A terrain mosaic in VRT format references its source tiles; regenerate it with script 06 when moving the project to a different location if its source paths are no longer valid.

**Global Self-consistent, Hierarchical, High-resolution Geography (GSHHG) v2.3.7.** The full-resolution level-1 land polygons provide the terrestrial mask for the exposure calculation. The [original ZIP archive](https://github.com/GenericMappingTools/gshhg-gmt/releases/download/2.3.7/gshhg-shp-2.3.7.zip) is available from the GSHHG release. Script 07 can download, verify and extract the required shapefile when the archived regional land masks are not available. The expected path is `data/coastline/GSHHG_v2.3.7/GSHHS_shp/f/GSHHS_f_L1.shp`, with its associated shapefile components.

Sea-level rise increments are the IPCC AR6 median global mean projections for 2050 and 2100, relative to 1995–2014 (Fox-Kemper et al., 2021, Table 9.9). The scenario parameters are defined in script 07.

### 3.4. Freshwater ecoregions and catchments

| Dataset | Required local file | Source |
|---|---|---|
| Freshwater Ecoregions of the World (FEOW; Abell et al., 2008), HydroBASINS-aligned boundaries | `data/shapefiles/feow_hydrosheds.shp` | [FEOW downloads](https://www.feow.org/download) |
| HydroBASINS, South America, standard level 8, version 1c | `data/shapefiles/hybas_sa_lev08_v1c.shp` | [HydroBASINS](https://www.hydrosheds.org/products/hydrobasins) |
| Geographic reference mask used in the catchment analysis | `data/shapefiles/BIO_21_BR_CEM.shp` | Study input supplied with the repository |

For each shapefile, retain the associated `.dbf`, `.shx`, `.prj` (when supplied) and other necessary component files together. The FEOW coordinates are interpreted as geographic WGS84 in script 20; no separate duplicate WGS84 shapefile is required. The calibration masks `mapi_nemo.shp` and `Nordeste.shp` are study-specific inputs. Use the names expected by the scripts, including `nordeste.shp` in scripts 02 and 20; on case-sensitive systems, ensure that the filename matches the scripted path.

## 4. Software and reproducibility

The analyses were implemented in R. The MaxEnt models use MaxEnt 3.4.3 through `dismo`, `rJava` and `ENMeval`. A compatible Java installation and a working MaxEnt JAR are required for fitting and projection. The main R packages used across the workflow include `raster`, `terra`, `sf`, `usdm`, `ecospat`, `dismo`, `rJava` and `ENMeval`; individual scripts specify their requirements. Install the compatible package versions used for calibration rather than assuming the latest ENMeval interface will reproduce a legacy model fit. Consult the `sessionInfo()` outputs in `Results/` where available.

Run R with the repository root as its working directory. The numbered scripts use relative paths. Preserve the semicolon-delimited occurrence files and their original column names and order. In particular, `occ_ce_total.csv` contains the focal species records and `occ_cebavi_previous.csv`, `occ_cebavi_previous_2.csv` and `occ_anablepsoides_total.csv` contain the sequential species-cluster inputs. `19_confirm_field_provenance.csv` is required for the field-survey evaluation.

### Recommended workflow

1. Download and organize the external data as described in Section 3.
2. Run scripts 01 and 02 for environmental screening and species-cluster modeling.
3. Run script 03 for species-specific calibration and future projections. For an analysis using the supplied final predictions, retain the saved `Results/future/current/selected_model.rds`, current prediction, individual GCM predictions and six `_new.grd`/`_new.gri` ensemble pairs rather than recalibrating unnecessarily.
4. Run script 05 to obtain binary suitability maps and climate-only transitions. Run scripts 06–09 in order for the terrain, sea-level rise and integrated exposure analyses.
5. Run scripts 10, 11, 11b, 12, 13 and 14 for climatic novelty, agreement, clamping, response diagnostics and MESS visualization.
6. Run scripts 15, 16, 17, 18a and 18b in order for calibration documentation, sampling bias, model validation and sensitivity. Run script 15 in the calibration session if the original ENMeval object and its evaluation metadata are needed. If these objects are not available, the script distinguishes unavailable metadata from the recorded results.
7. Run scripts 19–22 for retrospective field evaluation, climatic niche comparison, model comparison and catchment-based conservation metrics.

Scripts can create or overwrite analytical outputs in `Results/`. Back up the provided results before recalibrating or rebuilding rasters. Some validation and sensitivity scripts refit models and may require substantial computation. The full workflow requires the external datasets; included outputs are useful for inspection and for running downstream analyses without recalibrating every model, provided all their required inputs are present.

## 5. Data and citation

The repository provides the computational workflow and supporting analytical outputs. Supplementary Table S2 accompanies the manuscript and is not duplicated here. External datasets remain subject to the terms of their original providers. Cite the corresponding article and the versioned repository release when using the workflow or outputs.

## 6. Reference

Fick, S. E., & Hijmans, R. J. (2017). WorldClim 2: New 1-km spatial resolution climate surfaces for global land areas. *International Journal of Climatology*, 37(12), 4302–4315. https://doi.org/10.1002/joc.5086
