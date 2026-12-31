# =============================================================================
# 22 | Catchment-based spatial estimates and climatic suitability
# =============================================================================
# Reproduce the catchment-based spatial approach used in the previous Brazilian
# conservation assessment (Pavanelli et al., 2023) and update it with all
# validated occurrences. Compare land-mask-clipped minimum convex polygons
# around occupied HydroBASINS level-8 polygons with a complementary envelope
# around climatically suitable patches. Calculate suitable area by catchment.
# These spatial estimates are not independent standardized EOO, AOO or AOH
# estimates, and climatic suitability does not establish habitat occupancy.
#
# INPUTS
#   data/occurrences/occ_ce_total.csv
#   data/shapefiles/hybas_sa_lev08_v1c.shp, BIO_21_BR_CEM.shp
#   Results/future/current/current.tif (03)
#   Results/suitability_change/binary/binary_current.tif and
#     tables/climatic_transition_areas_km2.csv (05)
# OUTPUTS (Results/conservation_assessment/)
#   22_catchment_suitability.csv, 22_catchment_totals.csv,
#   22_complementary_envelopes.csv, 22_envelope_comparison.csv,
#   22_occurrence_catchment_audit.csv, 22_current_raster_audit.csv,
#   22_reference_mask_attributes.csv, 22_run_summary.csv and GIS layers
# =============================================================================

# 1. Inputs and parameters --------------------------------------------------
required_22 <- c("sf", "terra")
missing_22 <- required_22[!vapply(required_22, requireNamespace, logical(1),
                                  quietly = TRUE)]
if (length(missing_22)) stop("Install package(s): ", paste(missing_22, collapse = ", "))

root_22 <- "."
occ_file_22 <- file.path(root_22, "data", "occurrences", "occ_ce_total.csv")
current_file_22 <- file.path(root_22, "Results", "future", "current", "current.tif")
binary_file_22 <- file.path(root_22, "Results", "suitability_change", "binary",
                           "binary_current.tif")
output_dir_22 <- file.path(root_22, "Results", "conservation_assessment")
dir.create(output_dir_22, recursive = TRUE, showWarnings = FALSE)

# HydroBASINS level 8 and the IBGE geographic reference mask.
basin_file_22 <- file.path(root_22,"data","shapefiles","hybas_sa_lev08_v1c.shp")
land_file_22 <- file.path(root_22,"data","shapefiles","BIO_21_BR_CEM.shp")
legacy_crs_22 <- 5880            # SIRGAS 2000 / Brazil Polyconic (metres)
# The full union reproduces the reference mask used for the catchment analysis.
# If the data include marine features, define the terrestrial classes explicitly.
mask_field_22 <- NULL
mask_values_22 <- NULL
# Hydrological assignment at a drainage divide:
# OCC09 (source row 9) lies at the catchment divide; the watercourse was
# visually verified to drain to Acaraú rather than polygon 6080010110.
# Retain the actual coordinates and geometric assignment in the audit.
# The receiving catchment polygon stays unchanged. This correction affects
# the catchment-based metrics, not the occurrence coordinates.
hydrological_correction_22 <- data.frame(
  record_id="OCC09",input_row=9L,
  geometric_HYBAS_ID="6080010110",assigned_HYBAS_ID="6080010100",
  reason="Watercourse is an Acarau tributary near the catchment divide",
  stringsAsFactors=FALSE)
write_maps_22 <- TRUE             # GPKG layers for QGIS, in Results only
p10_22 <- 0.73452246189117432     # Exact P10 used by scripts 05, 17 and 21
area_tol_22 <- 0.01               # Numerical area reconciliation, km2
# Catchment units represented in the previous conservation assessment.
previous_ids_22 <- c("6080010290", "6080010280", "6080010190", "6080010100")
transition_file_22 <- file.path(root_22, "Results", "suitability_change", "tables",
                               "climatic_transition_areas_km2.csv")

write_22 <- function(x, f) utils::write.csv(x, file.path(output_dir_22, f),
                                         row.names = FALSE, na = "NA")
area_22 <- function(x) sum(as.numeric(sf::st_area(x))) / 1e6
map_22 <- function(x, nm) {
  if (!isTRUE(write_maps_22) || nrow(x) == 0) return(invisible(NULL))
  sf::st_write(x, file.path(output_dir_22, paste0(nm, ".gpkg")),
               layer = nm, delete_layer = TRUE, quiet = TRUE)
  invisible(NULL)
}

# 2. Read the complete occurrence CSV ---------------------------------------
# All distinct coordinate pairs are used unchanged for the current catchment assignment.
if (!file.exists(occ_file_22)) stop("Missing occurrence file: ", occ_file_22)
read_occ_22 <- function(path) {
  for (sep in c(";", ",")) {
    d <- tryCatch(utils::read.table(path, header=TRUE, sep=sep,
       stringsAsFactors=FALSE, check.names=FALSE, quote='"',
       comment.char=""), error=function(e) NULL)
    if (!is.null(d)) {
      nm <- tolower(trimws(sub("^\ufeff", "", names(d))))
      if (all(c("long","lat") %in% nm)) {
        xy <- data.frame(long = suppressWarnings(as.numeric(d[[match("long",nm)]])),
                         lat = suppressWarnings(as.numeric(d[[match("lat",nm)]])))
        return(xy)
      }
    }
  }
  stop("Occurrence CSV must contain long and lat columns: ", path)
}
occ_raw_22 <- read_occ_22(occ_file_22)
if(nrow(occ_raw_22)<3L) stop("At least three occurrence records are required.")
stopifnot(all(is.finite(occ_raw_22$long)), all(is.finite(occ_raw_22$lat)),
          all(abs(occ_raw_22$long) <= 180), all(abs(occ_raw_22$lat) <= 90))
occ_22 <- unique(occ_raw_22)
stopifnot(nrow(occ_22)>=3L)
occ_22$input_row <- which(!duplicated(occ_raw_22))
occ_22$record_id <- sprintf("OCC%02d",seq_len(nrow(occ_22)))
occ_ll_22 <- sf::st_as_sf(occ_22, coords=c("long","lat"), crs=4326, remove=FALSE)
write_22(data.frame(input_file=occ_file_22,raw_records=nrow(occ_raw_22),
  unique_coordinates=nrow(occ_22),exact_duplicates=nrow(occ_raw_22)-nrow(occ_22)),
  "22_occurrence_input_summary.csv")
cat("\nOCCURRENCE INPUT SUMMARY:\n")
cat("Raw records:",nrow(occ_raw_22)," Unique coordinates:",nrow(occ_22),"\n")

# 3. Catchment assignment and climatic suitability analysis ---------------

drainage_labels_22 <- c("6080010290"="Pecem/Cauipe","6080010180"="Baleia",
  "6080010170"="Aracatiacu","6080010190"="Mundau","6080010280"="Anil",
  "6080010100"="Acarau","6080010380"="Pacoti")
{
  inputs <- c(basin_file_22, land_file_22, current_file_22, binary_file_22, transition_file_22)
  if (any(!file.exists(inputs))) stop("Missing inputs: ",
       paste(inputs[!file.exists(inputs)],collapse=", "))
  cat("\nHydroBASINS source: ",basin_file_22,"\n",sep="")
  basin_raw_22 <- sf::st_read(basin_file_22,quiet=TRUE)
  if (is.na(sf::st_crs(basin_raw_22))) stop("Missing CRS in HydroBASINS input. Verify original metadata.")
  fld <- which(toupper(names(basin_raw_22)) == "HYBAS_ID")
  if (length(fld)!=1L) stop("HYBAS_ID is absent in the selected vector.")
  id <- trimws(as.character(basin_raw_22[[fld]]))
  # Discover occupied polygons from ALL coordinates, against the full layer.
  # Use native CRS and GEOS for the initial point/polygon spatial index;
  # restore the user's s2 setting after this step. Recheck in metric CRS.
  find_candidates_22 <- function(points,polygons) {
    p <- sf::st_transform(points,sf::st_crs(polygons))
    if(isTRUE(sf::st_is_longlat(polygons))) {
      old_s2 <- sf::sf_use_s2()
      on.exit(suppressMessages(sf::sf_use_s2(old_s2)),add=TRUE)
      suppressMessages(sf::sf_use_s2(FALSE))
    }
    suppressMessages(sf::st_intersects(p,polygons))
  }
  initial_joins <- find_candidates_22(occ_ll_22,basin_raw_22)
  initial_audit <- data.frame(record_id=occ_22$record_id,
      input_row=occ_22$input_row, n_intersecting_features=lengths(initial_joins),
      candidate_HYBAS_IDs=vapply(initial_joins,function(j)
        paste(unique(id[j]),collapse=";"),character(1)))
  write_22(initial_audit,"22_catchment_initial_spatial_assignment.csv")
  if(any(lengths(initial_joins)==0L))
    stop("Some input occurrences do not intersect HydroBASINS. Inspect initial spatial assignment.")
  occupied_ids <- sort(unique(id[unlist(initial_joins,use.names=FALSE)]))
  if(anyNA(occupied_ids) || any(!nzchar(occupied_ids)))
    stop("A spatially matched polygon has missing HYBAS_ID.")
  selected <- basin_raw_22[id %in% occupied_ids,]
  selected$HYBAS_ID <- id[id %in% occupied_ids]
  selected <- sf::st_make_valid(sf::st_transform(selected,legacy_crs_22))
  geoms <- lapply(occupied_ids,function(z)
    sf::st_union(sf::st_geometry(selected[selected$HYBAS_ID==z,]))[[1]])
  label <- unname(drainage_labels_22[occupied_ids])
  label[is.na(label)] <- paste0("HYBAS_",occupied_ids[is.na(label)])
  basins_m_22 <- sf::st_sf(HYBAS_ID=occupied_ids,drainage=label,
                          geometry=sf::st_sfc(geoms,crs=sf::st_crs(legacy_crs_22)))
  stopifnot(all(sf::st_is_valid(basins_m_22)),!any(sf::st_is_empty(basins_m_22)))
  occ_m_22 <- sf::st_transform(occ_ll_22,legacy_crs_22)
  joins <- sf::st_intersects(occ_m_22,basins_m_22)
  ji <- vapply(joins,function(v) if(length(v)==1L) v else NA_integer_,integer(1))
  assignment_22 <- data.frame(record_id=occ_m_22$record_id,input_row=occ_m_22$input_row,
    intersects_n_basins=lengths(joins),geometric_HYBAS_ID=basins_m_22$HYBAS_ID[ji],
    geometric_drainage=basins_m_22$drainage[ji],
    stringsAsFactors=FALSE)
  write_22(assignment_22,"22_occurrence_geometric_assignment.csv")
  if(anyNA(ji) || length(unique(ji)) != nrow(basins_m_22))
    stop("An occurrence does not have a unique spatial catchment assignment. Review the geometric audit.")
  assignment_22$HYBAS_ID <- assignment_22$geometric_HYBAS_ID
  assignment_22$assignment_method <- "spatial_intersection"
  assignment_22$assignment_reason <- NA_character_
  if(nrow(hydrological_correction_22)>0L) {
    for(k in seq_len(nrow(hydrological_correction_22))) {
      correction <- hydrological_correction_22[k,]
      hit <- which(assignment_22$record_id==correction$record_id &
                   assignment_22$input_row==correction$input_row &
                   assignment_22$geometric_HYBAS_ID==correction$geometric_HYBAS_ID)
      if(length(hit)!=1L) stop("The documented manual catchment correction no longer matches the source record; review parameters.")
      if(!correction$assigned_HYBAS_ID %in% basins_m_22$HYBAS_ID)
        stop("The reviewed receiving catchment was not identified in the spatial assignment.")
      assignment_22$HYBAS_ID[hit] <- correction$assigned_HYBAS_ID
      assignment_22$assignment_method[hit] <- "hydrological_assignment"
      assignment_22$assignment_reason[hit] <- correction$reason
    }
  }
  geometric_n_22 <- nrow(basins_m_22)
  # Keep only catchments with at least one retained, hydrologically assigned
  # occurrence. The removed polygon contributes NO suitable or total area.
  basins_m_22 <- basins_m_22[basins_m_22$HYBAS_ID %in% assignment_22$HYBAS_ID,]
  ji <- match(assignment_22$HYBAS_ID,basins_m_22$HYBAS_ID)
  stopifnot(!anyNA(ji),length(unique(ji))==nrow(basins_m_22))
  assignment_22$drainage_hydrobasins <- basins_m_22$drainage[ji]
  write_22(assignment_22,"22_occurrence_catchment_audit.csv")
  write_22(assignment_22[assignment_22$assignment_method=="hydrological_assignment",],
           "22_hydrological_correction.csv")
  print(assignment_22,row.names=FALSE)
  cat("\nCatchments: geometric =",geometric_n_22,
      "; hydrologically assigned =",nrow(basins_m_22),"\n")
  poly_areas <- as.numeric(sf::st_area(basins_m_22))/1e6
  union_area <- area_22(sf::st_union(sf::st_geometry(basins_m_22)))
  stopifnot(abs(sum(poly_areas)-union_area) <= area_tol_22)
  occ_m_22$geometric_HYBAS_ID <- assignment_22$geometric_HYBAS_ID
  occ_m_22$HYBAS_ID <- assignment_22$HYBAS_ID
  occ_m_22$assignment_method <- assignment_22$assignment_method
  occ_m_22$assignment_reason <- assignment_22$assignment_reason

  # 3A. Inspect and prepare the geographic reference mask.
  # Export the attributes so its geographic coverage can be checked.
  land_raw <- sf::st_read(land_file_22,quiet=TRUE)
  if(is.na(sf::st_crs(land_raw))) stop("Missing CRS in BIO_21_BR_CEM. Verify original metadata.")
  attr <- sf::st_drop_geometry(land_raw)
  inv <- do.call(rbind,lapply(names(attr),function(nm){
    vals <- unique(as.character(attr[[nm]]))
    if(length(vals)<=100L) {
      data.frame(field=nm,value=vals,
        features=vapply(vals,function(v) if(is.na(v)) sum(is.na(attr[[nm]])) else
          sum(as.character(attr[[nm]])==v,na.rm=TRUE),integer(1)))
    } else {
      data.frame(field=nm,value=paste0("[",length(vals)," distinct values]"),
        features=nrow(attr))
    }
  }))
  if(!is.null(inv)) write_22(inv,"22_reference_mask_attributes.csv")
  if (!is.null(mask_field_22)) {
    if(!mask_field_22 %in% names(land_raw) || is.null(mask_values_22))
      stop("Specify a valid mask_field_22 and mask_values_22.")
    land_raw <- land_raw[as.character(land_raw[[mask_field_22]]) %in% mask_values_22,]
  }
  stopifnot(nrow(land_raw)>0)
  # Reduce overlay work by cropping to an expanded bounding rectangle around
  # the occupied catchments, outside the envelope of every analysis feature.
  box <- sf::st_bbox(basins_m_22)
  box[c("xmin","ymin")] <- box[c("xmin","ymin")] - 20000
  box[c("xmax","ymax")] <- box[c("xmax","ymax")] + 20000
  # Crop the original reference geometry in the same metric CRS, with a
  # margin surrounding every possible envelope of the occupied catchments.
  mask_m <- sf::st_make_valid(sf::st_transform(land_raw,legacy_crs_22))
  mask_m <- suppressWarnings(sf::st_crop(mask_m,box))
  stopifnot(nrow(mask_m)>0)
  mask_union <- sf::st_make_valid(sf::st_union(sf::st_geometry(mask_m)))
  if (isTRUE(write_maps_22)) map_22(sf::st_sf(
    source="BIO_21_BR_CEM_reference_mask",geometry=mask_union),"22_reference_mask_local")

  # 3B. Reconcile the binary map with script 05 before extracting
  # suitable patches. Exact threshold, zero mismatch, no resampling.
  cur <- terra::rast(current_file_22)
  bin <- terra::rast(binary_file_22)
  stopifnot(terra::nlyr(cur)==1L,terra::nlyr(bin)==1L,
            terra::compareGeom(cur,bin,stopOnError=FALSE))
  v <- as.numeric(terra::values(cur,mat=FALSE))
  bv <- as.numeric(terra::values(bin,mat=FALSE))
  valid <- is.finite(v)
  stopifnot(all(valid==is.finite(bv)),all(bv[valid] %in% c(0,1)),
            all(v[valid]>=0 & v[valid]<=1))
  expected <- v[valid] > p10_22
  mismatch <- sum(as.integer(expected)!=bv[valid])
  a <- terra::cellSize(cur,unit="km",mask=FALSE)
  av <- as.numeric(terra::values(a,mat=FALSE))
  area_current <- sum(av[valid][expected])
  transition_22 <- utils::read.csv(transition_file_22)
  reference_areas_22 <- transition_22$current_suitable_km2
  stopifnot(length(reference_areas_22) > 0L,
            all(is.finite(reference_areas_22)),
            all(abs(reference_areas_22 - area_current) <= area_tol_22))
  raster_audit_22 <- data.frame(p10_full_precision=sprintf("%.17g",p10_22),
    valid_cells=sum(valid),classification_mismatch=mismatch,
    suitable_cells=sum(expected),suitable_area_km2=area_current,
    audit_passed=mismatch==0L && any(valid) && is.finite(area_current))
  write_22(raster_audit_22,"22_current_raster_audit.csv")
  print(raster_audit_22,row.names=FALSE)
  if(!raster_audit_22$audit_passed) stop("Current raster is inconsistent with script 05.")

  # 3C. Polygonize native climate cells, intersect with
  # HydroBASINS and then the reference mask. No interpolation or center-cell
  # approximation. Both evaluated and suitable areas are recorded so missing
  # climate data cannot silently be interpreted as unsuitable.
  basins_ll <- sf::st_transform(basins_m_22,terra::crs(bin))
  cropped <- terra::crop(bin,terra::vect(basins_ll),snap="out")
  suitable <- terra::ifel(cropped==1,1,NA)
  evaluate <- terra::ifel(!is.na(cropped),1,NA)
  to_geom <- function(r) {
    z <- terra::global(r,"sum",na.rm=TRUE)[1,1]
    if(!is.finite(z) || z<=0) return(sf::st_sfc(crs=sf::st_crs(legacy_crs_22)))
    p <- terra::as.polygons(r,aggregate=TRUE,na.rm=TRUE)
    pp <- sf::st_make_valid(sf::st_transform(sf::st_as_sf(p),legacy_crs_22))
    sf::st_union(sf::st_geometry(pp))
  }
  suit_geom <- to_geom(suitable)
  valid_geom <- to_geom(evaluate)
  clip_geom <- function(x,y) {
    if(length(x)==0L || length(y)==0L || all(sf::st_is_empty(x)) ||
         all(sf::st_is_empty(y))) return(sf::st_sfc(crs=sf::st_crs(legacy_crs_22)))
    z <- suppressWarnings(sf::st_intersection(x,y))
    if (!length(z)) return(z)
    z <- z[!sf::st_is_empty(z)]
    if(!length(z)) return(z)
    types <- as.character(sf::st_geometry_type(z))
    is_poly <- types %in% c("POLYGON","MULTIPOLYGON","GEOMETRYCOLLECTION")
    if(!any(is_poly)) return(sf::st_sfc(crs=sf::st_crs(legacy_crs_22)))
    z <- z[is_poly]
    if(any(types[is_poly]=="GEOMETRYCOLLECTION"))
      z <- suppressWarnings(sf::st_collection_extract(z,"POLYGON"))
    if(!length(z)) return(z)
    sf::st_make_valid(sf::st_union(z))
  }
  pieces_22 <- vector("list",nrow(basins_m_22))
  summary_rows_22 <- vector("list",nrow(basins_m_22))
  for(i in seq_len(nrow(basins_m_22))) {
    b <- sf::st_geometry(basins_m_22[i,])
    b_mask <- clip_geom(b,mask_union)
    evaluated_raw <- clip_geom(b,valid_geom)
    evaluated_mask <- clip_geom(b_mask,valid_geom)
    suitable_raw <- clip_geom(b,suit_geom)
    suitable_mask <- clip_geom(b_mask,suit_geom)
    ev <- area_22(evaluated_mask); su <- area_22(suitable_mask)
    stopifnot(su <= ev+area_tol_22,ev <= poly_areas[i]+area_tol_22,
              su <= area_22(suitable_raw)+area_tol_22)
    if(length(suitable_mask)>0 && !all(sf::st_is_empty(suitable_mask))) {
      pieces_22[[i]] <- sf::st_sf(
        HYBAS_ID=basins_m_22$HYBAS_ID[i],drainage=basins_m_22$drainage[i],
        geometry=suitable_mask)
    }
    summary_rows_22[[i]] <- data.frame(HYBAS_ID=basins_m_22$HYBAS_ID[i],
      drainage=basins_m_22$drainage[i],occurrence_records=sum(ji==i),
      catchment_area_km2=poly_areas[i],
      reference_mask_within_catchment_km2=area_22(b_mask),
      climate_evaluated_unclipped_km2=area_22(evaluated_raw),
      climate_evaluated_km2=ev,climatically_suitable_unclipped_km2=area_22(suitable_raw),
      climatically_suitable_km2=su,
      evaluated_percent_of_catchment=100*ev/poly_areas[i],
      suitable_percent_of_catchment=100*su/poly_areas[i],
      suitable_percent_of_evaluated=if(ev>0) 100*su/ev else NA_real_)
  }
  basin_summary_22 <- do.call(rbind,summary_rows_22)
  write_22(basin_summary_22,"22_catchment_suitability.csv")
  total_22 <- data.frame(occupied_catchments=nrow(basin_summary_22),
    geometrically_intersected_catchments=geometric_n_22,
    hydrological_corrections=sum(assignment_22$assignment_method=="hydrological_assignment"),
    input_occurrences=sum(basin_summary_22$occurrence_records),
    total_catchment_area_km2=sum(basin_summary_22$catchment_area_km2),
    reference_mask_within_catchments_km2=sum(basin_summary_22$reference_mask_within_catchment_km2),
    climate_evaluated_km2=sum(basin_summary_22$climate_evaluated_km2),
    climatically_suitable_unclipped_km2=sum(basin_summary_22$climatically_suitable_unclipped_km2),
    climatically_suitable_km2=sum(basin_summary_22$climatically_suitable_km2))
  total_22$evaluated_percent_of_catchments <- 100*total_22$climate_evaluated_km2/
    total_22$total_catchment_area_km2
  total_22$suitable_percent_of_catchments <- 100*total_22$climatically_suitable_km2/
    total_22$total_catchment_area_km2
  total_22$suitable_percent_of_evaluated <- if(total_22$climate_evaluated_km2>0)
    100*total_22$climatically_suitable_km2/total_22$climate_evaluated_km2 else NA_real_
  total_22$area_crs <- legacy_crs_22
  write_22(total_22,"22_catchment_totals.csv")
  cat("\nCLIMATIC SUITABILITY WITHIN OCCUPIED CATCHMENTS:\n")
  print(basin_summary_22,row.names=FALSE)
  print(total_22,row.names=FALSE)

  # 3D. Construct the previous-assessment, current catchment and
  # complementary suitable-patch spatial envelopes.
  envelope_22 <- function(geometry,label) {
    if(length(geometry)==0 || all(sf::st_is_empty(geometry))) {
      return(data.frame(metric=label,raw_km2=0,reference_mask_clipped_km2=0))
    }
    h <- sf::st_convex_hull(sf::st_union(geometry))
    hc <- clip_geom(h,mask_union)
    map_22(sf::st_sf(metric=label,geometry=h),paste0("22_",label,"_raw"))
    if(length(hc)>0 && !all(sf::st_is_empty(hc)))
      map_22(sf::st_sf(metric=label,geometry=hc),paste0("22_",label,"_mask_clipped"))
    data.frame(metric=label,raw_km2=area_22(h),reference_mask_clipped_km2=area_22(hc))
  }
  stopifnot(all(previous_ids_22 %in% basins_m_22$HYBAS_ID))
  previous_basins_22 <- basins_m_22[basins_m_22$HYBAS_ID %in% previous_ids_22, ]
  previous_envelope <- envelope_22(sf::st_geometry(previous_basins_22),
                                    "previous_assessment_catchment_envelope")
  map_22(previous_basins_22, "22_previous_assessment_catchments")
  full_envelope <- envelope_22(sf::st_geometry(basins_m_22),"current_catchment_envelope")
  pieces_22 <- Filter(Negate(is.null),pieces_22)
  if(length(pieces_22)) {
    patches <- do.call(rbind,pieces_22)
    patch_union <- sf::st_union(sf::st_geometry(patches))
    stopifnot(abs(area_22(patch_union)-total_22$climatically_suitable_km2)<=area_tol_22)
    suitable_envelope <- envelope_22(patch_union,"model_suitable_patch_envelope")
    map_22(patches,"22_climatically_suitable_within_catchments")
  } else {
    suitable_envelope <- data.frame(metric="model_suitable_patch_envelope",
      raw_km2=0,reference_mask_clipped_km2=0)
  }
  complement_22 <- rbind(previous_envelope, full_envelope, suitable_envelope)
  before <- previous_envelope$reference_mask_clipped_km2
  current <- full_envelope$reference_mask_clipped_km2
  suitable_area <- suitable_envelope$reference_mask_clipped_km2
  stopifnot(before > 0, current > 0,
            current >= before - area_tol_22,
            suitable_area <= current + area_tol_22)
  write_22(data.frame(previous_assessment_envelope_km2 = before,
    updated_catchment_envelope_km2 = current,
    suitable_patch_envelope_km2 = suitable_area,
    catchment_envelope_increase_percent = 100 * (current - before) / before,
    suitable_envelope_reduction_percent = 100 * (current - suitable_area) / current,
    previous_catchment_ids = paste(previous_ids_22, collapse = ";")),
    "22_envelope_comparison.csv")
  complement_22$area_crs <- legacy_crs_22
  complement_22$interpretation <- "Complementary spatial envelope, not EOO or AOH"
  write_22(complement_22,"22_complementary_envelopes.csv")
  for(nm in setdiff(names(basin_summary_22),c("HYBAS_ID","drainage")))
    basins_m_22[[nm]] <- basin_summary_22[[nm]]
  map_22(basins_m_22,"22_occupied_catchments")
  map_22(occ_m_22,"22_occurrences_with_hybas_id")
  cat("\nCOMPLEMENTARY ENVELOPES (NOT EOO):\n")
  print(complement_22,row.names=FALSE)
  if(is.null(mask_field_22)) message("BIO_21_BR_CEM full union used as the reference mask.")
}
write_22(data.frame(status="complete",occurrence_file=occ_file_22,
  n_records=nrow(occ_ll_22),catchments_completed=TRUE,
  basin_file=basin_file_22,
  reference_mask=land_file_22,
  reference_mask_field=if(is.null(mask_field_22)) "all_features_union" else mask_field_22,
  reference_mask_values=if(is.null(mask_values_22)) NA_character_ else paste(mask_values_22,collapse=";"),
  legacy_area_crs=legacy_crs_22,
  p10_full_precision=sprintf("%.17g",p10_22),
  hydrological_corrections=sum(assignment_22$assignment_method=="hydrological_assignment"),
  note="All distinct source coordinates retained; documented hydrological catchment correction only; no automatic risk category"),
  "22_run_summary.csv")
cat("\nCompleted. Results in: ",output_dir_22,"\n",sep="")
