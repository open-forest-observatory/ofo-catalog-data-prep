# Purpose: Add columns to the mission metadata that specify:
# 1. Whether the mission is to be withheld from broad-scale ML training
# 2. Whether the mission is in the focal forest type where the tree species prediction model was
#    trained (in_focal_forest_type_derived). A mission is in the focal forest type if the centroid of
#    its polygon falls within the focal forest type polygon. This is used to determine whether to
#    display tree species predictions in the web catalog.

library(sf)
library(tidyverse)

source("deploy/drone-imagery-ingestion/00_set-constants.R")

mission_metadata = st_read(POST_CURATION_MISSION_METADATA_FILEPATH) # Changed this from MISSION_METADATA_FILEPATH

missions_to_withhold = read_csv(MISSIONS_TO_WITHHOLD_FILEPATH)$mission_id

focal_forest_type_polygon = st_read(FOCAL_FOREST_TYPE_POLYGON_FILEPATH) |>
  st_make_valid() |>
  st_union()

# Columns carried over from the Baserow export that are empty, internal to Baserow, or superseded
# (withheld_from_training is superseded by withhold_from_training). Temporary fix: drop them here
# at the final export rather than upstream.
leftover_baserow_cols = c(
  "calibration_panel_reflectance", "calibration_panel_id", "x_offset", "y_offset", "curation",
  "gcps.ground", "gcps-ground", "dataset.associations...datasets.imagery",
  "dataset-associations - datasets-imagery", "Created.on", "Created on", "date_modified",
  "withheld_from_training",
  # Vestigial per-sub-mission image count from an earlier pipeline version
  "n_images"
)

# All columns arrive as text (05_get-all-mission-metadata.R casts them so that multi-valued
# contributed columns combine across missions). The _derived columns are never multi-valued, so
# restore their native types. Times and datetimes stay as text: they have no time zone and some
# missions recorded local time while others recorded UTC, so storing them as datetimes would imply
# a time zone that isn't known.
restore_derived_col_types = function(mission_metadata) {
  derived_cols = grep("_derived$", names(mission_metadata), value = TRUE)
  converted = mission_metadata |>
    st_drop_geometry() |>
    select(all_of(derived_cols)) |>
    type_convert(col_types = cols(.default = col_guess()))
  keep_as_text = names(converted)[sapply(converted, function(x) inherits(x, c("POSIXct", "hms", "difftime")))]
  derived_cols = setdiff(derived_cols, keep_as_text)
  mission_metadata[derived_cols] = converted[derived_cols]
  mission_metadata
}

# Determine, for each mission, whether the centroid of its polygon falls within the focal forest type
# polygon. The centroid is computed in the (projected) CRS of the focal forest type polygon.
is_in_focal_forest_type = function(mission_metadata, focal_forest) {
  centroids = mission_metadata |>
    st_geometry() |>
    st_transform(st_crs(focal_forest)) |>
    st_make_valid() |>
    st_centroid()
  as.vector(st_intersects(centroids, focal_forest, sparse = FALSE))
}

mission_metadata = restore_derived_col_types(mission_metadata)

mission_metadata = mission_metadata |>
  mutate(
    withhold_from_training = mission_id %in% missions_to_withhold,
    in_focal_forest_type_derived = is_in_focal_forest_type(mission_metadata, focal_forest_type_polygon)
  ) |>
  select(-any_of(leftover_baserow_cols)) |>
  select(everything()) # to get geom back at the end

st_write(mission_metadata, POST_CURATION_MISSION_METADATA_FILEPATH, delete_dsn = TRUE) # Changed this from MISSION_METADATA_FILEPATH
