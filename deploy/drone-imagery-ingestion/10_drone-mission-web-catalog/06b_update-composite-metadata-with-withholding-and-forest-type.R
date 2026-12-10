# Purpose: Add columns to the composite mission metadata (compiled by 05b) that specify:
# 1. Whether each constituent mission is to be withheld from broad-scale ML training
#    (withhold_from_training), based on the withholding list. This supersedes the
#    withheld_from_training column carried over from Baserow, which is dropped. The composite web
#    catalog flags a composite as withheld if any of its constituent missions is withheld.
# 2. Whether each composite is in the focal forest type where the tree species prediction model was
#    trained (in_focal_forest_type_derived). A composite is in the focal forest type if the centroid
#    of its footprint (the union of its constituent mission polygons) falls within the focal forest
#    type polygon. The same value is set on every row (constituent mission) of a composite. This is
#    used to determine whether to display tree species predictions in the composite web catalog.

library(sf)
library(tidyverse)

source("deploy/drone-imagery-ingestion/00_set-constants.R")

composite_metadata = st_read(COMPOSITE_MISSION_METADATA_FILEPATH)

missions_to_withhold = read_csv(MISSIONS_TO_WITHHOLD_FILEPATH)$mission_id

focal_forest_type_polygon = st_read(FOCAL_FOREST_TYPE_POLYGON_FILEPATH) |>
  st_make_valid() |>
  st_union()

# For each composite, union the constituent mission polygons and determine whether the centroid of
# the union falls within the focal forest type polygon. Computed in the (projected) CRS of the focal
# forest type polygon.
composite_forest_type = composite_metadata |>
  select(composite_id) |>
  st_transform(st_crs(focal_forest_type_polygon)) |>
  st_make_valid() |>
  group_by(composite_id) |>
  summarize() |>
  st_set_agr("constant") |> # composite_id is constant over each footprint
  st_centroid()

composite_forest_type = composite_forest_type |>
  mutate(in_focal_forest_type_derived = as.vector(
    st_intersects(composite_forest_type, focal_forest_type_polygon, sparse = FALSE)
  )) |>
  st_drop_geometry()

composite_metadata = composite_metadata |>
  select(-any_of(c(
    "withheld_from_training", "withhold_from_training", "in_focal_forest_type_derived"
  ))) |>
  mutate(withhold_from_training = mission_id %in% missions_to_withhold) |>
  left_join(composite_forest_type, by = "composite_id") |>
  select(everything()) # to get geom back at the end

cat(sprintf(
  "Composites with a withheld mission: %d of %d\n",
  n_distinct(composite_metadata$composite_id[composite_metadata$withhold_from_training]),
  n_distinct(composite_metadata$composite_id)
))
cat(sprintf(
  "Composites in focal forest type: %d of %d\n",
  sum(composite_forest_type$in_focal_forest_type_derived), nrow(composite_forest_type)
))

st_write(composite_metadata, COMPOSITE_MISSION_METADATA_FILEPATH, delete_dsn = TRUE)
