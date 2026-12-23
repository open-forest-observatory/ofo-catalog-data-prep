# Purpose: Make an image-points gpkg for the focal project(s) where each point carries only the
# HTTP URL of its loose (unzipped) raw image file, as produced by unzip-mission-images.R.
#
# Workflow:
#   1. Download the compiled mission metadata ({remote_path}/metadata-missions-compiled.gpkg) and
#      get the IDs of the missions in PROJECT_IDS
#   2. Download the compiled image metadata ({remote_path}/metadata-images-compiled.gpkg) and read
#      only the rows for those missions
#   3. Drop every attribute except the geometry and add `image_url`:
#        {URL_PREFIX}{mission_id}/images/full/{image_path_ofo without its leading mission_id/}
#      This works because each mission's image zip holds the contents of its sorted-imagery folder
#      ({mission_id}/), and unzip-mission-images.R unzips it to {mission_id}/images/full/.
#   4. Write the result to a local gpkg
#
# Assumes the rclone remote is already configured on this machine. If the rclone config is
# password-protected, run from the command line with `Rscript` (so rclone can prompt) or set
# RCLONE_CONFIG_PASS in the environment first.
#
# Usage (from the repo root):
#   Rscript deploy/drone-imagery-ingestion/one-offs/make-project-image-urls.R \
#     [remote_path] [--projects=20260520-0011] [--out=/path/to/output.gpkg]
#
#   remote_path: rclone remote path containing the compiled metadata files, e.g.
#     "js2s3:/ofo-public/drone/missions_03/". Defaults to RCLONE_REMOTE:REMOTE_MISSIONS_DIR from
#     00_set-constants.R.
#   --projects: comma-separated project IDs to include. Defaults to PROJECT_IDS.
#   --out: output gpkg path. Defaults to {TEMPDIR}/project-image-urls/{project IDs}_image-urls.gpkg

library(sf)
library(tidyverse)

source("deploy/drone-imagery-ingestion/00_set-constants.R")


# ---- Configuration

URL_PREFIX = "https://util.focal-lab.org/swift/v1/ofo-public/drone/missions_03/"
COMPILED_MISSION_METADATA_FILENAME = "metadata-missions-compiled.gpkg"
COMPILED_IMAGE_METADATA_FILENAME = "metadata-images-compiled.gpkg"
MISSION_ID_COL = "mission_id"
PROJECT_ID_COL = "project_id"
IMAGE_PATH_COL = "image_path_ofo"
FULL_SUBDIR = "full"
# Only missions in these projects are included (overridable with --projects)
PROJECT_IDS = c("20260520-0011")

args = commandArgs(trailingOnly = TRUE)

get_flag_value = function(args, flag) {
  hit = args[startsWith(args, paste0(flag, "="))]
  if (length(hit) == 0) return(NULL)
  sub(paste0("^", flag, "="), "", hit[1])
}
PROJECTS_ARG = get_flag_value(args, "--projects")
if (!is.null(PROJECTS_ARG)) PROJECT_IDS = trimws(strsplit(PROJECTS_ARG, ",")[[1]])

positional_args = args[!startsWith(args, "--")]
REMOTE_PATH = if (length(positional_args) > 0) {
  positional_args[1]
} else {
  paste0(RCLONE_REMOTE, ":", REMOTE_MISSIONS_DIR)
}
if (!endsWith(REMOTE_PATH, "/")) REMOTE_PATH = paste0(REMOTE_PATH, "/")

WORK_DIR = file.path(TEMPDIR, "project-image-urls")
OUT_FILEPATH = get_flag_value(args, "--out")
if (is.null(OUT_FILEPATH)) {
  OUT_FILEPATH = file.path(WORK_DIR, paste0(paste(PROJECT_IDS, collapse = "_"), "_image-urls.gpkg"))
}

RCLONE_TRANSFER_FLAGS = "--retries 5 --retries-sleep=15s"

cat("Remote path:", REMOTE_PATH, "\n")
cat("Project IDs:", paste(PROJECT_IDS, collapse = ", "), "\n")
cat("URL prefix:", URL_PREFIX, "\n")
cat("Output:", OUT_FILEPATH, "\n\n")


# ---- Functions

# Download one file from the remote path to the work dir; return the local path
download_from_remote = function(filename) {
  remote = paste0(REMOTE_PATH, filename)
  local = file.path(WORK_DIR, filename)
  unlink(local)
  cat("Downloading", remote, "\n")
  command = paste("rclone copyto", shQuote(remote), shQuote(local), "--progress", RCLONE_TRANSFER_FLAGS)
  exit_code = system(command)
  if (exit_code != 0) stop("rclone download of ", remote, " failed with exit code ", exit_code)
  local
}

check_cols = function(df, cols, what) {
  missing_cols = setdiff(cols, names(df))
  if (length(missing_cols) > 0) {
    stop(what, " is missing column(s): ", paste(missing_cols, collapse = ", "))
  }
}

get_single_layer = function(path) {
  layers = st_layers(path)$name
  if (length(layers) != 1) {
    stop("Expected exactly 1 layer in ", path, ", found ", length(layers), ": ", paste(layers, collapse = ", "))
  }
  layers[1]
}


# ---- Processing

dir.create(WORK_DIR, recursive = TRUE, showWarnings = FALSE)

# 1. Missions in the focal project(s)
local_missions = download_from_remote(COMPILED_MISSION_METADATA_FILENAME)
mission_metadata = st_read(local_missions, quiet = TRUE) |> st_drop_geometry()
check_cols(mission_metadata, c(MISSION_ID_COL, PROJECT_ID_COL), "Compiled mission metadata")

in_projects = mission_metadata[[PROJECT_ID_COL]] %in% PROJECT_IDS
project_missions = unique(as.character(mission_metadata[[MISSION_ID_COL]][in_projects]))
if (length(project_missions) == 0) {
  stop("No missions found with project ID in: ", paste(PROJECT_IDS, collapse = ", "))
}
cat("Missions in project(s):", length(project_missions), "\n\n")


# 2. Image points for those missions. Filter in the SQL query so the full (large) table isn't read
# into memory.
local_images = download_from_remote(COMPILED_IMAGE_METADATA_FILENAME)
layer = get_single_layer(local_images)
query = paste0(
  "SELECT * FROM \"", layer, "\" WHERE \"", MISSION_ID_COL, "\" IN (",
  paste0("'", project_missions, "'", collapse = ", "), ")"
)
images = st_read(local_images, query = query, quiet = TRUE)
check_cols(images, c(MISSION_ID_COL, IMAGE_PATH_COL), "Compiled image metadata")
if (nrow(images) == 0) stop("No images found for the project's missions")

missions_without_images = setdiff(project_missions, as.character(images[[MISSION_ID_COL]]))
if (length(missions_without_images) > 0) {
  warning(
    length(missions_without_images), " mission(s) in the project(s) have no images in the compiled ",
    "image metadata: ", paste(missions_without_images, collapse = ", ")
  )
}


# 3. Build the URL, then drop all other attributes
mission_ids = as.character(images[[MISSION_ID_COL]])
image_paths = images[[IMAGE_PATH_COL]]
mission_prefix = paste0(mission_ids, "/")
if (!all(startsWith(image_paths, mission_prefix))) {
  bad = image_paths[!startsWith(image_paths, mission_prefix)]
  stop(
    length(bad), " image paths don't start with their mission ID, e.g.: ",
    paste(head(bad, 3), collapse = ", ")
  )
}
path_in_zip = substring(image_paths, nchar(mission_prefix) + 1)

image_urls = st_sf(
  image_url = paste0(
    URL_PREFIX, mission_ids, "/images/", FULL_SUBDIR, "/",
    # Percent-encode anything unsafe in a URL (e.g. spaces), keeping the "/" separators
    URLencode(path_in_zip, reserved = FALSE)
  ),
  geometry = st_geometry(images)
)

cat("Images:", nrow(image_urls), "\n")
cat("Example URLs:\n")
cat(paste0("  ", head(image_urls$image_url, 3)), sep = "\n")


# 4. Write output and clean up
dir.create(dirname(OUT_FILEPATH), recursive = TRUE, showWarnings = FALSE)
st_write(image_urls, OUT_FILEPATH, delete_dsn = TRUE, quiet = TRUE)
cat("\nWritten to", OUT_FILEPATH, "\n")

unlink(local_missions)
unlink(local_images)
