# Purpose: Find all *_mission-metadata.gpkg files on the object store under a given remote path and
# set their `license` attribute to a new value (default 'CC-BY-SA 4.0'), then re-upload the
# modified files in place.
#
# Workflow:
#   1. List all matching files under the remote path (rclone lsf)
#   2. Download them to a local temp dir, preserving relative paths (rclone copy --include)
#   3. For each file, set the `license` column; files already at the target value, or belonging to
#      an excluded project (EXCLUDE_PROJECT_IDS), are skipped
#   4. Upload only the modified files back to the same relative paths (rclone copy)
#   5. Write a CSV log of what was done to each file
#
# Assumes the rclone remote is already configured on this machine. If the rclone config is
# password-protected, run from the command line with `Rscript` (so rclone can prompt) or set
# RCLONE_CONFIG_PASS in the environment first.
#
# Usage (from the repo root):
#   Rscript deploy/drone-imagery-ingestion/08_metadata-updates/01_update-mission-metadata-license.R \
#     [remote_path] [--dry-run]
#
#   remote_path: rclone remote path to search, e.g. "js2s3:/ofo-public/drone/missions_03/".
#     Defaults to RCLONE_REMOTE:REMOTE_MISSIONS_DIR from 00_set-constants.R.
#   --dry-run: download and modify files locally and write the log, but do not upload.

library(sf)
library(tidyverse)

source("deploy/drone-imagery-ingestion/00_set-constants.R")


# ---- Configuration

NEW_LICENSE = "CC-BY-SA 4.0"
FILE_PATTERN = "*_mission-metadata.gpkg"
LICENSE_COL = "license"
PROJECT_ID_COL = "project_id"
# Missions belonging to these projects are left untouched (20200211-0008 is the NRS project)
EXCLUDE_PROJECT_IDS = c("20200211-0008")

args = commandArgs(trailingOnly = TRUE)
DRY_RUN = "--dry-run" %in% args
positional_args = args[!startsWith(args, "--")]
REMOTE_PATH = if (length(positional_args) > 0) {
  positional_args[1]
} else {
  paste0(RCLONE_REMOTE, ":", REMOTE_MISSIONS_DIR)
}
# Ensure trailing slash so relative paths join cleanly
if (!endsWith(REMOTE_PATH, "/")) REMOTE_PATH = paste0(REMOTE_PATH, "/")

LOCAL_DIR = file.path(TEMPDIR, "metadata-update_license", "downloaded")
UPLOAD_DIR = file.path(TEMPDIR, "metadata-update_license", "to-upload")
LOG_FILEPATH = file.path(
  TEMPDIR, "metadata-update_license",
  paste0("license-update-log_", format(Sys.time(), "%Y%m%d-%H%M%S"), ".csv")
)

RCLONE_TRANSFER_FLAGS = "--transfers 32 --checkers 32 --retries 5 --retries-sleep=15s"

cat("Remote path:", REMOTE_PATH, "\n")
cat("New license:", NEW_LICENSE, "\n")
cat("Excluded project IDs:", paste(EXCLUDE_PROJECT_IDS, collapse = ", "), "\n")
cat("Dry run:", DRY_RUN, "\n\n")


# ---- Functions

# Set the license column of one gpkg. Writes the modified file to the parallel path under
# upload_dir, unless the mission belongs to one of exclude_project_ids. Returns a one-row tibble
# describing what happened.
update_license_in_file = function(rel_path, local_dir, upload_dir, new_license, license_col,
                                  project_id_col, exclude_project_ids) {
  local_path = file.path(local_dir, rel_path)

  result = tryCatch(
    {
      layers = st_layers(local_path)$name
      if (length(layers) != 1) {
        stop("Expected exactly 1 layer, found ", length(layers), ": ", paste(layers, collapse = ", "))
      }
      layer = layers[1]

      gdf = st_read(local_path, layer = layer, quiet = TRUE)

      # Without a project ID we can't tell whether the mission is excluded, so don't touch it
      if (!(project_id_col %in% names(gdf))) {
        stop("No '", project_id_col, "' column; cannot check for excluded projects")
      }
      project_id = paste(unique(gdf[[project_id_col]]), collapse = " | ")

      had_col = license_col %in% names(gdf)
      old_license = if (had_col) paste(unique(gdf[[license_col]]), collapse = " | ") else NA_character_

      # Decide per row, since composite mission files have one row per constituent mission, each
      # with its own project_id and license. Rows from excluded projects are left as they are.
      excluded_rows = gdf[[project_id_col]] %in% exclude_project_ids
      current_license = if (had_col) gdf[[license_col]] else rep(NA_character_, nrow(gdf))
      rows_to_update = !excluded_rows & (is.na(current_license) | current_license != new_license)

      if (all(excluded_rows)) {
        status = "skipped (excluded project)"
      } else if (!any(rows_to_update)) {
        status = "unchanged"
      } else {
        if (!had_col) gdf[[license_col]] = NA_character_
        gdf[[license_col]][rows_to_update] = new_license
        out_path = file.path(upload_dir, rel_path)
        dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
        st_write(gdf, out_path, layer = layer, delete_dsn = TRUE, quiet = TRUE)
        status = case_when(
          !had_col ~ "updated (column added)",
          any(excluded_rows) ~ "updated (excluded-project rows kept)",
          TRUE ~ "updated"
        )
      }

      tibble(
        filepath = rel_path, project_id = project_id, status = status,
        n_rows = nrow(gdf), n_rows_updated = sum(rows_to_update),
        old_license = old_license, error = NA_character_
      )
    },
    error = function(e) {
      tibble(
        filepath = rel_path, project_id = NA_character_, status = "error",
        n_rows = NA_integer_, n_rows_updated = NA_integer_,
        old_license = NA_character_, error = conditionMessage(e)
      )
    }
  )

  result
}


# ---- Processing

# 1. List matching files. A filter pattern without a leading "/" matches the file name in any
# subdirectory.
command = paste("rclone lsf", shQuote(REMOTE_PATH), "-R --files-only --include", shQuote(FILE_PATTERN))
listing = system(command, intern = TRUE)
if (!is.null(attr(listing, "status"))) {
  stop("rclone listing of ", REMOTE_PATH, " failed")
}
if (length(listing) == 0) {
  stop("No files matching ", FILE_PATTERN, " found under ", REMOTE_PATH)
}
cat("Found", length(listing), "files matching", FILE_PATTERN, "\n\n")


# 2. Download all matching files, preserving relative paths
unlink(LOCAL_DIR, recursive = TRUE, force = TRUE)
unlink(UPLOAD_DIR, recursive = TRUE, force = TRUE)
dir.create(LOCAL_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(UPLOAD_DIR, recursive = TRUE, showWarnings = FALSE)

command = paste(
  "rclone copy", shQuote(REMOTE_PATH), shQuote(LOCAL_DIR),
  "--include", shQuote(FILE_PATTERN),
  "--progress --stats 1s", RCLONE_TRANSFER_FLAGS
)
exit_code = system(command)
if (exit_code != 0) stop("rclone download failed with exit code ", exit_code)

missing = listing[!file.exists(file.path(LOCAL_DIR, listing))]
if (length(missing) > 0) {
  stop(length(missing), " listed files were not downloaded, e.g.: ", paste(head(missing, 5), collapse = ", "))
}


# 3. Update the license in each file
log_df = map(listing, update_license_in_file,
  local_dir = LOCAL_DIR,
  upload_dir = UPLOAD_DIR,
  new_license = NEW_LICENSE,
  license_col = LICENSE_COL,
  project_id_col = PROJECT_ID_COL,
  exclude_project_ids = EXCLUDE_PROJECT_IDS,
  .progress = TRUE
) |>
  bind_rows()

cat("\nSummary of changes:\n")
print(count(log_df, status))
cat("\nPrior license values among files that were changed:\n")
print(log_df |> filter(startsWith(status, "updated")) |> count(old_license, sort = TRUE))


# 4. Upload modified files back to the same relative paths
n_to_upload = sum(startsWith(log_df$status, "updated"))
if (DRY_RUN) {
  cat("\nDry run: skipping upload of", n_to_upload, "modified files (left in", UPLOAD_DIR, ")\n")
  log_df$uploaded = FALSE
} else if (n_to_upload == 0) {
  cat("\nNo files needed updating; nothing to upload.\n")
  log_df$uploaded = FALSE
} else {
  cat("\nUploading", n_to_upload, "modified files to", REMOTE_PATH, "\n")
  command = paste(
    "rclone copy", shQuote(UPLOAD_DIR), shQuote(REMOTE_PATH),
    "--progress --stats 1s", RCLONE_TRANSFER_FLAGS
  )
  exit_code = system(command)
  if (exit_code != 0) {
    log_df$uploaded = NA
    write_csv(log_df, LOG_FILEPATH)
    stop("rclone upload failed with exit code ", exit_code, ". Log written to ", LOG_FILEPATH)
  }
  log_df$uploaded = startsWith(log_df$status, "updated")
}


# 5. Write log and clean up
write_csv(log_df, LOG_FILEPATH)
cat("\nLog written to", LOG_FILEPATH, "\n")

if (any(log_df$status == "error")) {
  warning(sum(log_df$status == "error"), " files had errors; see log for details")
}

unlink(LOCAL_DIR, recursive = TRUE, force = TRUE)
if (!DRY_RUN) unlink(UPLOAD_DIR, recursive = TRUE, force = TRUE)
