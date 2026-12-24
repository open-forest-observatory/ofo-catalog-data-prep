# Purpose: For every mission under a given remote path, unzip the mission's image zip
# ({mission_id}/images/{mission_id}_images.zip) and upload its contents, unzipped, to
# {mission_id}/images/full/. The zip itself is left in place. Only missions belonging to the
# project(s) in PROJECT_IDS (or --projects) are processed; use --projects=all for every mission.
#
# Workflow (up to --workers missions at a time; each needs local disk space for its images):
#   1. List all {mission_id}/images/{mission_id}_images.zip files under the remote path
#   2. Download the compiled mission metadata ({remote_path}/metadata-missions-compiled.gpkg) and
#      keep only missions whose project_id is in PROJECT_IDS (skipped with --projects=all)
#   3. For each mission:
#      a. Skip it if images/full/ already contains at least as many files as the zip (unless
#         --overwrite). The zip's file count is read from the end of the remote zip, without
#         downloading the whole thing.
#      b. Download the zip to a local dir (--download-dir) (rclone copyto)
#      c. Unzip it to another local dir (--unzip-dir) (the zip contents are at its root, as created by
#         02_raw-imagery-file-prep/src/10_raw-imagery-thumbnails-and-zip.R), then delete the zip
#      c2. Strip the IFD1 block (embedded thumbnail) from each JPG with exiftool, in place, since
#          images with it don't open well in some viewers
#      d. Upload the unzipped files to {mission_id}/images/full/ (rclone copy)
#      e. Verify that every local file is present on the remote with the same size (rclone check)
#      f. Delete the local files
#   4. Write a CSV log of what was done to each mission. Each mission's log row is also written to its
#      own file in a "_partial" folder as it finishes, so progress survives an interrupted run. The
#      folder is deleted once the full log is written.
#
# Note on resuming: just re-run the same command. Missions whose upload was interrupted have fewer files
# in images/full/ than in their zip, so they are processed again. The check compares file counts only, so
# it can't detect an interrupted --overwrite run on a mission that was already complete; re-run those with
# --overwrite --missions=<ids>.
#
# Assumes the rclone remote is already configured on this machine and that `unzip` is installed.
# If the rclone config is password-protected, run from the command line with `Rscript` (so rclone
# can prompt) or set RCLONE_CONFIG_PASS in the environment first. With more than one worker, setting
# RCLONE_CONFIG_PASS is required, since parallel workers can't prompt.
#
# Parallelization uses forked processes, so it needs Linux/macOS and `Rscript`; in RStudio, missions are
# processed one at a time.
#
# Usage (from the repo root):
#   Rscript deploy/drone-imagery-ingestion/one-offs/unzip-mission-images.R \
#     [remote_path] [--dry-run] [--overwrite] [--projects=20260520-0011] [--missions=000001,000002]
#     [--limit=N] [--workers=4] [--download-dir=/path/a] [--unzip-dir=/path/b]
#
#   remote_path: rclone remote path containing the mission folders, e.g.
#     "js2s3:/ofo-public/drone/missions_03/". Defaults to RCLONE_REMOTE:REMOTE_MISSIONS_DIR from
#     00_set-constants.R.
#   --dry-run: list the zips and report which missions would be processed or skipped, but do not
#     download, unzip, or upload anything.
#   --overwrite: process missions even if images/full/ is already complete. Existing files with the
#     same name are replaced; other files already in images/full/ are left alone.
#   --projects: comma-separated project IDs to restrict processing to. Defaults to PROJECT_IDS.
#     Use --projects=all to process every mission that has an image zip, regardless of project
#     (including missions that are missing from the compiled metadata or have no project ID).
#   --missions: comma-separated mission IDs to further restrict processing to.
#   --limit: process at most N missions (after filtering and skipping); useful for a test run.
#   --workers: number of missions to process in parallel (default 4). Use fewer if local disk is tight.
#   --download-dir: local directory to download the zips to. Defaults to TEMPDIR from
#     00_set-constants.R. Needs space for up to --workers zips at once.
#   --unzip-dir: local directory to unzip the images to (and upload them from). Defaults to TEMPDIR.
#     Needs space for up to --workers unzipped missions at once, and gets the most disk I/O.
#     In both directories, files go in an "unzip-mission-images" subfolder, and each mission's files
#     are deleted when it finishes. Logs are always written under TEMPDIR.

library(sf)
library(tidyverse)
library(furrr)

source("deploy/drone-imagery-ingestion/00_set-constants.R")


# ---- Configuration

ZIP_PATTERN = "/*/images/*_images.zip"
FULL_SUBDIR = "full"
# How much of the end of each zip to read to get its file list (~115 bytes per file, so this covers
# roughly 70,000 files)
ZIP_TAIL_BYTES = 8e6
COMPILED_METADATA_FILENAME = "metadata-missions-compiled.gpkg"
MISSION_ID_COL = "mission_id"
PROJECT_ID_COL = "project_id"
# Only missions in these projects are processed (overridable with --projects)
PROJECT_IDS = c("20260520-0011")

args = commandArgs(trailingOnly = TRUE)
DRY_RUN = "--dry-run" %in% args
OVERWRITE = "--overwrite" %in% args

get_flag_value = function(args, flag) {
  hit = args[startsWith(args, paste0(flag, "="))]
  if (length(hit) == 0) return(NULL)
  sub(paste0("^", flag, "="), "", hit[1])
}
MISSION_FILTER = get_flag_value(args, "--missions")
if (!is.null(MISSION_FILTER)) MISSION_FILTER = trimws(strsplit(MISSION_FILTER, ",")[[1]])
PROJECTS_ARG = get_flag_value(args, "--projects")
if (!is.null(PROJECTS_ARG)) PROJECT_IDS = trimws(strsplit(PROJECTS_ARG, ",")[[1]])
ALL_PROJECTS = "all" %in% tolower(PROJECT_IDS)
if (ALL_PROJECTS && length(PROJECT_IDS) > 1) {
  stop("--projects=all cannot be combined with specific project IDs")
}
LIMIT = get_flag_value(args, "--limit")
LIMIT = if (is.null(LIMIT)) Inf else as.integer(LIMIT)
N_WORKERS = get_flag_value(args, "--workers")
N_WORKERS = if (is.null(N_WORKERS)) 4L else suppressWarnings(as.integer(N_WORKERS))
if (is.na(N_WORKERS) || N_WORKERS < 1) stop("--workers must be a positive integer")

positional_args = args[!startsWith(args, "--")]
REMOTE_PATH = if (length(positional_args) > 0) {
  positional_args[1]
} else {
  paste0(RCLONE_REMOTE, ":", REMOTE_MISSIONS_DIR)
}
# Ensure trailing slash so relative paths join cleanly
if (!endsWith(REMOTE_PATH, "/")) REMOTE_PATH = paste0(REMOTE_PATH, "/")

# Logs and the compiled metadata go here
WORK_DIR = file.path(TEMPDIR, "unzip-mission-images")

# Zips and unzipped images go in subfolders of the chosen directories. The subfolders matter because
# mission folders within them are recursively deleted, so they must not be the user's own folders.
get_dir_flag = function(args, flag) {
  dir = get_flag_value(args, flag)
  if (is.null(dir)) return(TEMPDIR)
  if (dir == "") stop(flag, " must not be empty")
  path.expand(dir)
}
DOWNLOAD_DIR = file.path(get_dir_flag(args, "--download-dir"), "unzip-mission-images", "zips")
UNZIP_DIR = file.path(get_dir_flag(args, "--unzip-dir"), "unzip-mission-images", "unzipped")

LOG_FILEPATH = file.path(
  WORK_DIR,
  paste0("unzip-images-log_", format(Sys.time(), "%Y%m%d-%H%M%S"), ".csv")
)
PARTIAL_LOG_DIR = sub("\\.csv$", "_partial", LOG_FILEPATH)

# Split 32 total rclone transfers/checkers among the parallel workers
RCLONE_THREADS = max(1, 32 %/% N_WORKERS)
RCLONE_TRANSFER_FLAGS = paste(
  "--transfers", RCLONE_THREADS, "--checkers", RCLONE_THREADS, "--retries 5 --retries-sleep=15s"
)

if (Sys.which("unzip") == "") stop("`unzip` is not installed or not on the PATH")
if (Sys.which("exiftool") == "") stop("`exiftool` is not installed or not on the PATH")

cat("Remote path:", REMOTE_PATH, "\n")
cat("Dry run:", DRY_RUN, "\n")
cat("Overwrite:", OVERWRITE, "\n")
cat("Project IDs:", paste(PROJECT_IDS, collapse = ", "), "\n")
cat("Mission filter:", if (is.null(MISSION_FILTER)) "none" else paste(MISSION_FILTER, collapse = ", "), "\n")
cat("Limit:", LIMIT, "\n")
cat("Workers:", N_WORKERS, "\n")
cat("Download dir:", DOWNLOAD_DIR, "\n")
cat("Unzip dir:", UNZIP_DIR, "\n\n")


# ---- Functions

# Count the files under a remote directory (0 if it doesn't exist)
count_remote_files = function(remote_dir) {
  command = paste("rclone lsf", shQuote(remote_dir), "-R --files-only 2>/dev/null")
  listing = suppressWarnings(system(command, intern = TRUE))
  length(listing)
}

# Count the files (excluding directory entries) listed in the central directory of a zip, given a raw
# vector of the last bytes of the zip. Returns NA if the full central directory can't be read.
count_files_in_zip_tail = function(bytes) {
  signature = function(x) as.raw(c(0x50, 0x4b, x))
  find_last = function(x) tail(grepRaw(signature(x), bytes, fixed = TRUE, all = TRUE), 1)
  # Read an n-byte little-endian unsigned integer
  read_uint = function(pos, n) sum(as.integer(bytes[pos + seq_len(n) - 1]) * 256^(seq_len(n) - 1))

  # The end-of-central-directory record gives the number of entries and the central directory's size.
  # Large zips also have a zip64 version of it, which takes precedence.
  eocd = find_last(c(5, 6))
  if (length(eocd) == 0) return(NA_integer_)
  eocd64 = find_last(c(6, 6))
  if (length(eocd64) == 1) {
    n_entries = read_uint(eocd64 + 32, 8)
    pos = eocd64 - read_uint(eocd64 + 40, 8)
  } else {
    n_entries = read_uint(eocd + 10, 2)
    pos = eocd - read_uint(eocd + 12, 4)
  }
  if (is.na(pos) || pos < 1) return(NA_integer_)

  n_files = 0L
  for (i in seq_len(n_entries)) {
    if (!identical(bytes[pos + 0:3], signature(c(1, 2)))) return(NA_integer_)
    name_length = read_uint(pos + 28, 2)
    is_dir = bytes[pos + 45 + name_length] == charToRaw("/")
    if (!is_dir) n_files = n_files + 1L
    pos = pos + 46 + name_length + read_uint(pos + 30, 2) + read_uint(pos + 32, 2)
  }
  n_files
}

# Count the files in a remote zip by reading only the end of it (NA if that fails)
count_remote_zip_files = function(remote_zip) {
  command = paste("rclone cat --tail --offset", format(ZIP_TAIL_BYTES, scientific = FALSE), shQuote(remote_zip))
  con = pipe(command, "rb")
  on.exit(close(con))
  chunks = list()
  while (length(chunk <- readBin(con, "raw", n = 1e6)) > 0) chunks[[length(chunks) + 1]] = chunk
  if (length(chunks) == 0) return(NA_integer_)
  tryCatch(count_files_in_zip_tail(do.call(c, chunks)), error = function(e) NA_integer_)
}

# Unzip one mission's image zip to images/full/ on the remote. Returns a one-row tibble describing
# what happened.
unzip_mission_images = function(zip_rel_path, remote_path, download_dir, unzip_dir, rclone_flags) {
  mission_id = str_split_i(zip_rel_path, "/", 1)
  remote_zip = paste0(remote_path, zip_rel_path)
  remote_full_dir = paste0(remote_path, mission_id, "/images/", FULL_SUBDIR, "/")

  local_zip_dir = file.path(download_dir, mission_id)
  local_zip = file.path(local_zip_dir, basename(zip_rel_path))
  local_unzip_dir = file.path(unzip_dir, mission_id)

  started = Sys.time()
  n_zip_entries = NA_integer_
  n_files_unzipped = NA_integer_

  result = tryCatch(
    {
      unlink(c(local_zip_dir, local_unzip_dir), recursive = TRUE, force = TRUE)
      dir.create(local_zip_dir, recursive = TRUE, showWarnings = FALSE)
      dir.create(local_unzip_dir, recursive = TRUE, showWarnings = FALSE)

      # Download the zip
      command = paste("rclone copyto", shQuote(remote_zip), shQuote(local_zip), rclone_flags)
      exit_code = system(command)
      if (exit_code != 0) stop("rclone download of zip failed with exit code ", exit_code)

      # Count the file entries in the zip (directory entries end in "/")
      entries = system(paste("unzip -Z1", shQuote(local_zip)), intern = TRUE)
      if (!is.null(attr(entries, "status"))) stop("Could not read the zip's file list")
      n_zip_entries = sum(!endsWith(entries, "/"))

      # Unzip, then delete the zip to free up disk space before uploading
      exit_code = system(paste("unzip -q -o", shQuote(local_zip), "-d", shQuote(local_unzip_dir)))
      if (exit_code != 0) stop("unzip failed with exit code ", exit_code)
      unlink(local_zip)

      n_files_unzipped = length(list.files(local_unzip_dir, recursive = TRUE, all.files = TRUE))
      if (n_files_unzipped != n_zip_entries) {
        stop("The zip lists ", n_zip_entries, " files but ", n_files_unzipped, " were unzipped")
      }
      if (n_files_unzipped == 0) stop("The zip contains no files")

      # Strip the IFD1 block (embedded thumbnail) from every JPG, in place, so the images open
      # properly in viewers. -ext matches case-insensitively, so this covers .JPG and .jpg.
      command = paste(
        "exiftool -q -IFD1:all= -overwrite_original -r -ext jpg", shQuote(local_unzip_dir)
      )
      exit_code = system(command)
      if (exit_code != 0) stop("exiftool IFD1 removal failed with exit code ", exit_code)

      # Upload
      command = paste("rclone copy", shQuote(local_unzip_dir), shQuote(remote_full_dir), rclone_flags)
      exit_code = system(command)
      if (exit_code != 0) stop("rclone upload failed with exit code ", exit_code)

      # Verify every local file is on the remote with the same size
      command = paste(
        "rclone check", shQuote(local_unzip_dir), shQuote(remote_full_dir),
        "--one-way --size-only --checkers", RCLONE_THREADS
      )
      exit_code = system(command)
      if (exit_code != 0) stop("rclone check after upload failed with exit code ", exit_code)

      tibble(status = "done", error = NA_character_)
    },
    error = function(e) {
      tibble(status = "error", error = conditionMessage(e))
    }
  )

  unlink(c(local_zip_dir, local_unzip_dir), recursive = TRUE, force = TRUE)

  result |>
    mutate(
      mission_id = mission_id,
      zip_path = zip_rel_path,
      n_zip_entries = n_zip_entries,
      n_files_uploaded = if (status == "done") n_files_unzipped else NA_integer_,
      minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 2),
      .before = 1
    )
}


# ---- Processing

dir.create(WORK_DIR, recursive = TRUE, showWarnings = FALSE)
future::plan(multicore, workers = N_WORKERS)

# 1. List the image zips. The leading "/" anchors the pattern to the remote path, so only zips at
# exactly {mission_id}/images/ match.
command = paste("rclone lsf", shQuote(REMOTE_PATH), "-R --files-only --include", shQuote(ZIP_PATTERN))
zip_listing = system(command, intern = TRUE)
if (!is.null(attr(zip_listing, "status"))) {
  stop("rclone listing of ", REMOTE_PATH, " failed")
}

zips = tibble(zip_path = zip_listing) |>
  mutate(mission_id = str_split_i(zip_path, "/", 1)) |>
  # Keep only zips named after their own mission folder
  filter(basename(zip_path) == paste0(mission_id, "_images.zip"))

# Restrict to missions in PROJECT_IDS, using the compiled mission metadata file
# (unless processing all projects)
if (ALL_PROJECTS) {
  cat("Processing all projects; missions with an image zip:", nrow(zips), "\n")
} else {
  cat("Downloading compiled mission metadata to look up project IDs...\n")
  remote_metadata = paste0(REMOTE_PATH, COMPILED_METADATA_FILENAME)
  local_metadata = file.path(WORK_DIR, COMPILED_METADATA_FILENAME)
  unlink(local_metadata)
  command = paste("rclone copyto", shQuote(remote_metadata), shQuote(local_metadata), RCLONE_TRANSFER_FLAGS)
  exit_code = system(command)
  if (exit_code != 0) stop("rclone download of ", remote_metadata, " failed with exit code ", exit_code)

  mission_metadata = st_read(local_metadata, quiet = TRUE) |> st_drop_geometry()
  unlink(local_metadata)
  missing_cols = setdiff(c(MISSION_ID_COL, PROJECT_ID_COL), names(mission_metadata))
  if (length(missing_cols) > 0) {
    stop("Compiled mission metadata is missing column(s): ", paste(missing_cols, collapse = ", "))
  }

  in_projects = mission_metadata[[PROJECT_ID_COL]] %in% PROJECT_IDS
  project_missions = unique(as.character(mission_metadata[[MISSION_ID_COL]][in_projects]))
  if (length(project_missions) == 0) {
    stop("No missions found with project ID in: ", paste(PROJECT_IDS, collapse = ", "))
  }
  no_zip = setdiff(project_missions, zips$mission_id)
  if (length(no_zip) > 0) {
    warning(length(no_zip), " mission(s) in the project(s) have no image zip: ", paste(no_zip, collapse = ", "))
  }
  zips = zips |> filter(mission_id %in% project_missions)
  cat("Missions in project(s) with an image zip:", nrow(zips), "\n")
}

if (!is.null(MISSION_FILTER)) {
  not_found = setdiff(MISSION_FILTER, zips$mission_id)
  if (length(not_found) > 0) warning("No image zip found for mission(s): ", paste(not_found, collapse = ", "))
  zips = zips |> filter(mission_id %in% MISSION_FILTER)
}
if (nrow(zips) == 0) stop("No image zips to process under ", REMOTE_PATH)
cat("Found", nrow(zips), "mission image zips\n\n")


# 2. Decide which missions to skip because images/full/ already has all of the zip's files
zips$n_existing_full = NA_integer_
zips$n_in_zip = NA_integer_
if (!OVERWRITE) {
  cat("Checking for existing images/", FULL_SUBDIR, "/ folders...\n", sep = "")
  zips$n_existing_full = future_map_int(
    zips$mission_id,
    ~ count_remote_files(paste0(REMOTE_PATH, .x, "/images/", FULL_SUBDIR, "/")),
    .progress = TRUE
  )

  # Only missions that already have files need to be compared against their zip
  has_files = zips$n_existing_full > 0
  cat("\nComparing", sum(has_files), "existing folder(s) to the file counts in their zips...\n")
  zips$n_in_zip[has_files] = future_map_int(
    paste0(REMOTE_PATH, zips$zip_path[has_files]),
    count_remote_zip_files,
    .progress = TRUE
  )
  unreadable = zips$mission_id[has_files & is.na(zips$n_in_zip)]
  if (length(unreadable) > 0) {
    stop(
      "Could not read the zip's file list for mission(s): ", paste(unreadable, collapse = ", "),
      ". Re-run to try again, or process them with --overwrite --missions=<ids>"
    )
  }
}
zips = zips |>
  mutate(
    existing = case_when(
      is.na(n_existing_full) ~ "not checked",
      n_existing_full == 0 ~ "none",
      n_existing_full < n_in_zip ~ "incomplete",
      TRUE ~ "complete"
    )
  )
to_skip = zips |> filter(existing == "complete")
incomplete = zips |> filter(existing == "incomplete")
to_process = zips |> filter(existing != "complete") |> head(LIMIT)

cat("\nMissions to process:", nrow(to_process), "\n")
cat("Missions skipped (images/", FULL_SUBDIR, "/ is complete): ", nrow(to_skip), "\n", sep = "")
cat("Missions with an incomplete images/", FULL_SUBDIR, "/: ", nrow(incomplete), "\n", sep = "")
if (nrow(incomplete) > 0) {
  cat(paste0("  ", incomplete$mission_id, ": ", incomplete$n_existing_full, " of ", incomplete$n_in_zip, " files\n"), sep = "")
}

log_df = to_skip |>
  transmute(
    mission_id, zip_path, status = "skipped (full/ is complete)",
    n_zip_entries = n_in_zip, n_files_uploaded = NA_integer_, minutes = NA_real_,
    error = NA_character_
  )

if (DRY_RUN) {
  cat("\nDry run: would process these missions:\n")
  print(to_process$mission_id)
  log_df = bind_rows(
    log_df,
    to_process |> transmute(
      mission_id, zip_path, n_zip_entries = n_in_zip,
      status = if_else(existing == "incomplete", "would process, incomplete (dry run)", "would process (dry run)")
    )
  )
} else {
  # 3. Process missions in parallel. Each writes its own log row, so progress survives an interruption
  # without the workers sharing a file.
  dir.create(PARTIAL_LOG_DIR, showWarnings = FALSE)
  for (dir in c(DOWNLOAD_DIR, UNZIP_DIR)) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    if (file.access(dir, mode = 2) != 0) stop("Cannot create or write to directory: ", dir)
  }
  results = future_map(
    to_process$zip_path,
    function(zip_path) {
      res = unzip_mission_images(
        zip_path, REMOTE_PATH, DOWNLOAD_DIR, UNZIP_DIR, RCLONE_TRANSFER_FLAGS
      )
      write_csv(res, file.path(PARTIAL_LOG_DIR, paste0(res$mission_id, ".csv")))
      if (res$status == "error") message("ERROR in mission ", res$mission_id, ": ", res$error)
      res
    },
    .progress = TRUE,
    # Hand out missions one at a time, since they vary a lot in size
    .options = furrr_options(scheduling = Inf)
  )
  log_df = bind_rows(log_df, results)
}


# 4. Write log and summarize. n_existing_full is the number of files that were already in images/full/
# before this run (NA with --overwrite).
log_df = log_df |> left_join(select(zips, mission_id, n_existing_full), by = "mission_id")
write_csv(log_df, LOG_FILEPATH)
unlink(PARTIAL_LOG_DIR, recursive = TRUE)
cat("\nSummary:\n")
print(count(log_df, status))
cat("\nLog written to", LOG_FILEPATH, "\n")

if (any(log_df$status == "error")) {
  warning(
    sum(log_df$status == "error"), " missions had errors; see log for details. Re-run them with ",
    "--overwrite --missions=<ids>"
  )
}
