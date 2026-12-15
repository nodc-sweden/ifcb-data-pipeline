# This script copies new files to the work directory, extract v4 blobs and features, and runs PSD quality control
# The script can be scheduled to run on a regular basis

# Do not use the default venv for this script
Sys.setenv(USE_IRFCB_PYTHON = FALSE)

# -------------------------------
# Load libraries
# -------------------------------

suppressPackageStartupMessages({
  library(readr, quietly = TRUE)
  library(fs, quietly = TRUE)
  library(reticulate, quietly = TRUE)
  library(iRfcb, quietly = TRUE)
  library(tools, quietly = TRUE)
  library(dplyr, quietly = TRUE)
  library(stringr, quietly = TRUE)
  library(lubridate, quietly = TRUE)
})

# -------------------------------
# Configuration
# -------------------------------

year <- as.numeric(format(Sys.Date(), "%Y"))
ifcb_path <- Sys.getenv("ifcb_path")
ifcb_base_path <- Sys.getenv("ifcb_base_path")
ferrybox_path <- Sys.getenv("ferrybox_path")
repo_dir <- "C:/R/ifcb-data-pipeline"
cnn_model <- "SMHI NIVA ResNet50 V5"

feature_folder <- file.path(ifcb_path, "features", "v4", year)
class_folder <- file.path(ifcb_path, "classified", gsub(" ", "-", cnn_model), paste0("class", year, "_v3"))
blobs_folder <- file.path(ifcb_path, "blobs", "v4", year)
delivery_dir <- file.path(ifcb_base_path, "delivery", year)
raw_folder <- file.path(ifcb_path, "data", year)
psd_plot_folder <- file.path(ifcb_path, "psd", "figures", year)
metadata_folder <- file.path(ifcb_path, "ifcbdb_metadata")

blacklist_file <- file.path(repo_dir, "data", "sample_blacklist.tsv")
log_file <- file.path(repo_dir, "large_bins_log.txt")
psd_data_file <- file.path(ifcb_path, "psd", paste0("psd_", year, "_data.csv"))
psd_fits_file <- file.path(ifcb_path, "psd", paste0("psd_", year, "_fits.csv"))
psd_flags_file <- file.path(ifcb_path, "psd", paste0("psd_", year, "_flags.csv"))
metadata_file <- file.path(metadata_folder, paste0("ifcb_dashboard_metadata_Svea_", year, ".csv"))
cruise_number_file <- file.path(ifcb_path, "ifcbdb_metadata", "cruise_numbers.txt")

# File size threshold: 0.5 GB
size_threshold <- 536870912  # bytes

# Define which PSD flags to flag in IFCB Dashboard metadata as 'skip'
skip_flags <- c("Bubbles", "Incomplete Run", "Beads")

# Supplementary bubble check (see code/utils/flag_psd_bubbles_fn.R)
# Flags samples where >= bubble_min_frac of sized particles have ESD >= bubble_min_esd um
bubble_min_esd <- 100
bubble_min_frac <- 0.2
bubble_min_n <- 5

source(file.path(repo_dir, "code", "utils", "flag_psd_bubbles_fn.R"))

# Use venv
use_virtualenv(file.path(repo_dir, ".virtualenvs", "features"))

# Import the svepa_event Python module
svepa_event <- import("svepa_event")

# Wrap svepa_event to catch errors
py_run_string("
def safe_get_svepa_event(svepa_event, platform, timestamp):
    try:
        result = svepa_event.get_svepa_event(platform, timestamp)
        return {'id': result.id if hasattr(result, 'id') else None, 'error': None}
    except AttributeError as e:
        return {'id': None, 'error': str(e)}
    except Exception as e:
        return {'id': None, 'error': str(e)}
")

# Define paths from .Renviron, perhaps not necessary
tlc_path <- Sys.getenv("tlc_path")
tk_path <- Sys.getenv("tk_path")

# Set TCL and TK PATH for knit, perhaps not necessary
Sys.setenv(TCL_LIBRARY = tlc_path)
Sys.setenv(TK_LIBRARY = tk_path)

# -------------------------------
# Copy new delivery files
# -------------------------------

# Read sample blacklist
blacklist <- read_tsv(blacklist_file, show_col_types = FALSE, progress = FALSE)$sample

# Convert blacklist patterns to a single regex for efficient matching
blacklist_regex <- paste(blacklist, collapse = "|")

# Get list of folders in source
source_folders <- dir_ls(delivery_dir, type = "directory")

skip_bins <- character()

# Process each folder
for (src_folder in source_folders) {
  
  folder_name <- path_file(src_folder)
  dest_folder <- path(raw_folder, folder_name)
  
  # List all files recursively inside the source folder
  files <- dir_ls(src_folder, recurse = TRUE, type = "file")
  
  # Filter out blacklisted files
  if (!is.null(blacklist_regex)) {
    bad_files <- files[grepl(blacklist_regex, files)]
    bad_bins <- unique(basename(tools::file_path_sans_ext(bad_files)))
    skip_bins <- c(skip_bins, bad_bins)
    files <- files[!grepl(blacklist_regex, files)]
  }
  
  # Detect large files and log them
  sizes <- file.size(files)
  large_files_idx <- which(sizes > size_threshold)
  
  if (length(large_files_idx) > 0) {
    
    large_files <- files[large_files_idx]
    large_bins <- file_path_sans_ext(basename(large_files))
    
    log_entry <- paste(
      Sys.time(),
      "- Skipped bins:",
      paste(large_bins, collapse = ", ")
    )
    
    cat(log_entry, file = log_file, sep = "\n", append = TRUE)
    
    warning(sprintf(
      "Large files detected (>0.5 GB). These were skipped. See log file for details: %s",
      log_file
    ))
    
    # Remove all files belonging to large bins (.roi, .hdr, .adc, etc.)
    bin_ids <- file_path_sans_ext(basename(large_files))
    
    files <- files[
      !file_path_sans_ext(basename(files)) %in% bin_ids
    ]
  }
  
  if (length(files) == 0) {
    next
  }
  
  # Determine which files are new
  rel_paths <- path_rel(files, start = src_folder)
  dest_paths <- path(dest_folder, rel_paths)
  
  new_files_idx <- !file_exists(dest_paths)
  
  if (!any(new_files_idx)) {
    next
  }
  
  message("Syncing folder: ", folder_name)
  
  # Now it is safe to create directories
  dir_create(dest_folder)
  
  for (i in which(new_files_idx)) {
    dir_create(path_dir(dest_paths[i]))
    file_copy(files[i], dest_paths[i])
  }
}

# -------------------------------
# Update metadata
# -------------------------------

# List already extracted feature files
feature_files <- list.files(feature_folder, ".csv")
feature_bins <- sub("^([^_]*_[^_]*)_.*$", "\\1", feature_files)

# List roi files
roi_files <- list.files(raw_folder, pattern = "\\.roi$", recursive = TRUE, full.names = TRUE)
roi_bins <- tools::file_path_sans_ext(basename(roi_files))

# Skip already processed bins
bins_to_process <- roi_bins[!roi_bins %in% feature_bins]

if (length(bins_to_process) > 0) {
  
  # Match ROI files for the bins
  matched_roi <- tibble(file = roi_files) %>%
    filter(str_detect(file, str_c(bins_to_process, collapse = "|"))) %>%
    pull(file)
  
  # Check file sizes
  file_sizes <- file.size(matched_roi)
  
  # Identify bins with 0 KB files
  empty_bins <- unique(str_extract(matched_roi[file_sizes == 0], "D\\d{8}T\\d{6}_IFCB\\d+"))
  
  # Remove empty bins from bins_to_process
  bins_to_process <- setdiff(bins_to_process, empty_bins)
  
  if (length(bins_to_process) > 0) {
    
    cat("Updating Dashboard metadata...\n")
    
    # Read list with additional cruise numbers
    additional_cruises <- read_tsv(cruise_number_file, col_types = cols(), progress = FALSE) %>%
      mutate(
        startdate = as.POSIXct(startdate, format = "%Y-%m-%d %H:%M", tz = "UTC"),
        stopdate = as.POSIXct(stopdate, format = "%Y-%m-%d %H:%M", tz = "UTC")
      )
    
    # Extract date and time from bins_to_process
    bin_times <- tibble(
      pid = roi_bins,
      datetime = ymd_hms(str_sub(roi_bins, 2, 16))
    )
    
    # Join each bin to the corresponding cruise number
    bin_cruises <- bin_times %>%
      left_join(
        additional_cruises,
        join_by(between(datetime, startdate, stopdate))
      ) 
    
    # Identify samples with missing cruise number, to be matched with SVEPA
    missing_cruise <- bin_cruises %>%
      filter(is.na(cruise_no))
    
    # Create an empty vector
    svepa_cruise_numbers <- data.frame(pid = as.character(), svepa_cruise_no = as.character())
    
    for (sample in seq_along(missing_cruise$pid)) {
      timestamp <- format(missing_cruise$datetime[sample], "%Y%m%d%H%M%S")
      
      # Call the Python function
      svepa_result <- py$safe_get_svepa_event(svepa_event, "SVEA", timestamp)
      
      if (is.null(svepa_result$id)) {
        svepa_id <- NA
      } else {
        svepa_id <- svepa_result$id
      }
      
      cruise_number <- data.frame(pid = missing_cruise$pid[sample],
                                  svepa_cruise_no = svepa_id)
      
      # Add to cruise_numbers df
      svepa_cruise_numbers <- bind_rows(svepa_cruise_numbers, cruise_number)
    }
    
    # Join each bin to the corresponding cruise number
    bin_cruises <- bin_cruises %>%
      left_join(svepa_cruise_numbers, by = "pid") %>%
      mutate(cruise_no = coalesce(cruise_no, svepa_cruise_no)) %>%
      select(-svepa_cruise_no) %>%
      mutate(
        cruise_no = paste0("SVEA_", year(datetime), "_", cruise_no)
      )
    
    # Retrieve GPS postion from HDR files
    all_hdr_data <- ifcb_read_hdr_data(file.path(raw_folder, 
                                                 str_extract(roi_bins, "^D\\d{8}"), 
                                                 paste0(roi_bins, ".hdr")),
                                       gps_only = FALSE,
                                       verbose = FALSE)
    
    # Keep only relevant information and NA coordinate if fix is older than 10 minutes
    max_fix_age_min <- 10
    
    hdr_data <- all_hdr_data %>%
      select(any_of(c("sample", "gpsLatitude", "gpsLongitude", "timestamp",
                      "date", "year", "month", "day", "time",
                      "ifcb_number", "gpsTimeFromFix"))) %>%
      mutate(
        gpsLatitude    = if (!"gpsLatitude" %in% names(.)) NA_real_ else gpsLatitude,
        gpsLongitude   = if (!"gpsLongitude" %in% names(.)) NA_real_ else gpsLongitude,
        gpsTimeFromFix = if (!"gpsTimeFromFix" %in% names(.)) NA_character_ else gpsTimeFromFix
      ) %>%
      mutate(
        timestamp = as.POSIXct(timestamp, tz = "UTC"),
        fix_time  = readr::parse_datetime(gpsTimeFromFix,
                                          format = "%b/%d/%Y %H:%M:%OS",
                                          locale = readr::locale(tz = "UTC")),
        fix_age   = abs(as.numeric(difftime(fix_time, timestamp, units = "mins"))),
        stale     = !is.na(fix_age) & fix_age > max_fix_age_min,
        gpsLatitude  = if_else(stale, NA_real_, gpsLatitude),
        gpsLongitude = if_else(stale, NA_real_, gpsLongitude)
      ) %>%
      select(-gpsTimeFromFix, -fix_time, -fix_age, -stale)
    
    # Identify rows in hdr_data where GPS latitude or longitude is missing
    missing_position <- hdr_data %>%
      filter(is.na(gpsLatitude)) %>%
      filter(is.na(gpsLongitude))
    
    # If there are rows with missing GPS positions
    if (nrow(missing_position) > 0) {
      
      # Empty result used if a source can't be read
      empty_positions <- function(ts) {
        tibble(timestamp = ts, gpsLatitude = NA_real_, gpsLongitude = NA_real_)
      }
      
      # 1. Primary source: SveaFB files
      ferrybox_positions <- tryCatch(
        ifcb_get_ferrybox_data(missing_position$timestamp,
                               ferrybox_path,
                               max_time_diff_min = 5),
        error = function(e) {
          warning("Could not read SveaFB data: ", conditionMessage(e))
          empty_positions(missing_position$timestamp)
        }
      ) %>%
        mutate(source = if_else(!is.na(gpsLatitude) & !is.na(gpsLongitude),
                                "SveaFB", NA_character_))
      
      # 2. Secondary source: SveaAWS, only for timestamps FB could not fill
      still_missing <- ferrybox_positions %>%
        filter(is.na(gpsLatitude) | is.na(gpsLongitude)) %>%
        pull(timestamp)
      
      if (length(still_missing) > 0) {
        
        aws_positions <- tryCatch(
          ifcb_get_ferrybox_data(still_missing,
                                 ferrybox_path,
                                 ship = "SveaFB",            # check: should this be your AWS prefix?
                                 timestamp_param = "38067",
                                 max_time_diff_min = 5),
          error = function(e) {
            warning("Could not read SveaAWS data: ", conditionMessage(e))
            empty_positions(still_missing)
          }
        ) %>%
          select(timestamp,
                 gpsLatitude_aws = gpsLatitude,
                 gpsLongitude_aws = gpsLongitude)
        
        # Fill gaps with AWS, replacing lat/lon as a pair so sources are never mixed
        ferrybox_positions <- ferrybox_positions %>%
          left_join(aws_positions, by = "timestamp") %>%
          mutate(
            fill_aws     = (is.na(gpsLatitude) | is.na(gpsLongitude)) &
              !is.na(gpsLatitude_aws) & !is.na(gpsLongitude_aws),
            gpsLatitude  = if_else(fill_aws, gpsLatitude_aws, gpsLatitude),
            gpsLongitude = if_else(fill_aws, gpsLongitude_aws, gpsLongitude),
            source       = if_else(fill_aws, "SveaAWS", source)
          ) %>%
          select(-gpsLatitude_aws, -gpsLongitude_aws, -fill_aws)
      }
      
      # Rename GPS latitude and longitude columns in ferrybox_positions to avoid conflicts
      ferrybox_positions <- ferrybox_positions %>%
        rename(gpsLatitude_fb = gpsLatitude,
               gpsLongitude_fb = gpsLongitude)
      
      # Identify samples that could not get position from hdr nor ferrybox data
      no_position <- missing_position %>%
        left_join(ferrybox_positions, by = "timestamp") %>%
        mutate(gpsLatitude = coalesce(gpsLatitude, gpsLatitude_fb),
               gpsLongitude = coalesce(gpsLongitude, gpsLongitude_fb)) %>%
        filter(is.na(gpsLatitude)) %>%
        pull(sample)
      
      # Add comment, including which ferrybox source was used
      ferrybox_positions <- ferrybox_positions %>%
        filter(!is.na(gpsLatitude_fb)) %>%
        mutate(comment = paste0("GPS location originates from ferrybox data (", source, ")")) %>%
        select(-source)
      
      # Merge hdr_data with ferrybox_positions based on timestamps
      hdr_data <- hdr_data %>%
        mutate(gpsLatitude = ifelse(sample %in% no_position, -999, gpsLatitude),
               gpsLongitude = ifelse(sample %in% no_position, -999, gpsLongitude)) %>%
        left_join(ferrybox_positions, by = "timestamp") %>%
        mutate(gpsLatitude = coalesce(gpsLatitude, gpsLatitude_fb),
               gpsLongitude = coalesce(gpsLongitude, gpsLongitude_fb)) %>%
        select(-gpsLongitude_fb, -gpsLatitude_fb)
    }
    
    # Add position and PSD flags to metadata
    bins_metadata <- bin_cruises %>%
      left_join(hdr_data, by = c("pid" = "sample")) %>%
      # left_join(psd_flags, by = c("pid" = "sample")) %>%
      rename(latitude = gpsLatitude,
             longitude = gpsLongitude,
             cruise = cruise_no) %>%
      mutate(depth = 4,
             # qc_bad = ifelse(flag %in% skip_flags, TRUE, FALSE),
             # skip = ifelse(flag %in% skip_flags, TRUE, FALSE),
             qc_bad = NA,
             skip = ifelse(pid %in% blacklist, TRUE, FALSE),
             sample_type = "underway",
             in_baltic = ifelse(latitude == -999, "missing_position", ifcb_is_in_basin(latitude, longitude))) %>%
      mutate(tag = ifelse(in_baltic, "baltic", "skagerrak_kattegat")) %>%
      mutate(tag = ifelse(in_baltic == "missing_position", "missing_position", tag)) %>%
      select(pid, latitude, longitude, depth, qc_bad, skip, sample_type, cruise, tag, any_of("comment"))
    
    # Identify which bins to skip based on blacklist
    skipped <- blacklist[!str_detect(blacklist, "^D\\d{8}$")]
    skipped <- skipped[grepl(paste0("^D", year), skipped)]
    skipped <- unique(c(skipped, skip_bins))
    
    # Create a df with the blacklisted samples
    skip_df <- tibble(pid = skipped,
                      depth = 4,
                      qc_bad = TRUE,
                      skip = TRUE,
                      sample_type = "underway") %>%
      filter(!pid %in% bins_metadata$pid)
    
    # Append to metadata
    metadata_db <- bind_rows(bins_metadata, skip_df) %>%
      # bind_rows(skip_df) %>%
      filter(!str_detect(pid, "^D\\d{8}$"))
    
    # Find commented rows
    ferrybox_origin <- metadata_db %>%
      filter(!is.na(comment))
    
    # Download current sample metadata
    current_metadata <- ifcb_download_dashboard_metadata("https://ifcb-dashboard-utv.smhi.se/", "RV_Svea")
    
    # Find samples that are already commented
    already_commented <- current_metadata %>%
      filter(pid %in% ferrybox_origin$pid) %>%
      filter(grepl("GPS location originates from ferrybox data", comment_summary))
    
    # Remove comment if sample already commented
    metadata_db <- metadata_db %>%
      mutate(comment = ifelse(pid %in% already_commented$pid, NA, comment))
    
    # Write Dashboard metadata
    write_csv(metadata_db,
              metadata_file,
              na = "")
  }
}

# -------------------------------
# v4 Feature extraction
# -------------------------------

# Only extract features if there a any new files to process
if (length(bins_to_process) > 0) {
  
  cat("Extracting features...\n")
  
  # Extract v4 features
  ifcb_extract_features(data_folder = as.character(raw_folder),
                        features_folder = as.character(feature_folder),
                        blobs_folder = as.character(blobs_folder),
                        bins = bins_to_process,
                        parallel = TRUE,
                        multiblob = TRUE,
                        n_cores = 3,
                        feature_tag = "fea")
}

# -------------------------------
# PSD QC
# -------------------------------

# Read stored PSD results

if (file.exists(psd_fits_file)) {
  psd_fits <- read_csv(psd_fits_file, show_col_types = FALSE, progress = FALSE, name_repair = "unique_quiet")
  
  psd_fits <- psd_fits %>%
    rename(sample = dplyr::any_of("...1"))
  
  processed_bins <- as.character(psd_fits$sample)
} else {
  psd_fits <- data.frame()
  processed_bins <- as.character()
}

if (file.exists(psd_data_file)) {
  psd_data <- read_csv(psd_data_file, show_col_types = FALSE, progress = FALSE, name_repair = "unique_quiet", locale = locale(encoding = "UTF-8"))
  
  psd_data <- psd_data %>%
    rename(sample = dplyr::any_of("...1"))
  
  colnames(psd_data) <- gsub("\u03BC", "u", colnames(psd_data))
} else {
  psd_data <- data.frame()
}

if (file.exists(psd_flags_file)) {
  psd_flags <- read_csv(psd_flags_file, show_col_types = FALSE, progress = FALSE, name_repair = "unique_quiet")
} else {
  psd_flags <- data.frame()
}

if (!exists("empty_bins")) {
  empty_bins <- NA
}

# Keep only bins whose timestamp is NOT in processed_bins
bins_to_psd <- roi_bins[!roi_bins %in% processed_bins]

# Remove empty bins from bins_to_process
bins_to_psd <- setdiff(bins_to_psd, empty_bins)

if (length(bins_to_psd) > 0) {
  
  cat("Running PSD QC...\n")
  
  # Calculate the particle size distribution (PSD) using IFCB data from the specified folders
  psd <- ifcb_psd(feature_folder = feature_folder,
                  hdr_folder = raw_folder,
                  bins = bins_to_psd,
                  save_data = FALSE,
                  output_file = NULL,
                  plot_folder = psd_plot_folder,
                  use_marker = FALSE,
                  start_fit = 15,
                  r_sqr = 0.5,
                  beads = 10 ** 20,
                  bubbles = 110,
                  incomplete = c(1500, 3),
                  missing_cells = 0.5,
                  biomass = 3000,
                  bloom = 10,
                  humidity = 75,
                  micron_factor = 1/2.77,
                  fea_v = 4,
                  use_plot_subfolders = FALSE)
  
  # Supplementary bubble check, catches bubble samples missed by the PSD peak criterion
  bubble_hits <- flag_psd_bubbles(psd$data,
                                  min_esd = bubble_min_esd,
                                  min_frac = bubble_min_frac,
                                  min_n = bubble_min_n)
  
  psd$flags <- add_bubble_flags(psd$flags, bubble_hits$sample)
  
  # Bind data
  psd_data <- bind_rows(psd_data, psd$data)
  psd_fits <- bind_rows(psd_fits, psd$fits)
  psd_flags <- bind_rows(psd_flags, psd$flags)
  
  # Store PSD results
  write_csv(psd_flags, psd_flags_file, progress = FALSE)
  write_csv(psd_fits, psd_fits_file, progress = FALSE)
  write_csv(psd_data, psd_data_file, progress = FALSE)
}

# -------------------------------
# Classify images
# -------------------------------

# if (length(bins_to_process) > 0) {
#   
#   # Find already classified files
#   class_files <- list.files(class_folder, ".h5")
#   class_bins <- gsub("_class.h5", "", class_files)
#   
#   # Check file sizes
#   file_sizes <- file.size(roi_files)
#   
#   # Identify bins with 0 KB files
#   empty_bins <- unique(str_extract(roi_files[file_sizes == 0], "D\\d{8}T\\d{6}_IFCB\\d+"))
#   
#   # Identify files to classify
#   files_to_classify <- tibble(file = roi_files) %>%
#     filter(!str_detect(file, str_c(class_bins, collapse = "|"))) %>%
#     filter(!str_detect(file, str_c(skipped, collapse = "|"))) %>%
#     filter(!str_detect(file, str_c(empty_bins, collapse = "|"))) %>%
#     pull(file)
#   
#   if (!dir.exists(class_folder)) {
#     dir.create(class_folder, recursive = TRUE)
#   }
#   
#   cat("Classifying images...\n")
#   
#   for (bin in files_to_classify) {
#     ifcb_save_classification(roi_file = bin,
#                              output_folder = class_folder,
#                              format = "h5",
#                              gradio_url = "https://ifcb.serve.scilifelab.se/",
#                              model_name = cnn_model,
#                              verbose = FALSE)
#   }
# }

# -------------------------------
# Log successful completion
# -------------------------------

# completion_log <- file.path(repo_dir, "pipeline_run_log.txt")
# log_entry <- paste(Sys.time(), "- Pipeline completed successfully")
# cat(log_entry, file = completion_log, sep = "\n", append = TRUE)
