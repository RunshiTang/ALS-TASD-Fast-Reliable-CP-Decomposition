args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script <- if (length(file_arg)) {
  sub("^--file=", "", file_arg[[1]])
} else {
  sourced_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(sourced_file) && nzchar(sourced_file)) sourced_file else "run_all.R"
}
script <- normalizePath(script, mustWork = TRUE)
root <- normalizePath(dirname(script), mustWork = TRUE)
source(file.path(root, "load_project.R"))
load_project(root)

# Defaults requested for the manuscript run: full mode and all detected logical
# cores minus one. Optional overrides are retained for smoke testing.
mode <- cli_arg("mode", "full")
if (!mode %in% c("quick", "full")) stop("--mode must be quick or full.", call. = FALSE)
detected_cores <- suppressWarnings(parallel::detectCores(logical = TRUE))
if (is.na(detected_cores) || detected_cores < 1L) detected_cores <- 1L
default_master_workers <- max(1L, detected_cores - 1L)
workers <- parse_integer_value(
  cli_arg("workers", as.character(default_master_workers)),
  "workers",
  1L
)
overwrite <- cli_flag("overwrite", FALSE)
seed <- parse_integer_value(cli_arg("seed", "20260904"), "seed", 0L)

# Prevent BLAS/OpenMP oversubscription inside the worker processes.
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

experiment_names <- c(
  "experiment1_method_comparison",
  "experiment2_signal_strength",
  "experiment3_statistical_rate",
  "experiment4_convergence_regimes",
  "experiment5_rank_one_speed",
  "experiment6_coherence",
  "experiment7_scaling_robustness",
  "experiment8_equal_strength",
  "experiment9_tasd_partII"
)

requested_text <- cli_arg("experiments", paste(seq_along(experiment_names), collapse = ","))
requested_ids <- suppressWarnings(as.integer(strsplit(requested_text, ",", fixed = TRUE)[[1]]))
if (!length(requested_ids) || anyNA(requested_ids) || any(!requested_ids %in% seq_along(experiment_names))) {
  stop("--experiments must be a comma-separated subset of 1,...,9.", call. = FALSE)
}
requested_ids <- unique(requested_ids)

rscript_name <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
rscript <- file.path(R.home("bin"), rscript_name)
figure_dir <- file.path(root, "figures")
ensure_directory(figure_dir)

# The final figure folder contains PDFs only. Remove old collected PDFs and any
# PNGs that may remain from an earlier version of the master runner.
old_collected <- list.files(
  figure_dir,
  pattern = "\\.(pdf|png)$",
  full.names = TRUE,
  ignore.case = TRUE
)
if (length(old_collected)) file.remove(old_collected)

copy_experiment_figures <- function(exp_index, exp_name) {
  source_dir <- file.path(root, "experiments", exp_name, "figures")
  if (!dir.exists(source_dir)) return(character(0))
  source_files <- list.files(
    source_dir,
    pattern = "\\.pdf$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  if (!length(source_files)) return(character(0))
  destination_files <- file.path(
    figure_dir,
    paste0("exp", exp_index, "_", basename(source_files))
  )
  copied <- file.copy(source_files, destination_files, overwrite = TRUE)
  if (!all(copied)) {
    warning("Some PDF figures from ", exp_name, " could not be copied to the master figure folder.", call. = FALSE)
  }
  destination_files[copied]
}

report_failure_details <- function(exp_dir) {
  progress_file <- file.path(exp_dir, "results", "progress.csv")
  results_file <- file.path(exp_dir, "results", "results.csv")

  if (file.exists(progress_file) && file.info(progress_file)$size > 0L) {
    progress <- tryCatch(utils::read.csv(progress_file, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(progress) && all(c("status", "error") %in% names(progress))) {
      messages <- unique(progress$error[progress$status != "ok" & nzchar(progress$error)])
      if (length(messages)) {
        message("Recorded worker error(s):")
        for (msg in head(messages, 10L)) message("  - ", msg)
      }
    }
  }

  if (file.exists(results_file) && file.info(results_file)$size > 0L) {
    results <- tryCatch(utils::read.csv(results_file, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
    if (!is.null(results) && all(c("fit_status", "fit_error") %in% names(results))) {
      messages <- unique(results$fit_error[results$fit_status == "error" & nzchar(results$fit_error)])
      if (length(messages)) {
        message("Recorded fit error(s):")
        for (msg in head(messages, 10L)) message("  - ", msg)
      }
    }
  }
}

message(
  "Master run: mode=", mode, "; experiments=", paste(requested_ids, collapse = ","),
  "; detected cores=", detected_cores, "; workers=", workers, "."
)
message("Collected PDF figures will be written to: ", figure_dir)

failed <- character(0)
for (exp_index in requested_ids) {
  exp_name <- experiment_names[[exp_index]]
  exp_dir <- file.path(root, "experiments", exp_name)
  run_file <- file.path(exp_dir, "run.R")
  plot_file <- file.path(exp_dir, "plot.R")

  message("\n============================================================")
  message("Experiment ", exp_index, "/", length(experiment_names), ": ", exp_name)
  message("============================================================")

  run_status <- system2(
    command = rscript,
    args = c(
      shQuote(run_file),
      paste0("--mode=", mode),
      paste0("--workers=", workers),
      paste0("--overwrite=", tolower(as.character(overwrite))),
      paste0("--seed=", derive_seed(seed, exp_index * 100000L))
    )
  )
  if (!identical(run_status, 0L)) {
    warning(exp_name, " computation returned status ", run_status, ".", call. = FALSE)
    report_failure_details(exp_dir)
    failed <- c(failed, exp_name)
    next
  }

  local_figure_dir <- file.path(exp_dir, "figures")
  if (dir.exists(local_figure_dir)) {
    stale_local_figures <- list.files(
      local_figure_dir,
      pattern = "\\.(pdf|png)$",
      full.names = TRUE,
      ignore.case = TRUE
    )
    if (length(stale_local_figures)) file.remove(stale_local_figures)
  }

  # Experiment 5 already writes PDF by default. The master runner never asks
  # any experiment for an additional PNG solely for final collection.
  plot_status <- system2(command = rscript, args = shQuote(plot_file))
  if (!identical(plot_status, 0L)) {
    warning(exp_name, " plotting returned status ", plot_status, ".", call. = FALSE)
    report_failure_details(exp_dir)
    failed <- c(failed, exp_name)
    next
  }

  copied <- copy_experiment_figures(exp_index, exp_name)
  message("Finished ", exp_name, ". Collected ", length(copied), " PDF figure(s).")
}

# Enforce the PDF-only contract for the final folder even if a stale PNG was
# placed there manually or by an older script during the run.
unwanted_pngs <- list.files(figure_dir, pattern = "\\.png$", full.names = TRUE, ignore.case = TRUE)
if (length(unwanted_pngs)) file.remove(unwanted_pngs)

if (length(failed)) {
  stop(
    "Master run finished with failures in: ",
    paste(unique(failed), collapse = ", "),
    ". Completed experiments and checkpoints were retained.",
    call. = FALSE
  )
}

message("\nAll requested experiments completed successfully.")
message("All collected PDF figures are in: ", figure_dir)
