args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script <- if (length(file_arg)) {
  sub("^--file=", "", file_arg[[1]])
} else {
  sourced_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(sourced_file) && nzchar(sourced_file)) sourced_file else "test_run.R"
}
script <- normalizePath(script, mustWork = TRUE)
root <- normalizePath(dirname(script), mustWork = TRUE)
source(file.path(root, "load_project.R"))
load_project(root)

check_dependencies(TRUE)

workers <- parse_integer_value(cli_arg("workers", "2"), "workers", 1L)
test_all <- cli_flag("all", FALSE)
keep_temp <- cli_flag("keep-temp", FALSE)
selected_ids <- if (test_all) seq_len(9L) else 5L

rscript_name <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
rscript <- file.path(R.home("bin"), rscript_name)
if (!file.exists(rscript)) stop("Rscript was not found at ", rscript, ".", call. = FALSE)

copy_source_tree <- function(from, to) {
  ensure_directory(to)
  entries <- list.files(from, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  for (entry in entries) {
    name <- basename(entry)
    if (name %in% c("results", "figures", ".git", ".Rproj.user")) next
    destination <- file.path(to, name)
    if (dir.exists(entry)) {
      copy_source_tree(entry, destination)
    } else {
      ok <- file.copy(entry, destination, overwrite = TRUE)
      if (!ok) stop("Could not copy test source file: ", entry, call. = FALSE)
    }
  }
  invisible(to)
}

test_root <- file.path(tempdir(), paste0("ALS_TASD_smoke_", Sys.getpid()))
if (dir.exists(test_root)) unlink(test_root, recursive = TRUE, force = TRUE)
copy_source_tree(root, test_root)
if (!keep_temp) on.exit(unlink(test_root, recursive = TRUE, force = TRUE), add = TRUE)

if (5L %in% selected_ids) {
  exp5_figure_dir_before <- file.path(
    test_root, "experiments", "experiment5_rank_one_speed", "figures"
  )
  if (dir.exists(exp5_figure_dir_before)) {
    stop(
      "Smoke-test setup error: Experiment 5 figure directory already exists. ",
      "The test must exercise automatic figure-directory creation.",
      call. = FALSE
    )
  }
}

message(
  "Running isolated smoke test in: ", test_root,
  "\nExperiments: ", paste(selected_ids, collapse = ","),
  "; mode=quick; workers=", workers, "."
)

status <- system2(
  command = rscript,
  args = c(
    shQuote(file.path(test_root, "run_all.R")),
    "--mode=quick",
    paste0("--workers=", workers),
    paste0("--experiments=", paste(selected_ids, collapse = ",")),
    "--overwrite=true",
    "--seed=20260904"
  )
)
if (!identical(status, 0L)) {
  stop("Smoke test failed because the isolated master run returned status ", status, ".", call. = FALSE)
}

final_figure_dir <- file.path(test_root, "figures")
pdfs <- list.files(final_figure_dir, pattern = "\\.pdf$", full.names = TRUE, ignore.case = TRUE)
pngs <- list.files(final_figure_dir, pattern = "\\.png$", full.names = TRUE, ignore.case = TRUE)
if (length(pngs)) stop("PDF-only figure test failed: PNG files were found in the final figure folder.", call. = FALSE)

for (id in selected_ids) {
  pattern <- paste0("^exp", id, "_.*\\.pdf$")
  if (!any(grepl(pattern, basename(pdfs), ignore.case = TRUE))) {
    stop("No collected PDF was found for experiment ", id, ".", call. = FALSE)
  }
}

if (5L %in% selected_ids) {
  exp5_dir <- file.path(test_root, "experiments", "experiment5_rank_one_speed")
  completion_file <- file.path(exp5_dir, "results", "COMPUTATION_COMPLETE.txt")
  progress_file <- file.path(exp5_dir, "results", "progress.csv")
  result_file <- file.path(exp5_dir, "results", "results.csv")
  local_figure_dir <- file.path(exp5_dir, "figures")
  local_pdf <- file.path(local_figure_dir, "rank_one_speed.pdf")

  if (!dir.exists(local_figure_dir)) {
    stop("Experiment 5 did not create its figures/ directory.", call. = FALSE)
  }
  if (!file.exists(completion_file)) stop("Experiment 5 did not write COMPUTATION_COMPLETE.txt.", call. = FALSE)
  if (!file.exists(progress_file)) stop("Experiment 5 did not write progress.csv.", call. = FALSE)
  if (!file.exists(result_file)) stop("Experiment 5 did not write results.csv.", call. = FALSE)
  if (!file.exists(local_pdf)) stop("Experiment 5 did not generate rank_one_speed.pdf.", call. = FALSE)

  progress <- utils::read.csv(progress_file, stringsAsFactors = FALSE)
  if (!all(progress$status == "ok")) {
    bad <- unique(progress$error[progress$status != "ok" & nzchar(progress$error)])
    stop("Experiment 5 has failed worker jobs: ", paste(head(bad, 5L), collapse = " | "), call. = FALSE)
  }

  results <- utils::read.csv(result_file, stringsAsFactors = FALSE, check.names = FALSE)
  if (!nrow(results)) stop("Experiment 5 results.csv is empty.", call. = FALSE)
  if ("fit_status" %in% names(results) && any(results$fit_status != "ok")) {
    bad <- unique(results$fit_error[results$fit_status != "ok" & nzchar(results$fit_error)])
    stop("Experiment 5 has failed fits: ", paste(head(bad, 5L), collapse = " | "), call. = FALSE)
  }
}

message("\nTEST PASSED.")
message("Collected PDFs: ", length(pdfs), "; collected PNGs: 0.")
if (keep_temp) message("Temporary test project retained at: ", test_root)
