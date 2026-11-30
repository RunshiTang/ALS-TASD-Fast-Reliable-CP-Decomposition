load_project <- function(root = getwd(), envir = .GlobalEnv) {
  root <- normalizePath(root, mustWork = TRUE)
  files <- c(
    "dependencies.R",
    "utils.R",
    "tensor_utils.R",
    "data_generation.R",
    "losses.R",
    "als.R",
    "tasd.R",
    "baselines.R",
    "parallel_utils.R",
    "experiment_utils.R",
    "plot_utils.R"
  )
  for (file in files) {
    sys.source(file.path(root, "R", file), envir = envir)
  }
  invisible(root)
}
