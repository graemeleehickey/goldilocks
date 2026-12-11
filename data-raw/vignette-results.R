# Reproduce saved simulations using the code and seeds in the vignettes.
# Run from the repository root: Rscript data-raw/vignette-results.R
# To refresh one example, append its name: calibrating-stopping-rules
# Only these two examples use this saved-results workflow. Ordinary package
# builds read their saved results and redraw the tables and figures.

main <- function() {
  root <- normalizePath(".")
  examples <- c("calibrating-stopping-rules", "endpoint-horizons-example")
  requested <- commandArgs(trailingOnly = TRUE)
  if (length(requested)) {
    stopifnot(all(requested %in% examples))
    examples <- requested
  }
  pkgload::load_all(root, quiet = TRUE)
  source_files <- c("DESCRIPTION", list.files("R", full.names = TRUE),
                    list.files("src", pattern = "\\.(cpp|h)$", full.names = TRUE))
  options(goldilocks.vignette.source_md5 = tools::md5sum(source_files),
          goldilocks.rebuild_vignettes = TRUE)

  # Render in a disposable directory, leaving only the verified saved results.
  work <- tempfile("goldilocks-vignette-results-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  inputs <- list.files("vignettes", pattern = "\\.(Rmd|R|rds|rda)$",
                       full.names = TRUE)
  stopifnot(all(file.copy(inputs, work)))
  for (example in examples) {
    message("Regenerating ", example)
    started <- proc.time()[["elapsed"]]
    rmarkdown::render(file.path(work, paste0(example, ".Rmd")),
                      envir = new.env(parent = globalenv()), quiet = TRUE)
    filename <- paste0(example, "-results.rds")
    saved <- readRDS(file.path(work, filename))
    stopifnot(length(saved$results) > 0L,
              length(saved$metadata$package_source_md5) > 0L)
    stopifnot(file.copy(file.path(work, filename),
                       file.path(root, "vignettes", filename), overwrite = TRUE))
    message("Saved ", filename, " (", round(proc.time()[["elapsed"]] - started),
            " seconds)")
  }
}
main()
