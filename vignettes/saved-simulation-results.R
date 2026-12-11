# Shared setup for vignettes with saved simulation results.
rebuild_results <- isTRUE(getOption("goldilocks.rebuild_vignettes", FALSE))
if (!rebuild_results) {
  saved_results <- readRDS(results_file)
  list2env(saved_results$results, envir = knitr::knit_global())
}

save_vignette_results <- function(...) {
  if (!rebuild_results) return(invisible(NULL))
  results <- mget(c(...), envir = knitr::knit_global(), inherits = FALSE)
  saveRDS(list(
    results = results,
    metadata = list(
      vignette = basename(knitr::current_input()),
      source = readLines(knitr::current_input(), warn = FALSE),
      package_source_md5 = getOption("goldilocks.vignette.source_md5"),
      package_version = as.character(utils::packageVersion("goldilocks")),
      created = format(Sys.time(), tz = "UTC", usetz = TRUE),
      session = capture.output(utils::sessionInfo())
    )
  ), results_file, compress = "xz")
  invisible(NULL)
}
