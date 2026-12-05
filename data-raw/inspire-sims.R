# Reproduce the simplified inspIRE vignette results from the repository root.
# Author: Graeme L. Hickey
# Usage: Rscript data-raw/inspire-sims.R [trials=10000] [draws=5000] [cores=1]

pkgload::load_all(".", quiet = TRUE)
source("inst/examples/inspire.R")
args <- commandArgs(trailingOnly = TRUE)
N_trials <- if (length(args) >= 1L) as.integer(args[1]) else 10000L
N_impute <- if (length(args) >= 2L) as.integer(args[2]) else 5000L
ncores <- if (length(args) >= 3L) as.integer(args[3]) else 1L
scenarios <- data.frame(
  name = c("null", "effectiveness_60", "effectiveness_65", "effectiveness_70"),
  effectiveness = c(0.50, 0.60, 0.65, 0.70),
  seed = 20261205L + 1:4
)
simulations <- setNames(vector("list", nrow(scenarios)), scenarios$name)
for (i in seq_len(nrow(scenarios))) {
  message("Running ", scenarios$name[i], ": ", N_trials, " trials, ", N_impute, " draws")
  simulations[[i]] <- inspire_simulate(
    effectiveness = scenarios$effectiveness[i], N_trials = N_trials,
    N_impute = N_impute, seed = scenarios$seed[i], ncores = ncores,
    design = inspire_design()
  )
  print(inspire_summary(simulations[[i]]))
}
results <- list(
  scenarios = scenarios, simulations = simulations,
  metadata = list(
    author = "Graeme L. Hickey",
    source = "inspIRE Wave II SAP v1.0, Appendix I; simplified effectiveness-only design",
    helper_md5 = unname(tools::md5sum("inst/examples/inspire.R")),
    generator_md5 = unname(tools::md5sum("data-raw/inspire-sims.R")),
    R_version = R.version.string,
    package_version = as.character(packageVersion("goldilocks")),
    created = format(Sys.time(), tz = "UTC", usetz = TRUE),
    session = capture.output(sessionInfo())
  )
)
saveRDS(results, "vignettes/inspire-results.rds", compress = "xz")
