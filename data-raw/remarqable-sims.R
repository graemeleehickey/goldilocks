# Reproduce the efficacy-only reMARQable vignette from the repository root.
# Author: Graeme L. Hickey
# Usage: Rscript data-raw/remarqable-sims.R [trials=1000] [draws=5000] [cores=4]

pkgload::load_all(".", quiet = TRUE)
source("inst/examples/remarqable.R")
args <- commandArgs(trailingOnly = TRUE)
N_trials <- if (length(args) >= 1L) as.integer(args[1]) else 1000L
N_impute <- if (length(args) >= 2L) as.integer(args[2]) else 5000L
ncores <- if (length(args) >= 3L) as.integer(args[3]) else 4L

# Every row defines its generating assumptions and changed decision settings.
scenarios <- data.frame(
  name = c("inferior", "null", "equal", "benefit", "lower_Sn_null", "lower_Sn_equal",
           "constant_null", "constant_equal", "faster_null", "faster_equal",
           "no_early_null", "no_early_equal"),
  efficacy_treatment = c(.35, .40, .55, .65, .40, .55, .40, .55, .40, .55, .40, .55),
  efficacy_control = .55,
  enrollment_rate = c(rep(5, 8), 10, 10, 5, 5),
  hazard_shape = c(rep("prior", 6), "constant", "constant", rep("prior", 4)),
  Sn300 = c(rep(.95, 4), .90, .90, rep(.95, 6)),
  Qn = c(rep(.99, 10), 1, 1),
  seed = 1824394L + seq_len(12)
)
simulations <- setNames(vector("list", nrow(scenarios)), scenarios$name)
for (i in seq_len(nrow(scenarios))) {
  scenario <- scenarios[i, ]
  design <- remarqable_design()
  design$enrollment_rate <- scenario$enrollment_rate
  design$hazard_shape <- scenario$hazard_shape
  design$Sn[2] <- scenario$Sn300
  design$Qn <- scenario$Qn
  message("Running ", scenario$name, ": ", N_trials, " trials; ", N_impute, " draws")
  simulations[[i]] <- remarqable_simulate(
    scenario$efficacy_treatment, scenario$efficacy_control,
    N_trials, N_impute, scenario$seed, ncores, design
  )
  print(remarqable_summary(simulations[[i]]))
}

# Compare the same generated trials using four times as many predictive draws.
# Trial streams keep generated enrollment and outcomes identical across runs.
precision <- setNames(vector("list", 2), c("null", "equal"))
for (name in names(precision)) {
  scenario <- scenarios[scenarios$name == name, ]
  message("Checking predictive precision for ", name)
  higher <- remarqable_simulate(scenario$efficacy_treatment, scenario$efficacy_control,
    min(200L, N_trials), 4L * N_impute, scenario$seed, ncores, remarqable_design())
  lower <- head(simulations[[name]]$trials, nrow(higher$trials))
  precision[[name]] <- list(higher = higher, comparison = data.frame(
    scenario = name, trials = nrow(lower), lower_draws = N_impute,
    higher_draws = 4L * N_impute,
    changed_enrollment = sum(lower$n != higher$trials$n),
    changed_early_claim = sum(lower$early_success != higher$trials$early_success),
    changed_success = sum(lower$success != higher$trials$success),
    lower_success = mean(lower$success), higher_success = mean(higher$trials$success)
  ))
}

# A saved worked path keeps package builds quick and deterministic.
RNGkind("L'Ecuyer-CMRG")
set.seed(1824394L)
design <- remarqable_design()
example <- remarqable_trial(.55, .55, N_impute, .Random.seed,
                            remarqable_boundaries(design), design, keep_trace = TRUE)
sources <- c("inst/examples/remarqable.R", "data-raw/remarqable-sims.R")
results <- list(
  scenarios = scenarios, simulations = simulations, precision = precision, example = example,
  metadata = list(author = "Graeme L. Hickey", source_md5 = tools::md5sum(sources),
    package_version = as.character(packageVersion("goldilocks")),
    R_version = R.version.string, source = "reMARQable protocol v5.2, efficacy-only adaptation",
    created = format(Sys.time(), tz = "UTC", usetz = TRUE),
    session = capture.output(sessionInfo()))
)
saveRDS(results, "vignettes/remarqable-results.rds", compress = "xz")
