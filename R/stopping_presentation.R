# Whether a known design permits immediate success; NULL means unknown.
immediate_success_from_design <- function(design) {
  if (!is.list(design)) return(NULL)
  if ("interim_look" %in% names(design) && !length(design$interim_look)) {
    return(FALSE)
  }
  if (!"Qn" %in% names(design) || is.null(design$Qn)) return(NULL)
  Qn <- design$Qn
  if (!is.numeric(Qn) || any(!is.finite(Qn)) || any(Qn < 0 | Qn > 1)) {
    return(NULL)
  }
  any(Qn < 1)
}

# Use the applied design, rather than observed counts, to select presentation.
# Observed immediate successes remain visible even with incomplete metadata.
show_immediate_success <- function(x) {
  frames <- if (is.data.frame(x)) {
    list(x)
  } else if (is.list(x)) {
    Filter(is.data.frame, x[c("sims", "summary", "trace", "traces")])
  } else {
    list()
  }
  observed <- vapply(frames, function(data) {
    any(data[["stop_immediate_success"]] > 0, na.rm = TRUE) ||
      any(data[["decision"]] == "stop_immediate_success", na.rm = TRUE) ||
      any(data[["stopping_reason"]] == "immediate_success", na.rm = TRUE)
  }, logical(1))
  if (any(observed)) return(TRUE)

  # Summary attributes are named by scenario so row subsets remain interpretable.
  display <- attr(x, "immediate_success_display", exact = TRUE)
  if (is.logical(display)) {
    if (is.data.frame(x) && "scenario" %in% names(x)) {
      display <- display[as.character(unique(x$scenario))]
    }
    if (!anyNA(display)) return(any(display))
  }

  designs <- lapply(c("stopping_rules", "decision_design", "arguments"), function(name) {
    attr(x, name, exact = TRUE)
  })
  if (inherits(x, "goldilocks_interim")) {
    designs <- c(designs, list(x$metadata$design))
  }
  for (design in designs) {
    enabled <- immediate_success_from_design(design)
    if (!is.null(enabled)) return(enabled)
  }

  metadata <- attr(x, "simulation_metadata", exact = TRUE)
  if (is.list(metadata) && length(metadata)) {
    if (is.data.frame(x) && "scenario" %in% names(x)) {
      metadata <- metadata[as.character(unique(x$scenario))]
    }
    enabled <- vapply(metadata, function(scenario) {
      for (design in scenario[c("decision_design", "arguments")]) {
        state <- immediate_success_from_design(design)
        if (!is.null(state)) return(state)
      }
      NA
    }, logical(1))
    if (any(enabled, na.rm = TRUE)) return(TRUE)
    if (!anyNA(enabled)) return(FALSE)
  }

  thresholds <- lapply(frames, function(data) {
    if ("immediate_success_threshold" %in% names(data)) {
      immediate_success_from_design(list(Qn = data$immediate_success_threshold))
    }
  })
  thresholds <- Filter(Negate(is.null), thresholds)
  if (length(thresholds)) return(any(unlist(thresholds)))

  # Legacy inputs without thresholds retain their column-based presentation.
  any(vapply(frames, function(data) {
    "stop_immediate_success" %in% names(data)
  }, logical(1)))
}

# Resolve each scenario separately before combining its simulation rows.
simulation_immediate_success_display <- function(data) {
  if (!"scenario" %in% names(data)) {
    return(rep.int(show_immediate_success(data), nrow(data)))
  }
  scenarios <- unique(data$scenario)
  index <- match(data$scenario, scenarios)
  display <- vapply(seq_along(scenarios), function(i) {
    show_immediate_success(data[index == i, , drop = FALSE])
  }, logical(1))
  display[index]
}
