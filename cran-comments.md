## Submission notes

This is an update from goldilocks 1.0.0 to 1.1.0. The maintainer and GPL-3 license are unchanged. The update adds reusable trial paths, prespecified changes in endpoint timing, and single-arm Kaplan-Meier Wald analysis; the complete changes are described in NEWS.md.

## Correction for the CRAN vignette failure

The [CRAN check report for version 1.0.0](https://cran.r-project.org/web/checks/check_results_goldilocks.html) records a failure on r-oldrel-macos-arm64 while rebuilding the ADVENT and ANTHEM-HFrEF vignettes. Forked R processes terminated with segmentation faults, followed by an error when their missing results were collected.

Ordinary builds now read saved simulation results for ADVENT, ANTHEM-HFrEF, ThermoCool AF, stopping-rule calibration, and the endpoint-horizon example. Tables and figures are regenerated during every build. The vignette sources retain the analysis code, settings, and seeds; the saved results include their source and software versions. The repository script `data-raw/vignette-results.R` regenerates these results. Simulations evaluated during routine vignette builds use one core, and all 20 vignettes remain included and are rebuilt during checks.

## Checks on 11 December 2026

The [five-platform check](https://github.com/graemeleehickey/goldilocks/actions/runs/48753183881) of source revision `7a61689fc2cfc6fa62df655d4648bd820fb5fde5` completed with no errors, warnings, or notes on:

- Ubuntu, R-devel 4.7.0.
- Ubuntu, R 4.6.2 and R 4.5.3.
- macOS Apple silicon, R 4.6.2.
- Windows, R 4.6.2.

These checks used `--as-cran --no-manual`; their standard GitHub Actions settings disable incoming and system-clock checks. The full test suite passed 4,223 expectations without failures, warnings, or skips on Linux and macOS. Windows passed 4,203 expectations, with one fork-specific test skipped. The [coverage check](https://github.com/graemeleehickey/goldilocks/actions/runs/48753183911) and [website build](https://github.com/graemeleehickey/goldilocks/actions/runs/48753183917) also passed.

A local full `R CMD check --as-cran --timings`, with incoming checks enabled, completed on macOS Apple silicon with R 4.5.3, HTML Tidy 5.8.0, and V8: **0 errors, 0 warnings, and 1 note**, explained below. The build took 45 seconds and the check 183 seconds; all 20 vignettes rebuilt in 30 seconds elapsed. Examples, compiled-code checks, and the PDF and HTML manuals passed. Under CRAN test conditions, 4,202 expectations passed and eight longer tests were skipped. This local check used the existing user compiler configuration; the GitHub checks use clean runner environments.

Representative vignette tables and figures and the revised stopping-plot example were inspected visually. Current CRAN package metadata lists no reverse dependencies, including packages using goldilocks in Suggests or Enhances.

The [dedicated R 4.5.2 Apple-silicon check](https://github.com/graemeleehickey/goldilocks/actions/runs/48754788018), using standard compiler settings on macOS Sequoia 15.8.2, completed with **0 errors, 0 warnings, and 1 incoming note** for archive size. All 20 vignettes rebuilt, including ADVENT and ANTHEM-HFrEF; both manuals passed. Under CRAN test conditions, 4,202 expectations passed and eight longer tests were skipped.

The official macbuilder result and the [current-R archive-retention run](https://github.com/graemeleehickey/goldilocks/actions/runs/48755148443) remain pending; their results must be recorded before submission. The latter changes only the GitHub workflow, leaving the checked package sources unchanged.

## Incoming note

- The source archive is approximately 5.6 MB. Saved simulation results use xz compression, and the build uses `--compact-vignettes=gs+qpdf`. The archive includes the reproducible vignette sources and saved calculations so that routine builds avoid repeating the larger simulations. Installed documentation occupies approximately 4.96 MB before filesystem allocation.
- The existing [NEJM protocol PDF](https://www.nejm.org/doi/suppl/10.1056/NEJMoa2212754/suppl_file/nejmoa2212754_protocol.pdf), cited in the PROMISE II vignette, returned HTTP 403 to the automated URL check. No examples, tests, or vignette calculations download this document.

The earlier local time-verification and Apple `xcrun_db` temporary-cache notes did not recur in the final local check.
