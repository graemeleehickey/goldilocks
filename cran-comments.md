## Submission notes

This is an update from goldilocks 1.0.0 to 1.1.0. The maintainer and GPL-3 license are unchanged. The update adds reusable trial paths, prespecified changes in endpoint timing, and single-arm Kaplan-Meier Wald analysis; the complete changes are described in NEWS.md.

## Correction for the CRAN vignette failure

The [CRAN check report for version 1.0.0](https://cran.r-project.org/web/checks/check_results_goldilocks.html) records a failure on r-oldrel-macos-arm64 while rebuilding the ADVENT and ANTHEM-HFrEF vignettes. Forked R processes terminated with segmentation faults, followed by an error when their missing results were collected.

ADVENT, ANTHEM-HFrEF, and ThermoCool AF recompute their evaluated simulations on one core during each build. Their settings and seeds are unchanged, and regenerated result objects, including their attributes, were checked against the previous saved results. Saved results are retained for the longer stopping-rule calibration and endpoint-horizon examples, with tables and figures regenerated during every build. Their vignette sources retain the analysis code, settings, and seeds; the saved results include their source and software versions. The repository script `data-raw/vignette-results.R` regenerates these two examples. The existing precomputed examples are unchanged. All 20 vignettes remain included and are rebuilt during checks.

## Checks on 11 December 2026

The [five-platform check](https://github.com/graemeleehickey/goldilocks/actions/runs/48829088598) of source revision `e43e51dc0016a6ad7c8342d93001014562a31368` completed with no errors, warnings, or notes on:

- Ubuntu, R-devel 4.7.0.
- Ubuntu, R 4.6.2 and R 4.5.3.
- macOS Apple silicon, R 4.6.2.
- Windows, R 4.6.2.

These checks used `--as-cran --no-manual`; their standard GitHub Actions settings disable incoming and system-clock checks. The full test suite passed 4,223 expectations without failures, warnings, or skips on Linux and macOS. Windows passed 4,203 expectations, with one fork-specific test skipped. The [coverage check](https://github.com/graemeleehickey/goldilocks/actions/runs/48829089225) and [website build](https://github.com/graemeleehickey/goldilocks/actions/runs/48829088999) also passed.

The exact submission archive also passed a full local `R CMD check --as-cran --timings`, with incoming checks enabled, on macOS Apple silicon with R 4.5.3, HTML Tidy 5.8.0, and V8: **0 errors, 0 warnings, and 1 note**, explained below. The check took 230 seconds; all 20 vignettes rebuilt in 88 seconds elapsed. Examples, compiled-code checks, and the PDF and HTML manuals passed. Under CRAN test conditions, 4,202 expectations passed and eight longer tests were skipped. This local check used the existing user compiler configuration; the GitHub checks use clean runner environments.

Representative vignette tables and figures and the revised stopping-plot example were inspected visually. Current CRAN package metadata lists no reverse dependencies, including packages using goldilocks in Suggests or Enhances.

The [dedicated R 4.5.2 Apple-silicon check](https://github.com/graemeleehickey/goldilocks/actions/runs/48829137963), using standard compiler settings on macOS Sequoia 15.8.3, completed with **0 errors, 0 warnings, and 1 incoming note** for archive size. All 20 vignettes rebuilt, including ADVENT and ANTHEM-HFrEF; both manuals passed. Under CRAN test conditions, 4,202 expectations passed and eight longer tests were skipped.

The [official macbuilder check](https://mac.R-project.org/macbuilder/results/1797008710-f371b0a62b181b79/) of the exact submission archive completed with **0 errors, 0 warnings, and 0 notes**. The service reports R 4.6.1 Patched on Apple M1, macOS Tahoe 26.6. Installation, examples, tests, vignette rebuilding, and the PDF manual passed; the reported check time was 2 minutes 48 seconds. This service run did not include CRAN incoming checks; those were included in the full local check above.

The submission archive was built with R 4.6.2 in the successful macOS GitHub job, using `R CMD build` with `--compact-vignettes=gs+qpdf`. Its packaged source files and DESCRIPTION fields were verified against the checked revision. Archive: `goldilocks_1.1.0.tar.gz`, 5,335,674 bytes. SHA-256: `52c8cfe137edcd99b1c32e1fddafb26bee6f510a63e23e12d509f99d9586b15b`.

## Incoming note

- The source archive is approximately 5.3 MB. Saved simulation results use xz compression, and the build uses `--compact-vignettes=gs+qpdf`. The archive includes the reproducible vignette sources and saved calculations so that routine builds avoid repeating the larger simulations. Installed documentation occupies approximately 4.96 MB before filesystem allocation.
- The existing [NEJM protocol PDF](https://www.nejm.org/doi/suppl/10.1056/NEJMoa2212754/suppl_file/nejmoa2212754_protocol.pdf), cited in the PROMISE II vignette, returned HTTP 403 to the automated URL check. No examples, tests, or vignette calculations download this document.

The earlier local time-verification and Apple `xcrun_db` temporary-cache notes did not recur in the final local check.
