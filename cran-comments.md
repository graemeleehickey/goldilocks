## Submission notes

This update from goldilocks 1.0.0 to 1.1.0 adds reusable trial paths for calibrating stopping rules, prespecified changes in endpoint timing, and a single-arm Kaplan-Meier Wald test. Donald Musgrove is a new package author. The maintainer and GPL-3 license are unchanged.

## Correction for the CRAN vignette failure

The [CRAN checks for version 1.0.0](https://cran.r-project.org/web/checks/check_results_goldilocks.html) reported segmentation faults in forked R processes when rebuilding ADVENT and ANTHEM-HFrEF on `r-oldrel-macos-arm64`. These vignettes and ThermoCool AF now run their simulations on one core during the build, with the same statistical settings and seeds.

The longer stopping-rule calibration, endpoint-horizon, inspIRE, and reMARQable examples use saved simulation results. Their sources include the analysis code, settings, and seeds. The build regenerates the tables and figures.

## Checks on 13 December 2026

On macOS Tahoe 26.7.3 (Apple silicon, R 4.5.3), `R CMD check --as-cran --timings` on the submission archive completed with **0 errors, 0 warnings, and 0 notes**. Incoming checks were enabled. All 20 vignettes rebuilt in 88 seconds. Installation, examples, compiled code, and the PDF and HTML manuals passed. Under CRAN settings, 4,023 expectations passed and eight tests were skipped.

The [separate check on Apple silicon with R 4.5.2](https://github.com/graemeleehickey/goldilocks/actions/runs/49124515332) (macOS Sequoia 15.8.3) completed with **0 errors, 0 warnings, and 0 notes**, including incoming checks and both manuals. Its log confirms that ADVENT and ANTHEM-HFrEF both finished rebuilding.

The [five GitHub Actions checks](https://github.com/graemeleehickey/goldilocks/actions/runs/49124511915) also completed with **0 errors, 0 warnings, and 0 notes** on Ubuntu (R 4.5.3, R 4.6.2, and R-devel 4.7.0), macOS (R 4.6.2), and Windows (R 4.6.2). These checks used `--as-cran --no-manual` with incoming and system clock checks disabled. Linux and macOS passed 4,044 expectations each. Windows passed 4,024, with one test of parallel simulation reproducibility skipped.

The full local suite passed all 4,044 expectations with `survival` 3.8-6 and again with 3.8-13, the current CRAN version. Neither run produced warnings or skipped tests.

The CRAN package index listed no reverse dependencies, including packages that use goldilocks in `Suggests` or `Enhances`.

## Submission archive

The archive `goldilocks_1.1.0.tar.gz` (4,841,167 bytes) was built from [revision `033d7b2`](https://github.com/graemeleehickey/goldilocks/commit/033d7b23fe6bbf6836725f2261457e28e6fa8da2) using `R CMD build --compact-vignettes=gs+qpdf`.

SHA-256 `8e16968062e2e847c3c412bfbf8a67428ee5731f2aacff264f9d68ce36e40e9d`
