## Submission notes

This is an update from goldilocks 1.0.0 to 1.1.0. The main changes include reusable trial paths for calibrating stopping rules, prespecified changes in endpoint timing, and a single-arm Kaplan-Meier Wald test. Donald Musgrove has been added as a package author.

This release also addresses the CRAN check failure on `r-oldrel-macos-arm64`. Evaluated vignette simulations now run on a single core to avoid segmentation faults in forked R processes.

## Test environments

* Local macOS Tahoe 26.7.3 (Apple silicon), R 4.5.3
* GitHub Actions, macOS 15 (Apple silicon), R 4.5.2
* GitHub Actions, macOS latest, R release
* GitHub Actions, Windows latest, R release
* GitHub Actions, Ubuntu latest, R oldrel-1
* GitHub Actions, Ubuntu latest, R release
* GitHub Actions, Ubuntu latest, R devel

## R CMD check results

0 errors | 0 warnings | 0 notes

All 20 vignettes build and rebuild successfully, including ADVENT and ANTHEM-HFrEF on macOS Apple silicon with R 4.5.2.

## Reverse dependencies

There are no reverse dependencies on CRAN.
