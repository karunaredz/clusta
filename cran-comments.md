## Submission

This is an update of `clusta` from version 1.0-1, the current CRAN
release, to version 1.1-0.

The main changes are:

* The exact dynamic programs now run in compiled C++ code through `Rcpp`.
  The package therefore now needs compilation. Results are the same as in
  version 1.0-1.
* A sparse engine for the spectral method lets it handle large data sets.
  It uses `RANN`, `Matrix` and `RSpectra`, which are new imports.
* The WCSS, projection, empirical-variance and sequence methods accept
  observation weights.
* The fitted-distribution method uses `FitVerse` when it is installed and
  `fitdistrplus` otherwise. `FitVerse` stays in Suggests.
* The unused `adjacency` argument of `clusta()` was removed.

Full details are in `NEWS.md`.

## Test environments

* Local Linux (Ubuntu), R 4.3.3
* macOS (Apple silicon), R 4.6.1, `devtools::check()` with `--as-cran`
* Windows, R-release, using Win-builder: to add before submission
* Windows, R-devel, using Win-builder: to add before submission
* macOS, using the R-hub or mac builder: to add before submission

## R CMD check results

macOS, R 4.6.1:

0 errors | 0 warnings | 0 notes

Local Linux, R 4.3.3: 0 errors | 1 warning | 1 note. The WARNING is about
the locale of that test machine, and the NOTE says the suggested package
`sClust` was not installed there. Neither comes from the package.

Win-builder results: to add before submission.

## Reverse dependencies

To check before submission, for example with `tools::package_dependencies(
"clusta", reverse = TRUE)` or the `revdepcheck` package. As of version
1.0-1 there were no known reverse dependencies.
