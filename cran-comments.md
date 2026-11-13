## Resubmission

This is a resubmission of the first release of `clusta`.

In response to the CRAN review by Leonore Hochhauser:

* Added formatted references for the dynamic-programming and spectral methods
  to the `Description` field of `DESCRIPTION`.
* Reviewed every example previously wrapped in `\dontrun{}`. Examples that
  complete in under five seconds are now fully executable. The four examples
  that require approximately 11--44 seconds because they repeatedly fit the
  spectral method are now wrapped in `\donttest{}`.
* Added `MPDP`, the acronym for Mathematical Programming Dynamic Programming,
  to `inst/WORDLIST`.

## Test environments

* macOS, R 4.6.1
* Windows Server 2022, R-release 4.6.1, using Win-builder
* Windows Server 2022, R-devel, using Win-builder

## R CMD check results

0 errors | 0 warnings | 1 note

The remaining NOTE is the expected "New submission" note.
