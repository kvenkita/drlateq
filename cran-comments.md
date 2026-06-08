## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.

The local check reports one NOTE, "unable to verify current time", which is an
environmental issue on the check machine; it does not appear on the continuous
integration environments listed below.

## Test environments

* Local: Windows 11, R 4.4.3
* GitHub Actions (R-CMD-check):
  * macos-latest (R release)
  * windows-latest (R release)
  * ubuntu-latest (R release, R devel, R oldrel-1)

All five CI configurations passed with 0 errors, 0 warnings, 0 notes.

## Notes for the CRAN team

* This package vendors the frozen M-estimation core of the 'drlate' package
  (the files `R/core-*.R`) so that it is fully self-contained; 'drlate' is not
  a dependency.
* A few examples and the doubly-robust quantile bootstrap are wrapped in
  `\donttest{}` because, by design, they run a resampling procedure that
  exceeds the 5-second example limit. The corresponding fast (analytic) paths
  are exercised in the runnable examples and the test suite.
* The DESCRIPTION contains domain terms that the spell checker may flag but are
  spelled correctly: LDTE, LQTE, Abadie, Frolich, Melly, Imbens, kappa, and
  noncompliance.
* The DOIs in the DESCRIPTION reference the underlying econometric methods and
  resolve correctly.
