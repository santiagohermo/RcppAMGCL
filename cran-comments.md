## Update

This is an update of RcppAMGCL (0.1.0 -> 0.1.1) that fixes the test error
reported under 'Additional issues' (valgrindExtra) on the CRAN check page.

The residual check computed its norms with `long double` `hypot`, which relied
on the extended range of x87 `long double`. Valgrind emulates `long double`
with double range, so squaring a right-hand side of magnitude about 1e200
overflowed and the test reported a non-finite residual. Norms are now
accumulated with scaled sums of squares in double precision, which does not
depend on the range of `long double`.

## Test environments

* Windows 11 x64: R 4.5.3 (2026-03-11 ucrt), OpenMP enabled.
* GitHub Actions: Ubuntu (R 4.3.3, release, devel), Windows (release,
  devel), and macOS (release), each with OpenMP enabled and disabled.
* GitHub Actions: Ubuntu, R release, tests run with
  `R -d valgrind --vanilla < tests/solver.R`. The 0.1.0 code reproduces the
  reported error in this setup; 0.1.1 passes with no valgrind errors.

Tests and examples use at most two threads.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking for future file timestamps ... NOTE
  unable to verify current time

  This NOTE comes from the local test machine being unable to reach the
  time server used by this check; it is unrelated to the package.

The full `R CMD check --as-cran` run included online incoming checks,
tests, examples, and PDF/HTML manuals.

There are no known CRAN reverse dependencies.
