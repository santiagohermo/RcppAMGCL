# RcppAMGCL 0.1.1

* The reported residual no longer depends on the range of `long double`.
  Norms are accumulated with scaled sums of squares in double precision, in
  units of a power of two near `max(abs(b))`. This fixes a spurious
  "computed residual is non-finite" error for right-hand sides of extreme
  magnitude where `long double` has only double range (e.g. under valgrind).
* Non-finite intermediate residuals are now reported as an error instead of
  being treated as an exact solve.

# RcppAMGCL 0.1.0

* Add AMG-preconditioned CG and BiCGStab for general `Matrix::dgCMatrix`
  and symmetric `Matrix::dsCMatrix` inputs.
* Accept finite real numeric vector and one-column matrix right-hand sides.
* Add one-off solves and reusable solver objects with owned matrix storage.
* Compute independent residuals from the hierarchy's owned matrix without
  retaining a second CSR copy; preserve 64-bit C++ indices.
* Add optional OpenMP setup and solve acceleration, with one thread by
  default and scoped thread settings.
* Parallelize independent residuals on large systems using fixed blocks and
  overflow-resistant norms, with the same serial fallback and thread cap.
* Add build capability reporting and an R-independent C++ interface.
* Include setup context in AMGCL hierarchy errors while retaining the
  underlying diagnostic.
* Bundle pinned AMGCL 1.4.5 with its license notices.
