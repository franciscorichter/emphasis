## Submission

emphasis 1.2.0, a minor release after 1.1.1. It changes defaults and adds options of the estimator (listed in
NEWS.md): the stopping rule `projected` is the default, the M-step uses BOBYQA under the exponential link with a
finite box and puts its start inside the box, a conditioned fit starts from a constant-rate fit and gives its
unconditioned start at most a quarter of its clock, and a failed final E-step under the thinning proposal is
retried.

## Test environments

* Local: macOS (arm64), R 4.4.0: `R CMD check --as-cran` on the built tarball.

## R CMD check results

0 errors | 0 warnings | 1 note

* "checking for future file timestamps ... NOTE: unable to verify current time" comes from the local
  machine's network and does not concern the package.
