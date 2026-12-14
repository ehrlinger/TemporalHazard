# CRAN submission comments -- TemporalHazard 1.4.2

## Summary

This is an update to TemporalHazard 1.4.0, accepted 2026-12-07. It carries
the changes of 1.4.1, which was tagged on GitHub and not submitted, and the
fixes of 1.4.2.

We know this follows 1.4.0 closely. We are submitting now because most of
the work since is correctness: `hzr_bootstrap()` dropped good replicates as
flat fits (#662), `hzr_decompos()` returned a plausible but wrong number for
very small early-phase shapes (#592), and several warnings reported the
wrong cause for a failed stepwise screen. We would rather users not run
the 1.4.0 behaviour for the months a usual interval would leave it on CRAN.
`NEWS.md` opens the 1.4.2 section with the calls that now give a different
result.

## Test environments

Built from clean `git archive` exports. The submitted tarball is from commit
74a3b706; win-builder's three flavors and the first local check used
fd376ef4, which differs from it only in NEWS and vignette prose and in one
test file that `skip_on_cran()` skips:

* **Local:** macOS (aarch64-apple-darwin23), R 4.6.1, `R CMD check --as-cran`
  with the PDF manual, on the submitted tarball: Status OK. An earlier run
  on fd376ef4 gave one NOTE, "Days since last update: 6" (see Summary).
* **win-builder:** R-devel (2026-12-12 r91071), R-release (4.6.2) and
  R-oldrelease (4.5.3): Status OK on all three, on fd376ef4. R-devel again
  on the submitted tarball (74a3b706): Status OK.
* **GitHub Actions, `R CMD check --as-cran` with the manual:** the
  `check-release.yaml` run on the release branch: Ubuntu (devel, release),
  macOS (release) and Windows (devel, release, oldrel-1). Each reported one
  NOTE, "Skipping checking math rendering: package 'V8' unavailable", from
  the runners.
* **GitHub Actions, on every merge:** ubuntu-latest (R-devel, R-release,
  R-oldrel-1 and R 4.2, the declared minimum), macos-latest (R-release) and
  windows-latest (R-release).

## Check time

The timed steps on win-builder sum to 375 s on R-devel, 385 s on R-release
and 273 s on R-oldrelease. The largest is re-building the vignettes, 123 s
to 168 s; the tests take 43 s to 63 s. 1.4.0 summed to 371 s, 381 s and
267 s and was accepted.

## Reverse dependencies

There are none on CRAN
(`tools::package_dependencies(reverse = TRUE, which = "all")`).

## NOTEs

* "Days since last update: 6". This is the early update explained in the
  Summary.

win-builder reported Status OK on all three flavors.

## Background

* The package ships six datasets, about 58 KB compressed in total. Five are
  clinical reference datasets used in the vignettes and in parity tests
  against the original C/SAS HAZARD program; the sixth, `uslife2023`, is the
  2023 United States life table from the National Center for Health
  Statistics.
* Vignettes use Quarto (`VignetteBuilder: quarto`).
* Slow tests, including the SAS parity tests and multi-start multiphase fits,
  carry `skip_on_cran()` to stay within CRAN's time budget. They run on every
  GitHub Actions job, and the SAS parity tests, which need the reference
  outputs, run on the ubuntu-latest R-release job.
* DOI URLs in the vignettes (doi.org) may return HTTP 403 to automated
  checkers but resolve in a browser.
