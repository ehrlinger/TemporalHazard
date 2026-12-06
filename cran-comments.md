# CRAN submission comments -- TemporalHazard 1.4.0

## Summary

This is an update to TemporalHazard 1.3.0, accepted 2026-11-08. It carries
the changes of 1.3.1 and 1.3.2, which were tagged on GitHub and not
submitted, and the fixes of 1.4.0.

1.3.1 and 1.3.2 were patch releases, but some calls that ran under 1.3.0
now give a different result. A multiphase fit whose shape parameter has run to a hard
limit is now refitted from a grid of starts with a warning, or refused with
an error that names the parameter (1.3.1). Fits of data with interval- or
left-censored rows now conserve events, and a multiphase fit with covariates
is searched on standardized coefficients as well, so it no longer depends on
the covariates' units (1.3.2). The package now requires R >= 4.2.0. `NEWS.md`
opens each section with these changes.

## Test environments

TO FILL before submitting, from the logs of this tarball's checks:

* **Local:** `R CMD check --as-cran` with the PDF manual, on a tarball built
  from a clean `git archive` export.
* **win-builder:** R-devel, R-release and R-oldrelease, with per-step timings.
* **GitHub Actions, `R CMD check --as-cran` with the manual:** the
  `check-release.yaml` run on `main` after this bump.
* **GitHub Actions, on every merge:** ubuntu-latest (R-devel, R-release,
  R-oldrel-1 and R 4.2, the declared minimum), macos-latest (R-release) and
  windows-latest (R-release).

## Check time

TO FILL from win-builder's `00check.log`. 1.3.0 took 5 min 3 s on win-builder
R-devel and was accepted.

## Reverse dependencies

TO FILL from `tools::package_dependencies(reverse = TRUE, which = "all")`.

## NOTEs

TO FILL from the win-builder checks.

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
