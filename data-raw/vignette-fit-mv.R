# Regenerates inst/extdata/vignette-fit-mv.rds, the multivariable fit the
# clinical-analysis-walkthrough vignette loads instead of refitting.
#
# The fit refits the stepwise selection's model with the early phase's
# shape free. It needs the stepwise fit, which the vignette loads from
# vignette-fit-step.rds, so regenerate that file and reinstall the package
# first. The vignette
# loads this file when it is present and refits when it is not;
# tests/testthat/test-vignette-fit-step.R refits and compares, so a stale
# file fails CI.
#
# Run from the package root, with the current package installed:
#   Rscript data-raw/vignette-fit-mv.R
#
# It runs the vignette's own code, every chunk up to and including
# `multivariable-fit`, through the helper the test uses, so the stored fit
# cannot drift from the code the vignette shows.

library(TemporalHazard)
source("tests/testthat/helper-vignette-code.R")
env <- run_vignette_through(
  "vignettes/clinical-analysis-walkthrough.qmd", "multivariable-fit"
)
fit_mv <- env$fit_mv
stopifnot(inherits(fit_mv, "hazard"), isTRUE(fit_mv$fit$converged))

attr(fit_mv, "generated_with") <- as.character(
  utils::packageVersion("TemporalHazard")
)
saveRDS(fit_mv, "inst/extdata/vignette-fit-mv.rds", compress = "xz")
