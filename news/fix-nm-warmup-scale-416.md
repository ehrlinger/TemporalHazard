- A multiphase fit no longer depends on the units of its covariates (#416).
  Before, a covariate measured in large units (for example a count in the
  hundred thousands) could stop a fit short of its maximum with
  `converged = TRUE`: the Nelder-Mead warm-up and the perturbed restarts took
  steps far too large for its coefficient, and the badly conditioned Hessian
  set off a weak-identification warning that named sound baseline parameters,
  such as `alpha`, as flat. The restart that warning triggers then rejected
  the starts that had found the maximum. On the test fixture, multiplying the
  covariate by 1e5 lowered the log-likelihood by 0.24.

  Each start of a fit with covariates is now searched twice: once on the
  parameters as given, and once with each covariate coefficient measured per
  standard deviation of its covariate (weighted, when the fit has weights).
  The standardised search is kept only when its log-likelihood is higher by
  more than 1e-6 relative; a tie goes to the search on the parameters as
  given, the path a fit took before. `fit$fit$starts` gains a `coords` column
  naming the search each start kept. When the search not kept errors, a
  warning says so. `rcond` and the weak-identification check use the scaled
  coordinates, so they no longer change with a covariate's units. SAS's
  gradient test, `fit$fit$rel_gradient`, is still computed on the parameters
  as given, whichever search found the fit, and so, as in SAS, it does
  depend on units: it scales each component by `max(|theta|, 1)`, and for a
  covariate in very large units it can read as failed at the maximum (0.105
  against the 6e-6 it requires, on the test fixture with the covariate in
  units of 1e5; #747). The maximum found does not change; the reading starts an
  `nlm()` polish, kept only when it raises the log-likelihood.

  Some fits change. A fit with covariates takes about twice as long to
  search. On a well-identified model the result is unchanged or reaches a
  higher maximum. On a degenerate one, where a phase has nothing to fit, the
  second search can reach a higher log-likelihood with a shape parameter at a
  limit (`nu` at 0, or `t_half` running to infinity). A fit lower than one at
  a limit is not returned, so such a fit, which before #416 came back with
  the limit recorded, now stops with an error of class `hzr_limit_refusal`.
  In `hzr_stepwise()` such a refit is recorded in `refit_failures`, and the
  candidate does not enter. The remedy is the one the error gives: fix the
  shape that ran to its limit in `hzr_phase()`.
