* `hazard()` now checks a multiphase fit for the ridge where a cdf or hazard
  phase's `nu` goes to 0 while `m` grows without bound (#779). Along it the
  phase tends to a power law in t that stops at 1, and only `m * nu` is
  identified, so a fit there can stop at any large `m` and still give it an
  ordinary z-test. The check moves `m` up tenfold with `m * nu` held, and
  `nu` up with `m` held, and asks the objective about each. It only
  reports: no fit is restarted or changed. The result is
  `fit$fit$limit_ridge`, and `print()` and `summary()` add a `Ridge:` line
  for a phase on the ridge. The `Limit check:` line says "not checked" for
  the ridge only where the check could not run.
