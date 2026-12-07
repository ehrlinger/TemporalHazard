* The `Limit check:` line of `print()` and `summary()` no longer reads a
  bare "none" where that overstates what was checked. On a fit that did not
  converge, or has no finite objective, it now says the checks that need an
  optimum (the unusable-Hessian and flat-span checks) did not run (#780).
  On a clean fit with a cdf or hazard phase whose `nu` and `m` are both
  free, it names the one limit no check sees: the ridge where `nu` goes to 0
  while `m` grows without bound. A fit on that ridge, such as `nu = 0.003`
  with `m = 337`, passes every check and reports `m` with an ordinary
  z-test; `?hazard` says how to tell (#779, which stays open for a check
  that catches it).
