* The `Limit check:` line of `print()` and `summary()` no longer reads a
  bare "none" where that overstates what was checked. On a fit that did not
  converge, or has no finite objective, it now says the checks that need an
  optimum (the unusable-Hessian and flat-span checks) did not run (#780).
  Where the ridge check below could not run, on a fit with a cdf or
  hazard phase whose `nu` and `m` are both free, it says the ridge where
  `nu` goes to 0 while `m` grows without bound was not checked (#779).
