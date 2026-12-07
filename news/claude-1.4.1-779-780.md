* The `Limit check:` line of `print()` and `summary()` no longer reads
  "none" where that overstates what was checked. A fit that did not converge,
  or has no finite objective, now reads "not checked": the checks that need
  an optimum did not run on it (#780). A fit the checks passed reads
  "none found" and names the one limit they do not see, the ridge where `nu`
  goes to 0 while `m` grows without bound. A fit on that ridge, such as
  `nu = 0.003` with `m = 337`, passes every check and reports `m` with an
  ordinary z-test; `?hazard` says how to tell (#779, which stays open for a
  check that catches it).
