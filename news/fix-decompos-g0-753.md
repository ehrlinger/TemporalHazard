* A multiphase fit no longer subtracts a non-zero cumulative hazard at time
  0. Every row without an entry time is evaluated at 0, and the code relied on
  H(0) = 0. The decomposition evaluates a time of 0 at
  `.Machine$double.xmin`, which is 0 to working precision for an ordinary
  shape but not for an extreme one: with `nu` near 50 the early phase's G is
  about 0.16 there. A fit that reached such a shape with `time_lower = 0` on
  its rows (as `Surv(type = "interval2")` gives right-censored rows) had that
  amount subtracted from its log-likelihood, gradient, Hessian and conserved
  event sum, with no warning. The cumulative hazard and its start-time
  derivatives are now exactly 0 at time 0, and `predict()` at time 0 returns
  a cumulative hazard of 0 with a standard error of 0 at every shape (#753).
