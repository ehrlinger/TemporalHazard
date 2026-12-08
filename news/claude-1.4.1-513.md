* `?hazard` now says, under `weights`, that a total weight near 1e10 is not
  supported: the optimizer treats a log-likelihood of -1e10 or below as
  infeasible, so such a fit can be refused with `hzr_infeasible_start`.
  Rescale the weights first (#513).
