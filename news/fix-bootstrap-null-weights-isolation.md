* **`hzr_bootstrap()` keeps an unweighted fit unweighted.** When a fit's call
  said `weights = w` and `w` was `NULL`, as in a wrapper with an optional
  weights argument, the bootstrap looked `w` up again. It could then use an
  unrelated `w`, giving wrong estimates and standard errors with every
  replicate a success and no warning, or stop with `object 'w' not found`. If
  you bootstrapped such a fit, run it again.
