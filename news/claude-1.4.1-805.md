* `?hazard` (`weights`) and the SAS migration vignette now say which HAZARD
  build `hazard()` reproduces for a `WEIGHT` statement: C-Version 4.4.6, built
  from the current source. The older C-Version 4.3.0 weights only an event
  row's log hazard, so a weighted job run under it gives different estimates
  (#805).
