* `hzr_bootstrap()` no longer reads a genuine maximum as flat when one
  extreme covariate value cuts its check's step short (#662). With
  `x = -9999` on one censored row, the step along the direction of
  largest variance was about 1e-3 against a standard deviation of 0.086,
  and the fit's own maximum fell by less than the tolerance there. The
  bootstrap warned that the fit was flat and dropped 28 of 60 replicates.
  When the fit has a variance matrix, the check now also asks the fall to
  reach half of what it predicts for that step, so it keeps all 60. A fit
  without one is read as before. Along a
  separation the fall is far below that prediction, so those fits are
  still caught. A step so short that even the prediction is lost to
  rounding no longer reports a flat likelihood.
* The failure reason for a replicate whose likelihood is flat or still
  rising now reads `"likelihood flat or still rising past the estimate
  (not a unique finite maximum)"`. The old reason, "no unique finite
  maximum", was wrong for a refit that stopped short of a finite maximum,
  which the same check drops (#662). The warnings name that case too, and
  when many replicates are dropped they suggest checking convergence and
  other starts before simplifying the model.
* A conserved phase that has vanished from a multiphase fit is now
  recorded under `control$phase_share_tol = 0`, or any value below 1e-8,
  which switches off the identifiability warning (#575). The
  `"coe_phase_vanished"` record keeps 1e-8 as its floor and raises its
  own warning when that warning is off. When the post-fit boundary check
  cannot run and `$boundary` stays `NA`, the record is now announced
  rather than lost.
