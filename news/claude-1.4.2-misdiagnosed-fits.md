* `hzr_bootstrap()` no longer reads a genuine maximum as flat when one
  extreme covariate value cuts its check's step short (#662). With
  `x = -9999` on one censored row, the step along the direction of
  largest variance was about 1e-3 against a standard deviation of 0.086,
  and the fit's own maximum fell by less than the tolerance there. The
  bootstrap warned that the fit was flat and dropped 28 of 60 replicates.
  The check now also asks the fall to reach half of what the fit's
  curvature predicts for that step, so it keeps all 60. Along a
  separation one sense still rises, and those fits are still caught.
* The failure reason for a replicate whose likelihood is flat or still
  rising now reads `"likelihood flat or still rising past the estimate
  (not a finite maximum)"`. The old wording, "no unique finite maximum",
  was wrong for a refit that stopped short of a finite maximum, which the
  same check drops (#662). The warnings name that case too.
* A conserved phase that has vanished from a multiphase fit is now
  recorded under `control$phase_share_tol = 0`, or any value below 1e-8,
  which switches off the identifiability warning (#575). The
  `"coe_phase_vanished"` record keeps 1e-8 as its floor and raises its
  own warning when that warning is off. When the post-fit boundary check
  cannot run and `$boundary` stays `NA`, the record is now announced
  rather than lost.
