* `hzr_translate_sas()`: an `ICENSOR` job's call now passes `time_upper`, so the rendered fit no longer warns "'time_upper' not provided" every time (#499).
* `hzr_translate_sas()`: the missing-data guard checks only the render environment and the global environment, so `DATA=CO2` or `DATA=BOD` no longer passes through the `datasets` package (#499). A `MAXITER=0` job now gets the guard too (#556).
* `hzr_translate_sas()` finds `PROC HAZARD;` with no space before the `;` (#474).
* Under `MAXITER=0`, the warning names the value evaluated (the objective for an `ICENSOR` job, not a log-likelihood), and other warnings on the job speak of an evaluation, not a fit (#556, #542).
* The record for a `FIXGE2` alpha start moved to 2/3 now says that the fit can converge below PROC HAZARD's optimum, and how to check (#499).
