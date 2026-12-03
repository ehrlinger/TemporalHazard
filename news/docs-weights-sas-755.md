* `?hazard` no longer says that `weights` implements the SAS `WEIGHT`
  statement. `weights` is a case weight and multiplies every row, censored
  rows included; `WEIGHT` multiplies event and interval-censored rows only,
  so a right-censored row counts 1 whatever its `WEIGHT`. The SAS equivalent
  is `weights = ifelse(status == 0, 1, WT)`, times the event count where
  `EVENT` counts events, which is what `hzr_translate_sas()` already writes.
  Passing the `WEIGHT` variable straight through fits a different model.
  The fractional-weight SAS parity test now uses the SAS form too (#755).
