* `predict(newdata = )` no longer hides why rebuilding the design failed.
  When a term does not give one value per row of `newdata`, the error still
  names it first (#409), and now follows that with the error the build
  itself raised, unless that error is only the same row mismatch. A
  list-valued term (`invalid type (list) ...`), a factor in the formula's
  environment whose levels changed, or a `model.frame()` call failing inside
  your own term was
  replaced by the naming error, which could leave you repairing a term that
  was not the cause (#446).
