* `hzr_translate_sas()`: a translated job now fits only the rows complete
  over every phase-statement variable, as PROC HAZARD deletes the rest
  (`readobs.c`), whether or not the variable is in the fitted model. The
  status chunk warns with the number of rows dropped and the missing values
  by variable, to check against the listing's deletions. A missing value in
  a variable outside the fitted model (`/E`, a `SELECTION` candidate, or a
  phase the job does not build) used to stop the chunk and ask the reader to
  drop the rows, and one inside the model was dropped by `hazard()`
  without a count (#395).
