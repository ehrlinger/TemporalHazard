* `hzr_translate_sas()` keeps a macro call with commas inside its parentheses,
  such as `%F(A,B)`, as one phase item instead of splitting it into fragments
  (#560, #552), and an empty `()` after a statement's empty item no longer adds
  a second row for it (#480).
* A stray `=` in a `PROC HAZARD` or `PROC HAZPRED` statement no longer swallows
  a bare flag that follows it, such as `CONSERVE` (#474).
* `?hzr_translate_sas` notes that `MAXITER` is carried as `maxit`, but SAS
  counts Newton iterations and `maxit` counts the optimizer's (#542).
