* The test that refits the walkthrough vignette's stored multivariable model
  no longer fails on machines whose p-values differ in the fourth digit. It
  compares the estimates, standard errors and z statistics with the stored
  ones, and checks each p-value against its own z.
