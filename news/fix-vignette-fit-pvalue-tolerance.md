* The test that refits the multivariable model in the clinical analysis
  walkthrough now compares p-values on the z scale. On some platforms rounding
  moved the far-tail p-values by more than the test's tolerance while the
  estimates, standard errors and z statistics agreed (#849).
