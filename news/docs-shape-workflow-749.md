- `?hzr_phase` and the SAS migration vignette now say which value to fix a
  shape parameter at: a canonical value (`nu` and `m` at -1, 0 or 1, `eta`
  at 1) while choosing the shape, and the shape's estimate once it is chosen
  and covariates are being tested. They also name the pairs with no
  decomposition: `nu = 0` needs `m < 0`, and `nu` and `m` cannot both be
  negative. The `hzr_limit_refusal` error suggests the canonical values, with
  those restrictions, when the parameter at a limit is `nu`, `m` or `eta`
  (#749).
