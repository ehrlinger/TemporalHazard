# Complete Clinical Analysis Walkthrough

The previous vignettes covered each piece of the analytical workflow in
isolation: how to fit a model, how to predict from it, how to validate
it. This vignette runs all of those pieces together on a single dataset,
in the order you’d actually run them in a real clinical analysis. The
point isn’t to introduce new functions; it’s to show how the pieces
chain into a disciplined sequence that turns raw covariates into a
fitted, validated, defensible hazard model.

The sequence mirrors the one in the original SAS HAZARD system, which
codified what cardiothoracic-surgery biostatisticians had been doing
informally for decades:

1.  **Nonparametric baseline**: Kaplan-Meier life table to see what the
    data is saying before any model intervenes.
2.  **Shape fitting**: start with a single-distribution Weibull, build
    up to a multiphase decomposition when the KM curve demands it.
3.  **Variable screening**: univariable association tests and
    calibration plots to decide which covariates enter the model and in
    what functional form.
4.  **Multivariable model**: covariates layered onto a hazard shape you
    already trust.
5.  **Prediction**: patient-specific risk profiles for clinical
    reporting and decision support.
6.  **Validation**: decile-of-risk calibration to verify the model is
    honest across the risk spectrum, not just on average.

This corresponds to the SAS programs `ac.*` → `hz.*` → `lg.*` → `hm.*` →
`hp.*` → `hs.*`. If you’re familiar with the SAS workflow, the section
structure should feel familiar; if not, treat this as the canonical
analytical sequence to follow on any new dataset.

We use the **valves** dataset: 1,533 patients who had a primary heart
valve replacement between 1975 and July 1979, from the example data
distributed with the SAS HAZARD program. We model death. Its hazard has
two phases you can see in the data, a steep early risk after the
operation and a steady attrition after it, and ten candidate risk
factors give the screening, selection and validation steps something to
work with.

## 1 Data preparation

Load the package and the valves data. Ten patients have no NYHA class
recorded; we set them aside, so that every fit below uses the same
patients and the comparisons between them are apples-to-apples.

``` r

library(TemporalHazard)
if (has_ggplot2) library(ggplot2)

data(valves)
vlv <- valves[!is.na(valves$nyha), ]
str(vlv)
#> 'data.frame':    1523 obs. of  19 variables:
#>  $ age_cop : num  49.2 63.4 48 42.2 74.9 ...
#>  $ nyha    : int  3 2 3 3 3 3 1 4 3 3 ...
#>  $ mitral  : int  0 0 0 0 0 0 0 0 0 0 ...
#>  $ double_ : int  0 0 0 0 0 0 0 0 0 0 ...
#>  $ ao_pinc : int  0 0 1 1 1 0 1 0 0 0 ...
#>  $ black   : int  0 0 0 1 0 0 0 0 0 0 ...
#>  $ i_path  : int  0 0 0 0 0 0 0 0 0 0 ...
#>  $ nve     : int  0 0 0 0 0 0 0 0 0 0 ...
#>  $ mechvalv: int  1 1 0 0 0 1 1 0 1 0 ...
#>  $ male    : int  0 0 1 0 1 0 1 0 1 1 ...
#>  $ int_dead: num  68.3 39.4 59 33.3 12.9 ...
#>  $ dead    : int  0 0 0 0 1 0 0 0 0 0 ...
#>  $ int_pve : num  68.3 39.4 59 33.3 12.9 ...
#>  $ pve     : int  0 0 0 0 0 0 0 0 0 0 ...
#>  $ bio     : int  0 0 1 1 1 0 0 1 0 1 ...
#>  $ int_rdg : num  68.3 39.4 59 33.3 12.9 ...
#>  $ reop_dg : int  0 0 0 0 0 0 0 0 0 0 ...
#>  $ int_reop: num  68.3 39.4 59 33.3 12.9 ...
#>  $ reop    : int  0 0 0 0 0 0 0 0 0 0 ...
```

That leaves 1523 patients and 335 deaths, with follow-up in months. The
candidate risk factors are age at operation (`age_cop`, in years),
augmented NYHA functional class (`nyha`, 1 to 5), and eight indicators:
mitral valve replacement only (`mitral`), double valve replacement
(`double_`), pure aortic incompetence (`ao_pinc`), Black race (`black`),
ischemic mitral pathology (`i_path`), native valve endocarditis (`nve`),
a mechanical prosthesis (`mechvalv`) and male sex (`male`). The data
also carry three other endpoints (prosthetic valve endocarditis,
reoperation, and reoperation for degeneration), each with too few events
for a risk-factor model.

``` r

candidates <- c("age_cop", "nyha", "mitral", "double_", "ao_pinc",
                "black", "i_path", "nve", "mechvalv", "male")
```

## 2 Step 1: Nonparametric baseline

Before fitting any parametric model, establish the empirical survival
curve using the Kaplan-Meier estimator. This is the benchmark against
which all parametric fits will be compared.

[`hzr_kaplan()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_kaplan.md)
wraps
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)
and adds logit-transformed exact confidence limits that respect the
`[0, 1]` boundary and are more accurate in the tails than the default
Greenwood intervals. This matches the SAS `kaplan.sas` macro output
structure.

``` r

km <- hzr_kaplan(time = vlv$int_dead, status = vlv$dead)
head(km)
#> Kaplan-Meier estimate with logit confidence limits
#> Events: 17  | Time points: 6 
#> Survival range: 0.9888 to 0.9993 
#> RMST at last event: 0.0041 
#> 
#>     time n_risk n_event n_censor survival std_err cl_lower cl_upper cumhaz
#>  0.00068   1523       1        0   0.9993  0.0007   0.9954   0.9999 0.0007
#>  0.00137   1522       4        0   0.9967  0.0015   0.9921   0.9986 0.0033
#>  0.00171   1518       1        0   0.9961  0.0016   0.9913   0.9982 0.0039
#>  0.00205   1517       3        0   0.9941  0.0020   0.9887   0.9969 0.0059
#>  0.00274   1514       4        0   0.9915  0.0024   0.9854   0.9950 0.0086
#>  0.00411   1510       4        0   0.9888  0.0027   0.9821   0.9930 0.0112
#>  hazard density   life
#>  0.9659  0.9656 0.0007
#>  3.8139  3.8064 0.0014
#>  1.9382  1.9312 0.0017
#>  5.8222  5.7935 0.0020
#>  3.8341  3.8064 0.0027
#>  1.9361  1.9171 0.0041
```

The returned data frame is the life table: one row per event time with
`n_risk`, `n_event`, `survival`, logit-transformed 95% CLs (`cl_lower` /
`cl_upper`), and a KM-based cumulative hazard (`-log(survival)`; use
[`hzr_nelson()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_nelson.md)
if you need the Nelson-Aalen estimator instead). The plot uses the
survival column for the step curve and the two confidence limits for the
band:

``` r

km_df <- data.frame(
  time     = km$time,
  survival = km$survival * 100,
  lower    = km$cl_lower * 100,
  upper    = km$cl_upper * 100
)

ggplot(km_df, aes(time, survival)) +
  geom_step(colour = "#D55E00", linewidth = 0.8) +
  geom_ribbon(aes(ymin = lower, ymax = upper),
              stat = "identity", alpha = 0.15, fill = "#D55E00") +
  labs(x = "Months after valve replacement", y = "Survival (%)") +
  coord_cartesian(ylim = c(0, 100)) +
  theme_minimal()
```

![](clinical-analysis-walkthrough_files/figure-html/fig-km-baseline-1.png)

Figure 1: Kaplan-Meier survival estimate after valve replacement

The curve drops quickly in the first months after the operation and then
settles into a nearly straight decline. That pattern suggests an early
phase whose risk dies away, plus a constant phase, with no obvious late
rising hazard.

## 3 Step 2: Shape fitting (simple to complex)

### 3.1 2a. Single-phase Weibull

The discipline here is to start with the simplest parametric model and
earn any added complexity. A single-distribution Weibull intercept-only
fit gives us a smooth two-parameter curve to compare against the KM
baseline. If the Weibull tracks the KM step function reasonably well, we
may be done; if it can’t, the gap tells us exactly where a richer model
needs to go.

``` r

fit_weib <- hazard(
  survival::Surv(int_dead, dead) ~ 1,
  data  = vlv,
  dist  = "weibull",
  theta = c(mu = 0.01, nu = 1),
  fit   = TRUE
)
summary(fit_weib)
#> hazard model summary
#>   observations: 1523 
#>   predictors:   0 
#>   dist:         weibull 
#>   engine:       native-r-m2 
#>   converged:    TRUE 
#>   gradient:     5.78e-06 per covariate SD (met: at most 6.06e-06)
#>   SAS gradient: relative 5.78e-06 (SAS/C requires <= 6.06e-06; met, nlm code 1)
#>   log-lik:      -1862.37 
#> 
#>   Not done in this run: none
#>   evaluations: fn=46, gr=9
#>   message:      continued with nlm() for 3 iterations (code 1) 
#> 
#> Coefficients:
#>        estimate    std_error    z_stat      p_value
#> mu 0.0008674798 0.0001918307  4.522111 6.122591e-06
#> nu 0.4208920719 0.0220381811 19.098313 2.607796e-81
```

The Weibull forces a monotone hazard shape. Let’s overlay it on the
Kaplan-Meier to see where it fits well and where it doesn’t.

``` r

t_grid <- seq(0.05, max(vlv$int_dead), length.out = 200)
surv_weib <- predict(fit_weib,
                     newdata = data.frame(time = t_grid),
                     type = "survival") * 100

ggplot() +
  geom_step(data = km_df, aes(time, survival),
            colour = "#D55E00", linewidth = 0.6) +
  geom_line(data = data.frame(time = t_grid, survival = surv_weib),
            aes(time, survival), colour = "#0072B2", linewidth = 0.8) +
  labs(x = "Months after valve replacement", y = "Survival (%)") +
  coord_cartesian(ylim = c(0, 100)) +
  theme_minimal()
```

![](clinical-analysis-walkthrough_files/figure-html/fig-weibull-overlay-1.png)

Figure 2: Single Weibull vs. Kaplan-Meier

The single Weibull misses the sharp early drop; it compromises between
the early and late time frames.

### 3.2 2b. Two-phase model (early CDF + constant)

The Weibull tried to capture both the early drop and the later decline
with one shape and ended up compromising. Splitting the hazard into two
phases lets each mechanism have its own parameterization: a `"cdf"`
early phase that saturates as the operative risk resolves, plus a
`"constant"` phase that carries the steady background attrition.

A multiphase fit needs starting values, and the multiphase likelihood
can have more than one optimum, so they matter.
[`hzr_cumhaz_starts()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_cumhaz_starts.md)
reads them off the cumulative hazard the way an analyst does by eye: a
straight edge laid along the later, nearly straight part of the curve
meets time zero at the early phase’s scale, its slope is the constant
rate, and the early half-life is where the curve reaches half that
scale.

``` r

starts <- hzr_cumhaz_starts(vlv$int_dead, vlv$dead)
starts
#> Starting values read off the cumulative hazard
#>   early mu    (edge intercept): 0.1161
#>   early t_half                : 1.059
#>   constant mu (edge slope)    : 0.002181
#>   Constant mu may read low: the bend adds 55% as much hazard as the edge's
#>     slope; the mean rate over the window is 0.003375, a better guide only if
#>     there is no late phase.
```

We hold the early phase’s `m` at 1 and estimate its half-life and `nu`
along with the two scales. Conservation of Events (`conserve = TRUE`)
solves one phase’s scale in closed form so that the fit predicts as many
deaths as were observed.

``` r

fit_mp <- hazard(
  survival::Surv(int_dead, dead) ~ 1,
  data   = vlv,
  dist   = "multiphase",
  phases = list(
    early    = hzr_phase("cdf", t_half = starts$starts[["t_half"]],
                         nu = 1, m = 1, fixed = "m"),
    constant = hzr_phase("constant")
  ),
  fit     = TRUE,
  control = list(conserve = TRUE)
)
summary(fit_mp)
#> Multiphase hazard model (2 phases)
#>   observations: 1523 
#>   predictors:   0 
#>   dist:         multiphase 
#>   phase 1:      early - cdf (early risk)
#>   phase 2:      constant - constant (flat rate)
#>   engine:       native-r-m2 
#>   converged:    TRUE 
#>   gradient:     2.55e-06 per covariate SD (met: at most 6.06e-06)
#>   SAS gradient: relative 2.55e-06 (SAS/C requires <= 6.06e-06; met)
#>   log-lik:      -1851.8 
#>   Limit check: none found
#> 
#> 
#>   Not done in this run: none
#>   evaluations: fn=5, gr=1
#> 
#> Coefficients (internal scale):
#> 
#>   Phase: early (cdf)
#>                estimate std_error     z_stat      p_value
#>   log_mu     -1.9254502 0.1878593 -10.249426 1.190488e-24
#>   log_t_half  0.8954297 0.6818467   1.313242 1.891015e-01
#>   nu          1.8684346 0.2259789   8.268180 1.360191e-16
#>   m           1.0000000        NA         NA           NA
#> 
#>   Phase: constant (constant)
#>           estimate std_error    z_stat p_value
#>   log_mu -5.825056  0.116434 -50.02882       0
```

Freeing `m` as well improves the fit further, at a cost of more time
than a vignette should spend. Here the two-phase model is already far
ahead of the Weibull:

``` r

c(weibull = fit_weib$fit$objective, two_phase = fit_mp$fit$objective)
#>   weibull two_phase 
#> -1862.373 -1851.799
```

``` r

surv_mp <- predict(fit_mp,
                   newdata = data.frame(time = t_grid),
                   type = "survival") * 100

ggplot() +
  geom_step(data = km_df, aes(time, survival),
            colour = "#D55E00", linewidth = 0.6) +
  geom_line(data = data.frame(time = t_grid, survival = surv_mp),
            aes(time, survival), colour = "#0072B2", linewidth = 0.8) +
  labs(x = "Months after valve replacement", y = "Survival (%)") +
  coord_cartesian(ylim = c(0, 100)) +
  theme_minimal()
```

![](clinical-analysis-walkthrough_files/figure-html/fig-multiphase-overlay-1.png)

Figure 3: Two-phase parametric model vs. Kaplan-Meier

### 3.3 2c. Decomposed hazard

The overlay plot shows the *total* fit tracks KM well, but it doesn’t
show whether each phase is doing the job we asked of it. Decomposing the
cumulative hazard into per-phase contributions is the diagnostic that
answers that question: the early phase should account for most of the
steep early drop, the constant phase should carry the rest, and neither
phase should be doing implausible work in the wrong time window.

``` r

decomp <- predict(fit_mp,
                  newdata = data.frame(time = t_grid),
                  type = "cumulative_hazard",
                  decompose = TRUE)

decomp_df <- data.frame(
  time  = t_grid,
  total = decomp[, "total"],
  early = decomp[, "early"],
  const = decomp[, "constant"]
)

ggplot(decomp_df, aes(x = time)) +
  geom_line(aes(y = total), linewidth = 0.9, colour = "black") +
  geom_line(aes(y = early), linewidth = 0.7, colour = "#E69F00",
            linetype = "dashed") +
  geom_line(aes(y = const), linewidth = 0.7, colour = "#56B4E9",
            linetype = "dashed") +
  labs(x = "Months after valve replacement", y = "Cumulative hazard") +
  theme_minimal()
```

![](clinical-analysis-walkthrough_files/figure-html/fig-decomposed-1.png)

Figure 4: Phase decomposition of cumulative hazard

The early phase contributes most of its risk in the first few months,
then levels off. The constant phase accumulates linearly over time.

## 4 Step 3: Variable screening

Before entering covariates into the hazard model, screen them for
association with the outcome. This step corresponds to the `lg.*`
programs in the SAS workflow.

### 4.1 3a. Univariable logistic screening

The cheapest screening tool we have is a univariable logistic regression
of the event indicator on each covariate. It throws away the
time-to-event structure but it answers a binary question quickly: does
this covariate have *any* association with mortality at all? Covariates
whose univariable p-value is huge can be deprioritized, but not
discarded outright, because adjusting for other covariates can reveal an
association the univariable test misses. Covariates with small
univariable p-values deserve closer functional-form inspection before
they enter the formula.

``` r

screen_results <- data.frame(
  variable = candidates,
  coef     = numeric(length(candidates)),
  p_value  = numeric(length(candidates))
)

for (i in seq_along(candidates)) {
  v <- candidates[i]
  fml <- as.formula(paste("dead ~", v))
  lg <- glm(fml, data = vlv, family = binomial)
  s <- summary(lg)$coefficients
  if (nrow(s) >= 2) {
    screen_results$coef[i] <- s[2, 1]
    screen_results$p_value[i] <- s[2, 4]
  }
}

screen_results <- screen_results[order(screen_results$p_value), ]
screen_results$significant <- ifelse(screen_results$p_value < 0.05,
                                      "*", "")
screen_results
#>    variable       coef      p_value significant
#> 2      nyha 0.77741620 3.998138e-16           *
#> 7    i_path 1.65439910 1.512590e-06           *
#> 6     black 0.67131071 1.077723e-04           *
#> 1   age_cop 0.01742593 2.657841e-04           *
#> 8       nve 0.78866681 2.474447e-03           *
#> 5   ao_pinc 0.35520327 1.072737e-02           *
#> 3    mitral 0.29481197 2.364754e-02           *
#> 4   double_ 0.21806791 2.029704e-01            
#> 9  mechvalv 0.15573150 2.626849e-01            
#> 10     male 0.01650271 8.969756e-01
```

### 4.2 3b. Functional form assessment

For continuous covariates, examine whether the relationship with outcome
is monotone on the logit scale.
[`hzr_calibrate()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_calibrate.md)
implements the SAS `logit.sas` / `logitgr.sas` macros: bin the
continuous covariate into quantile groups, compute the observed event
rate per bin, and transform it to the logit scale.

``` r

cal_age <- hzr_calibrate(x = vlv$age_cop, event = vlv$dead,
                          groups = 10, link = "logit")
cal_age
#> Variable calibration (logit link, 10 groups)
#> 
#>  group   n events   mean    min    max  prob link_value
#>      1 152     26 26.383  8.233 35.311 0.171     -1.578
#>      2 152     22 40.266 35.382 43.656 0.145     -1.776
#>      3 152     28 46.686 43.670 49.159 0.184     -1.488
#>      4 153     27 51.261 49.165 53.376 0.176     -1.540
#>      5 152     33 54.925 53.378 56.727 0.217     -1.283
#>      6 152     39 58.693 56.768 60.294 0.257     -1.064
#>      7 153     38 61.747 60.297 63.237 0.248     -1.107
#>      8 152     42 64.909 63.287 66.917 0.276     -0.963
#>      9 152     38 68.739 66.917 70.665 0.250     -1.099
#>     10 153     42 74.286 70.693 84.692 0.275     -0.972
```

Plot the logit-transformed event rate against the bin centre (`mean`
column). A straight line means the covariate can enter the model
untransformed; monotone-but-curved shapes suggest a log or square-root
transform; U-shapes call for a quadratic term.

``` r

ggplot(cal_age, aes(mean, link_value)) +
  geom_point(size = 3, colour = "#0072B2") +
  geom_line(colour = "#0072B2", alpha = 0.4) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "#D55E00", linetype = "dashed") +
  labs(x = "Age at operation (years, decile midpoint)",
       y = "logit(P(death))") +
  theme_minimal()
```

![](clinical-analysis-walkthrough_files/figure-html/fig-calibrate-age-1.png)

Figure 5: Decile calibration: age vs. logit(P(death))

The blue points are the observed decile logits; the dashed orange line
is a linear reference. Deviations from linearity flag where a transform
is warranted.

## 5 Step 4: Multivariable model

We build the risk-factor model in two stages, as the SAS HAZARD workflow
does. First the shape is held where Step 2 put it and the covariates are
selected against it. Then the selected model is refitted with the shape
free again, so that shape and covariate effects are estimated together.

### 5.1 4a. Stepwise selection

[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
runs forward, backward, or two-way selection against an existing
`hazard` fit, scoring candidates with the score statistic, Wald p-values
or delta-AIC. For a multiphase model the scope is a named list of
one-sided formulas keyed by phase, and stepping operates per
`(variable, phase)` pair, so a covariate can enter one phase and not
another. We offer all ten candidates to both phases.

The default criterion, `"score"`, reproduces SAS’s `SELECTION` Q
statistic: each candidate is tested at the current estimates without a
refit, and only an accepted step is refitted. We set both the entry and
the stay thresholds to 0.05, stricter than the PROC HAZARD defaults that
[`hzr_stepwise()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_stepwise.md)
uses unless told otherwise.

``` r

held <- list(
  early    = hzr_phase("cdf",
                       t_half = exp(coef(fit_mp)[["early.log_t_half"]]),
                       nu = coef(fit_mp)[["early.nu"]], m = 1,
                       fixed = "shapes"),
  constant = hzr_phase("constant")
)
base_mp <- hazard(
  survival::Surv(int_dead, dead) ~ 1,
  data   = vlv,
  dist   = "multiphase",
  phases = held,
  fit    = TRUE
)

scope <- reformulate(candidates)
fit_step <- hzr_stepwise(
  base_mp,
  scope     = list(early = scope, constant = scope),
  data      = vlv,
  direction = "both",
  criterion = "score",
  slentry   = 0.05,
  slstay    = 0.05,
  trace     = FALSE,
  control   = list(n_starts = 1)
)
```

``` r

fit_step
#> Stepwise selection (direction = both, criterion = score, slentry = 0.05, slstay = 0.05)
#> 
#> Step 1: ENTER  i_path  into  early   (p = 0.000)
#> Step 2: ENTER  nyha  into  early   (p = 0.000)
#> Step 3: ENTER  black  into  constant   (p = 0.000)
#> Step 4: ENTER  double_  into  early   (p = 0.002)
#> Step 5: ENTER  mitral  into  early   (p = 0.002)
#> Step 6: ENTER  age_cop  into  early   (p = 0.002)
#> Step 7: ENTER  i_path  into  constant   (p = 0.005)
#> Step 8: DROP   i_path  from  early   (p = 0.180)
#> Step 9: ENTER  ao_pinc  into  early   (p = 0.011)
#> Step 10: ENTER  age_cop  into  constant   (p = 0.038)
#> (no further action after 10 steps)
#> 
#> Final model: 8 covariates, logLik = -1775.38, AIC = 3570.76
```

The `$steps` table records every accepted action with its p-value:

``` r

fit_step$steps[, c("step_num", "action", "variable", "phase",
                   "p_value")]
#>    step_num action variable    phase      p_value
#> 1         1  enter   i_path    early 8.742781e-45
#> 2         2  enter     nyha    early 1.014299e-20
#> 3         3  enter    black constant 6.190650e-07
#> 4         4  enter  double_    early 2.212047e-03
#> 5         5  enter   mitral    early 2.018676e-03
#> 6         6  enter  age_cop    early 1.604233e-03
#> 7         7  enter   i_path constant 5.355664e-03
#> 8         8   drop   i_path    early 1.803265e-01
#> 9         9  enter  ao_pinc    early 1.063226e-02
#> 10       10  enter  age_cop constant 3.816021e-02
```

A covariate can enter one phase and not the other, and the two phases
need not select the same risk factors. The selected terms are in the
final fit’s phase formulas:

``` r

lapply(fit_step$fit$phases, `[[`, "formula")
#> $early
#> ~nyha + double_ + mitral + age_cop + ao_pinc
#> <environment: 0x56047ca699f8>
#> 
#> $constant
#> ~black + i_path + age_cop
#> <environment: 0x56047c9f4510>
```

### 5.2 4b. Refit with the shape free

Now release the early phase’s half-life and `nu` and refit the selected
model, starting from the stepwise estimates. This is the working model
you’d report from this analysis.

``` r

sel <- fit_step$fit$phases
fit_mv <- hazard(
  survival::Surv(int_dead, dead) ~ 1,
  data   = vlv,
  dist   = "multiphase",
  phases = list(
    early    = hzr_phase("cdf", t_half = sel$early$t_half,
                         nu = sel$early$nu, m = 1, fixed = "m",
                         formula = sel$early$formula),
    constant = hzr_phase("constant", formula = sel$constant$formula)
  ),
  theta = coef(fit_step),
  fit   = TRUE
)
```

``` r

summary(fit_mv)
#> Multiphase hazard model (2 phases)
#>   observations: 1523 
#>   predictors:   0 
#>   dist:         multiphase 
#>   phase 1:      early - cdf (early risk)
#>   phase 2:      constant - constant (flat rate)
#>   engine:       native-r-m2 
#>   converged:    TRUE 
#>   gradient:     2.84e-07 per covariate SD (met: at most 6.06e-06)
#>   SAS gradient: relative 1.86e-06 (SAS/C requires <= 6.06e-06; met, nlm code 1)
#>   log-lik:      -1775.19 
#>   Limit check: none found
#> 
#> 
#>   Not done in this run: none
#>   evaluations: fn=130, gr=35
#>   message:      continued with nlm() for 163 iterations (code 1) 
#> 
#> Coefficients (internal scale):
#> 
#>   Phase: early (cdf)
#>                estimate   std_error     z_stat      p_value
#>   log_mu     -7.4348622 0.734339614 -10.124556 4.299273e-24
#>   log_t_half  1.3388223 0.794930280   1.684201 9.214286e-02
#>   nu          1.9646826 0.239977231   8.186954 2.679198e-16
#>   m           1.0000000          NA         NA           NA
#>   nyha        1.0581078 0.141790479   7.462475 8.491243e-14
#>   double_     1.0301312 0.249858102   4.122865 3.741892e-05
#>   mitral      1.0868260 0.252511197   4.304071 1.676881e-05
#>   age_cop     0.0253657 0.007988217   3.175389 1.496356e-03
#>   ao_pinc     0.6468266 0.252409644   2.562606 1.038898e-02
#> 
#>   Phase: constant (constant)
#>              estimate   std_error     z_stat      p_value
#>   log_mu  -6.71582732 0.404077944 -16.620128 4.982580e-62
#>   black    0.92865326 0.219286470   4.234886 2.286674e-05
#>   i_path   1.47234898 0.386624356   3.808216 1.399731e-04
#>   age_cop  0.01318252 0.006957057   1.894841 5.811352e-02
```

The coefficient table shows phase-specific covariate effects. A positive
coefficient means higher hazard (worse prognosis). Covariates scale the
phase-specific hazard multiplicatively via exp(x \* beta).

Freeing the shape can only raise the log-likelihood. AIC counts only the
estimated parameters, so the parameters each model holds fixed, which
`fit$fit$fixed_mask` flags, are left out:

``` r

n_free <- function(fit) sum(!fit$fit$fixed_mask)
aic <- function(fit) 2 * n_free(fit) - 2 * fit$fit$objective
c(logLik_held = fit_step$fit$objective, logLik_free = fit_mv$fit$objective,
  aic_held = aic(fit_step), aic_free = aic(fit_mv))
#> logLik_held logLik_free    aic_held    aic_free 
#>   -1775.380   -1775.189    3570.759    3574.378
```

## 6 Step 5: Prediction

### 6.1 5a. Baseline survival curve

Generate the survival curve for a reference patient: the median age, the
median NYHA class, and the more common value of each indicator.

`predict(..., se.fit = TRUE)` adds a delta-method standard error and 95%
confidence band around every prediction (log(-log) scale for survival so
the band is guaranteed to lie in `[0, 1]`). This is the parametric
analogue of the KM confidence limits from Step 1, a patient-specific
uncertainty estimate the nonparametric curve cannot provide.

``` r

typical_value <- function(x) {
  if (length(unique(x)) > 2) return(stats::median(x))
  as.numeric(names(which.max(table(x))))
}
typical <- as.data.frame(lapply(vlv[candidates], typical_value))

ref_patient <- typical[rep(1, length(t_grid)), ]
ref_patient$time <- t_grid

surv_ref <- predict(fit_mv, newdata = ref_patient,
                    type = "survival", se.fit = TRUE)

ref_df <- data.frame(
  time     = t_grid,
  survival = surv_ref$fit * 100,
  lower    = surv_ref$lower * 100,
  upper    = surv_ref$upper * 100
)

ggplot() +
  geom_step(data = km_df, aes(time, survival),
            colour = "#D55E00", linewidth = 0.6, alpha = 0.7) +
  geom_ribbon(data = ref_df, aes(time, ymin = lower, ymax = upper),
              fill = "#0072B2", alpha = 0.15) +
  geom_line(data = ref_df, aes(time, survival),
            colour = "#0072B2", linewidth = 0.8) +
  labs(x = "Months after valve replacement", y = "Survival (%)") +
  coord_cartesian(ylim = c(0, 100)) +
  theme_minimal()
```

![](clinical-analysis-walkthrough_files/figure-html/fig-prediction-1.png)

Figure 6: Reference patient survival with 95% delta-method CI and KM
overlay

### 6.2 5b. Sensitivity analysis (risk factor comparison)

Coefficient tables tell you about effect *direction and magnitude* on
the log-hazard scale. They don’t directly tell a clinician what to
expect at the bedside. Sensitivity analysis closes that gap by scoring
two clinically meaningful profiles through the fitted model and plotting
the resulting survival curves with delta-method confidence bands. Here
the two patients are the reference patient with the age and NYHA class
moved to the favorable and the unfavorable end. The vertical and
horizontal gaps between the two curves are the model’s clinical-impact
statement, in the units (survival probability and time) that the
audience actually recognizes.

``` r

low_risk <- ref_patient
low_risk$age_cop <- quantile(vlv$age_cop, 0.25)
low_risk$nyha    <- 2

high_risk <- ref_patient
high_risk$age_cop <- quantile(vlv$age_cop, 0.90)
high_risk$nyha    <- 4

surv_lo <- predict(fit_mv, newdata = low_risk,
                   type = "survival", se.fit = TRUE)
surv_hi <- predict(fit_mv, newdata = high_risk,
                   type = "survival", se.fit = TRUE)

sens_df <- data.frame(
  time     = rep(t_grid, 2),
  survival = c(surv_lo$fit, surv_hi$fit) * 100,
  lower    = c(surv_lo$lower, surv_hi$lower) * 100,
  upper    = c(surv_lo$upper, surv_hi$upper) * 100,
  profile  = rep(c("Low risk", "High risk"), each = length(t_grid))
)

ggplot(sens_df, aes(time, survival, colour = profile, fill = profile)) +
  geom_ribbon(aes(ymin = lower, ymax = upper),
              alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = c("Low risk" = "#0072B2",
                                  "High risk" = "#D55E00")) +
  scale_fill_manual(values = c("Low risk" = "#0072B2",
                                "High risk" = "#D55E00")) +
  labs(x = "Months after valve replacement", y = "Survival (%)",
       colour = NULL, fill = NULL) +
  coord_cartesian(ylim = c(0, 100)) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![](clinical-analysis-walkthrough_files/figure-html/fig-sensitivity-1.png)

Figure 7: Survival by risk profile: low-risk (blue) vs. high-risk
(orange)

Non-overlapping confidence bands between the two profiles indicate the
risk-factor combination is well-identified; overlap around the bands’
centre-of-mass flags where the model can’t distinguish the profiles with
the available sample size.

## 7 Step 6: Validation (decile-of-risk calibration)

Partition patients into deciles by predicted risk and compare observed
vs. expected event rates. Good calibration means the two track each
other. This implements the workflow of the SAS `deciles.hazard.sas`
macro. We compare them at five years.

``` r

cal <- hzr_deciles(fit_mv, time = 60)
print(cal)
#> Decile-of-risk calibration (risk grouped at time = 60 )
#> 1523 subjects, all included.
#> 10 groups, 335 observed events, 335 expected
#> 
#>  group   n events expected observed_rate expected_rate chi_sq p_value
#>      1 153     17     15.3         0.111         0.100 0.1800   0.672
#>      2 152     20     19.5         0.132         0.128 0.0153   0.902
#>      3 152     20     22.4         0.132         0.148 0.2640   0.608
#>      4 153     21     26.0         0.137         0.170 0.9450   0.331
#>      5 152     23     27.8         0.151         0.183 0.8430   0.358
#>      6 152     34     28.9         0.224         0.190 0.8960   0.344
#>      7 153     31     34.5         0.203         0.226 0.3560   0.551
#>      8 152     37     37.6         0.243         0.248 0.0104   0.919
#>      9 152     51     47.2         0.336         0.310 0.3090   0.578
#>     10 152     81     75.8         0.533         0.498 0.3630   0.547
#>  mean_survival mean_cumhaz
#>          0.873       0.100
#>          0.840       0.128
#>          0.821       0.148
#>          0.803       0.170
#>          0.785       0.183
#>          0.766       0.190
#>          0.737       0.226
#>          0.697       0.248
#>          0.630       0.310
#>          0.428       0.498
#> 
#> Overall: chi-sq = 4.18 on 9 df, p = 0.899
```

``` r

ggplot(cal, aes(x = group)) +
  geom_col(aes(y = observed_rate), fill = "#56B4E9", alpha = 0.7) +
  geom_point(aes(y = expected_rate), colour = "#D55E00", size = 3) +
  geom_line(aes(y = expected_rate), colour = "#D55E00", linewidth = 0.5) +
  scale_x_continuous(breaks = seq_len(nrow(cal))) +
  labs(x = "Risk decile (1 = lowest)", y = "Event rate",
       caption = paste("Overall chi-sq =",
                        round(attr(cal, "overall")$chi_sq, 2),
                        ", p =",
                        format.pval(attr(cal, "overall")$p_value,
                                     digits = 3))) +
  theme_minimal()
```

![](clinical-analysis-walkthrough_files/figure-html/fig-decile-plot-1.png)

Figure 8: Decile calibration: observed (bars) vs. expected (points)
event rates

A non-significant overall chi-square statistic (p \> 0.05) means the
test found no evidence of poor calibration. It does not prove the model
is calibrated: with ten groups and few events in each, the test has
little power. Read the plot as well. Calibration is adequate when the
observed and expected rates track each other across the deciles.

### 7.1 Conservation of events check

The conservation-of-events principle says a model fit by maximum
likelihood predicts as many events as were observed: add up every
patient’s cumulative hazard at the end of their follow-up and you get
the event count back.
[`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
is the R version of the SAS `hazplot` display, a running tally of
observed and expected events over time. Each patient’s expected count is
their own cumulative hazard, from their own covariates, at the time they
leave follow-up.

``` r

gof <- hzr_gof(fit_mv)
print(gof)
#> Goodness-of-fit: observed vs. expected events
#> Distribution: multiphase  | n = 1523 
#> 
#> Total observed events: 335 
#> Total expected events: 335 
#> Final residual (E - O): 0 
#> Conservation ratio (E/O): 1 
#> 
#> Use plot columns: time, km_surv, par_surv, cum_observed, cum_expected, residual
```

`fit_mv` is a multiphase fit with Conservation of Events applied (the
default), which holds the expected total to the observed count. A
Weibull fit gets there at its maximum, to within the optimizer’s
tolerance.

``` r

ggplot(gof, aes(x = time)) +
  geom_step(aes(y = km_surv * 100), colour = "#D55E00", linewidth = 0.6) +
  geom_line(aes(y = par_surv * 100), colour = "#0072B2", linewidth = 0.8) +
  labs(x = "Months after valve replacement", y = "Survival (%)") +
  coord_cartesian(ylim = c(0, 100)) +
  theme_minimal()
```

![](clinical-analysis-walkthrough_files/figure-html/fig-gof-survival-1.png)

Figure 9: Parametric survival at the covariate means (blue)
vs. Kaplan-Meier (orange)

This plot is the one place the mean patient appears. It sets the
survival curve for a patient with average covariates against the
Kaplan-Meier estimate for the whole cohort. The two need not agree,
because the mean patient’s cumulative hazard is not the average of the
patients’ cumulative hazards. That is why
[`hzr_gof()`](https://ehrlinger.github.io/TemporalHazard/reference/hzr_gof.md)
builds its expected count patient by patient rather than from this
curve.

The `cum_expected` column adds a patient’s expected count only when they
leave follow-up, so it leaves out everyone still at risk and trails
`cum_observed` until the last patient leaves, however good the fit. To
compare the two over time, count the deaths the model expects by each
time from every patient: each one’s own cumulative hazard at the earlier
of that time and their follow-up time.

``` r

nd <- vlv[candidates]
expected_by_time <- vapply(gof$time, function(t) {
  nd$time <- pmin(t, vlv$int_dead)
  sum(predict(fit_mv, newdata = nd, type = "cumulative_hazard"))
}, numeric(1))
gof$expected_by_time <- expected_by_time
max(abs(gof$expected_by_time - gof$cum_observed))
#> [1] 20.29385
```

``` r

ggplot(gof, aes(x = time)) +
  geom_step(aes(y = cum_observed), colour = "#D55E00", linewidth = 0.8) +
  geom_line(aes(y = expected_by_time), colour = "#0072B2",
            linewidth = 0.8, linetype = "dashed") +
  labs(x = "Months after valve replacement", y = "Cumulative deaths") +
  theme_minimal()
```

![](clinical-analysis-walkthrough_files/figure-html/fig-gof-events-1.png)

Figure 10: Cumulative observed deaths (orange) vs. deaths expected by
each time (blue)

The two curves meet at the end, by conservation of events. Before that,
the gap between them is the model’s error in the number of deaths by
each time, which is a check on the shape of the hazard over follow-up,
not only on its total. The decile table above is the check on the risk
factors.

## 8 Why not Cox regression?

For this kind of analysis the temporal parametric approach buys you
several things that Cox proportional hazards does not:

| Feature | Cox (`coxph`) | TemporalHazard |
|:---|:--:|:--:|
| Proportional hazards required | Yes | No |
| Baseline hazard specified | No | Yes (parametric) |
| Multiple hazard phases | No | Yes (additive) |
| Patient-specific survival curve | Step function (Breslow baseline) | Smooth, parametric |
| Smooth extrapolation beyond data | No | Yes |
| Conservation of events | Yes (martingale residuals sum to 0) | Yes (per-subject cumulative hazards sum to the event count) |
| Interval censoring | Not standard | Supported |

Many clinical outcomes show **non-proportional hazards**: the risk
factors that dominate early mortality (e.g., surgical complexity) differ
from those driving late attrition (e.g., age, comorbidity). The
multiphase model captures this through phase-specific covariate effects.

## 9 Summary

The complete analytical workflow follows a disciplined sequence:

1.  **Kaplan-Meier baseline**: establish the empirical survival pattern
2.  **Shape fitting**: match the temporal shape, simple to complex
3.  **Variable screening**: logistic screening, decile-logit functional
    form
4.  **Multivariable model**: select covariates with the shape held, then
    refit with it free
5.  **Prediction**: reference curves, sensitivity analysis
6.  **Validation**: decile calibration, conservation-of-events check

This sequence ensures that the temporal shape is established before
covariates are introduced, and that the final model is validated against
the observed data. See
[`vignette("getting-started")`](https://ehrlinger.github.io/TemporalHazard/articles/getting-started.md)
for the minimal API workflow and
[`vignette("mf-mathematical-foundations")`](https://ehrlinger.github.io/TemporalHazard/articles/mf-mathematical-foundations.md)
for the mathematical details.
