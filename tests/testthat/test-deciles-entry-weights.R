# Too slow for the CRAN check time budget; runs on CI and locally.
# See "Where the check's time actually goes" in AGENTS.md.
skip_on_cran()

# hzr_deciles() took each subject's expected events as its cumulative hazard
# at exit, and counted events unweighted (#491). A left-truncated subject is
# at risk only from its entry time, so its expected count is H(exit) -
# H(entry), and a weighted fit conserves weighted events, sum(w * H) =
# sum(w * d). hzr_gof() already did both; a correctly specified fit read as
# miscalibrated in hzr_deciles(). Both fixtures conserve events, so the
# decile totals must match the observed events.

.dec_avc <- local({
  data(avc, package = "TemporalHazard")
  na.omit(avc)
})

.dec_phases <- function() {
  list(
    early    = hzr_phase("cdf", t_half = 0.5, nu = 1, m = 1, fixed = "shapes"),
    constant = hzr_phase("constant")
  )
}

test_that("hzr_deciles() subtracts the entry-time cumulative hazard (#491)", {
  avc <- .dec_avc
  set.seed(2)
  late <- stats::runif(nrow(avc)) < 0.4
  entry <- ifelse(late, avc$int_dead * stats::runif(nrow(avc), 0.1, 0.9), 0)
  fit <- hazard(
    time       = avc$int_dead,
    status     = avc$dead,
    time_lower = entry,
    x          = as.matrix(avc[, c("age", "mal")]),
    dist       = "multiphase",
    phases     = .dec_phases(),
    fit        = TRUE,
    control    = list(n_starts = 1, maxit = 1000, conserve = TRUE)
  )
  expect_true(isTRUE(fit$spec$control$conserve_applied))

  nd_exit  <- data.frame(age = avc$age, mal = avc$mal, time = avc$int_dead)
  nd_entry <- data.frame(age = avc$age, mal = avc$mal, time = entry)
  h_exit  <- predict(fit, newdata = nd_exit,  type = "cumulative_hazard")
  h_entry <- predict(fit, newdata = nd_entry, type = "cumulative_hazard")
  # The entry term is not negligible, so omitting it would be caught.
  expect_gt(sum(h_entry), 10)

  dec <- hzr_deciles(fit, time = 12)
  ov <- attr(dec, "overall")
  expect_equal(ov$total_events, sum(avc$dead))
  expect_equal(ov$total_expected, sum(h_exit - h_entry), tolerance = 1e-8)
  expect_equal(ov$total_expected / ov$total_events, 1, tolerance = 1e-6)
  # The groups carry the same totals as the summary.
  expect_equal(sum(dec$expected), ov$total_expected, tolerance = 1e-10)
  expect_equal(sum(dec$events), ov$total_events)
})

test_that("hzr_deciles() weights events and expected events (#491)", {
  avc <- .dec_avc
  set.seed(1)
  w <- stats::runif(nrow(avc), 0.5, 2)
  fit <- hazard(
    survival::Surv(int_dead, dead) ~ age + mal,
    data    = avc,
    weights = w,
    dist    = "multiphase",
    phases  = .dec_phases(),
    fit     = TRUE,
    control = list(n_starts = 1, maxit = 1000, conserve = TRUE)
  )
  expect_true(isTRUE(fit$spec$control$conserve_applied))
  # The weights matter: the unweighted and weighted event counts differ.
  expect_gt(abs(sum(w * avc$dead) - sum(avc$dead)), 5)

  dec <- hzr_deciles(fit, time = 12)
  ov <- attr(dec, "overall")
  expect_equal(ov$total_events, sum(w * avc$dead), tolerance = 1e-10)
  expect_equal(ov$total_expected / ov$total_events, 1, tolerance = 1e-6)
  expect_equal(sum(dec$events), ov$total_events, tolerance = 1e-10)
  expect_equal(sum(dec$expected), ov$total_expected, tolerance = 1e-10)
  # n stays a head count.
  expect_equal(sum(dec$n), nrow(avc))
  # The weighted total is a double, and prints rounded, not at full
  # precision (#547).
  expect_type(ov$total_events, "double")
  out <- utils::capture.output(print(dec))
  expect_true(any(grepl(paste0(" ", round(ov$total_events, 3),
                               " observed events"), out, fixed = TRUE)))
  # The old print showed 7 significant digits, of the total and of each
  # group's weighted `events`; none of those strings survives rounding.
  old <- format(c(ov$total_events, dec$events), digits = 7)
  expect_true(all(nchar(sub("^[^.]*", "", old)) > 4L))
  for (v in old) expect_false(any(grepl(v, out, fixed = TRUE)), label = v)
})

.dec_weibull <- function(avc, w) {
  hazard(
    survival::Surv(int_dead, dead) ~ age + mal,
    data = avc, weights = w, dist = "weibull",
    theta = c(mu = 0.01, nu = 0.5, beta_age = 0, beta_mal = 0),
    fit = TRUE
  )
}

test_that("hzr_deciles() chi-square does not move with the weights' scale", {
  avc <- .dec_avc
  set.seed(1)
  w <- stats::runif(nrow(avc), 0.5, 2)
  d1  <- hzr_deciles(.dec_weibull(avc, w), time = 12)
  d10 <- hzr_deciles(.dec_weibull(avc, 10 * w), time = 12)
  # Known positive: the weighted counts do scale, by exactly 10.
  expect_equal(attr(d10, "overall")$total_events /
                 attr(d1, "overall")$total_events, 10, tolerance = 1e-10)
  # The test statistic, its p-value and the rates do not.
  expect_gt(attr(d1, "overall")$chi_sq, 0.5)
  expect_equal(attr(d10, "overall")$chi_sq / attr(d1, "overall")$chi_sq, 1,
               tolerance = 1e-5)
  # The two fits agree to optimizer precision, not bit for bit, which moves
  # the p-values in the fifth digit. Scale-dependence moved them by orders of
  # magnitude.
  expect_equal(d10$p_value, d1$p_value, tolerance = 1e-3)
  expect_equal(d10$observed_rate, d1$observed_rate, tolerance = 1e-8)
  expect_equal(d10$expected_rate, d1$expected_rate, tolerance = 1e-5)
})

test_that("an unweighted, untruncated hzr_deciles() is unchanged (#491)", {
  avc <- .dec_avc
  fit <- .dec_weibull(avc, NULL)
  dec <- hzr_deciles(fit, time = 12)
  ov <- attr(dec, "overall")
  # Pinned against the pre-#491 formulas, computed here independently: E is
  # the sum of H(exit), the chi-square divides by E, and rates are per head.
  nd <- avc[, c("age", "mal")]
  nd$time <- avc$int_dead
  h <- predict(fit, newdata = nd, type = "cumulative_hazard")
  expect_equal(ov$total_expected, sum(h), tolerance = 1e-10)
  expect_equal(ov$total_events, sum(avc$dead))
  expect_gt(ov$chi_sq, 0.5)
  expect_equal(dec$chi_sq, (dec$events - dec$expected)^2 / dec$expected,
               tolerance = 1e-12)
  expect_equal(dec$observed_rate, dec$events / dec$n, tolerance = 1e-12)
  expect_equal(dec$expected_rate, dec$expected / dec$n, tolerance = 1e-12)
})

test_that("an interval's lower bound is not taken as an entry time", {
  avc <- .dec_avc
  set.seed(3)
  ic <- sample(which(avc$dead == 1), 30)
  lo <- avc$int_dead
  lo[ic] <- avc$int_dead[ic] * 0.7
  st <- avc$dead
  st[ic] <- 2L
  fit <- hazard(
    time = avc$int_dead, status = st, time_lower = lo,
    time_upper = avc$int_dead,
    x = as.matrix(avc[, c("age", "mal")]), dist = "weibull",
    theta = c(0.01, 0.5, 0, 0), fit = TRUE
  )
  nd_hi <- data.frame(age = avc$age, mal = avc$mal, time = avc$int_dead)
  nd_lo <- data.frame(age = avc$age, mal = avc$mal, time = lo)
  h_hi <- predict(fit, newdata = nd_hi, type = "cumulative_hazard")
  h_lo <- predict(fit, newdata = nd_lo, type = "cumulative_hazard")
  # The lower bounds carry real cumulative hazard, so subtracting them shows.
  expect_gt(sum(h_lo[ic]), 1)

  dec <- hzr_deciles(fit, time = 12, status = avc$dead)
  expect_equal(attr(dec, "overall")$total_expected, sum(h_hi),
               tolerance = 1e-8)
})

test_that("a group whose weights sum to 0 has NA rates, not NaN", {
  avc <- .dec_avc
  w <- rep(1, nrow(avc))
  w[1:3] <- 0
  # One subject per group, so exactly the three zero-weight rows form
  # groups with no weight.
  dec <- hzr_deciles(.dec_weibull(avc, w), time = 12, groups = nrow(avc))
  expect_equal(sum(dec$n), nrow(avc))
  undefined <- is.na(dec$observed_rate)
  expect_equal(sum(undefined), 3L)
  expect_false(any(is.nan(dec$observed_rate)))
  expect_false(any(is.nan(dec$expected_rate)))
  expect_true(all(is.na(dec$expected_rate[undefined])))
})

test_that("hzr_deciles() refuses an event_time at or below entry (#656)", {
  # Such a row's correction H(entry) was dropped with no warning, so it
  # counted H(event_time) expected events where the defined count is none.
  avc <- .dec_avc
  set.seed(2)
  late <- stats::runif(nrow(avc)) < 0.4
  entry <- ifelse(late, avc$int_dead * stats::runif(nrow(avc), 0.1, 0.9), 0)
  fit <- suppressWarnings(hazard(
    time       = avc$int_dead,
    status     = avc$dead,
    time_lower = entry,
    x          = as.matrix(avc[, c("age", "mal")]),
    dist       = "weibull",
    theta      = c(0.01, 0.5, 0, 0),
    fit        = TRUE
  ))
  i <- which(late)[1]
  for (at in c(entry[i], entry[i] / 2)) {
    ev <- avc$int_dead
    ev[i] <- at
    expect_error(hzr_deciles(fit, time = 12, event_time = ev),
                 paste0("row ", i, " \\(event_time"))
  }
  # Just above entry is a defined, near-zero count, and is not refused.
  ev <- avc$int_dead
  ev[i] <- entry[i] + 1e-9
  base <- attr(hzr_deciles(fit, time = 12), "overall")$total_expected
  # The single-distribution path subtracts H(entry) from every row (#547).
  all_at <- function(t) {
    sum(predict(fit, newdata = data.frame(age = avc$age, mal = avc$mal,
                                          time = t),
                type = "cumulative_hazard"))
  }
  expect_gt(all_at(entry), 1)
  expect_equal(base, all_at(avc$int_dead) - all_at(entry), tolerance = 1e-8)
  nd <- function(t) data.frame(age = avc$age[i], mal = avc$mal[i], time = t)
  h <- function(t) predict(fit, newdata = nd(t), type = "cumulative_hazard")
  own <- h(avc$int_dead[i]) - h(entry[i])
  ov <- attr(hzr_deciles(fit, time = 12, event_time = ev), "overall")
  expect_gt(own, 1e-3)
  expect_equal(ov$total_expected, base - own, tolerance = 1e-8)
  # A row with no entry time may still have event_time 0.
  j <- which(!late)[1]
  ev <- avc$int_dead
  ev[j] <- 0
  expect_no_error(hzr_deciles(fit, time = 12, event_time = ev))
})

test_that("a later event_time does not make time_lower == time an entry", {
  # The likelihood reads a status 0/1 row as truncated only when
  # time_lower < time at the stored time. hzr_deciles() read it against the
  # caller's event_time, so a later one subtracted H(time) (#656).
  avc <- .dec_avc
  i <- 5
  lo <- rep(0, nrow(avc))
  lo[i] <- avc$int_dead[i]
  x <- as.matrix(avc[, c("age", "mal")])
  fit_lo <- suppressWarnings(hazard(
    time = avc$int_dead, status = avc$dead, time_lower = lo, x = x,
    dist = "weibull", theta = c(0.01, 0.5, 0, 0), fit = TRUE
  ))
  fit_no <- suppressWarnings(hazard(
    time = avc$int_dead, status = avc$dead, x = x,
    dist = "weibull", theta = c(0.01, 0.5, 0, 0), fit = TRUE
  ))
  # The likelihood ignores row i's time_lower, so the fits agree.
  expect_equal(fit_lo$fit$theta, fit_no$fit$theta)
  nd <- data.frame(age = avc$age[i], mal = avc$mal[i], time = avc$int_dead[i])
  # The term the old rule subtracted is not negligible.
  expect_gt(predict(fit_no, newdata = nd, type = "cumulative_hazard"), 0.1)

  ev <- avc$int_dead
  ev[i] <- 2 * ev[i]
  expect_equal(
    attr(hzr_deciles(fit_lo, time = 12, event_time = ev), "overall"),
    attr(hzr_deciles(fit_no, time = 12, event_time = ev), "overall"),
    tolerance = 1e-10
  )
})
