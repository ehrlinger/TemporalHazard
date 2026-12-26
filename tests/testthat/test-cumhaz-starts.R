# hzr_cumhaz_starts(): starting values read off the cumulative hazard.
skip_on_cran()

# A printout as one string, its lines joined, so a phrase can be found
# wherever the wrap falls.
printed_text <- function(r) {
  paste(trimws(utils::capture.output(print(r))), collapse = " ")
}

# Event times drawn from a cumulative hazard big_h(t) by inverting it at an
# Exp(1) draw, censored at t_max.
sim_cumhaz <- function(n, big_h, t_max = 120, seed = 1) {
  set.seed(seed)
  e <- stats::rexp(n)
  time <- vapply(e, function(ei) {
    if (big_h(t_max) <= ei) return(t_max)
    stats::uniroot(function(t) big_h(t) - ei, c(1e-8, t_max))$root
  }, numeric(1))
  list(time = time, status = as.numeric(time < t_max))
}
early_g <- function(t) hzr_decompos(t, 0.5, 1, 1)$G
h_early_const <- function(t) 0.15 * early_g(t) + 0.004 * t
h_const <- function(t) 0.01 * t
h_early_late <- function(t) 0.15 * early_g(t) + 0.004 * t + (t / 150)^3

# Read 10 seeds of one shape, so a flag is judged on its hit rate and not on
# one draw that happens to land.
read_seeds <- function(big_h, n = 500, seeds = 1:10) {
  lapply(seeds, function(s) {
    d <- sim_cumhaz(n, big_h, seed = s)
    hzr_cumhaz_starts(d$time, d$status)
  })
}
flag_rate <- function(reads, flag) mean(vapply(reads, `[[`, logical(1), flag))

test_that("an early + constant curve is read back near its true scales", {
  reads <- read_seeds(h_early_const)
  expect_equal(flag_rate(reads, "no_early"), 0)
  expect_equal(flag_rate(reads, "late_rising"), 0)
  med <- function(nm) {
    stats::median(vapply(reads, function(r) r$starts[[nm]], numeric(1)))
  }
  expect_equal(med("mu_early"), 0.15, tolerance = 0.15)
  expect_equal(med("mu_constant"), 0.004, tolerance = 0.2)
  expect_equal(med("t_half"), 0.5, tolerance = 0.3)
  # The readings vary from draw to draw: the estimate is not a constant.
  expect_gt(stats::sd(vapply(reads, function(r) r$starts[["mu_early"]],
                             numeric(1))), 0)
})

test_that("a constant hazard alone reads as no early phase", {
  reads <- read_seeds(h_const)
  expect_equal(flag_rate(reads, "no_early"), 1)
  expect_lte(flag_rate(reads, "late_rising"), 0.1)
  st <- reads[[1L]]
  expect_true(is.na(st$starts[["mu_early"]]))
  expect_null(st$phases)
  expect_null(st$theta)
  expect_match(st$reason, "no early phase")
  expect_equal(st$starts[["mu_constant"]], 0.01, tolerance = 0.2)
})

test_that("a late rise is flagged and the early phase is still read", {
  reads <- read_seeds(h_early_late)
  expect_equal(flag_rate(reads, "late_rising"), 1)
  expect_equal(flag_rate(reads, "no_early"), 0)
  expect_equal(stats::median(vapply(reads, function(r) r$starts[["mu_early"]],
                                    numeric(1))), 0.15, tolerance = 0.3)
})

test_that("a purely rising hazard reads as a late rise, not an early phase", {
  # The Nelson curve of these 100 events is exactly H(t) = (t / 10)^3. Before
  # fits without the S-curve were candidates, it read an early phase of 1.5.
  tt <- 10 * cumsum(1 / (100:1))^(1 / 3)
  for (ts in c(0.1, 0)) {
    st <- hzr_cumhaz_starts(tt, rep(1, 100), tail_share = ts)
    expect_true(st$no_early)
    expect_true(st$late_rising)
    expect_gt(st$bend, 0)
  }
})

test_that("a zero early scale is no early phase, even with early_min_share = 0", {
  # The same curve: the best fit carries no S-curve, and a threshold of zero
  # must not turn mu_early = 0 into an early phase.
  tt <- 10 * cumsum(1 / (100:1))^(1 / 3)
  st <- hzr_cumhaz_starts(tt, rep(1, 100), early_min_share = 0)
  expect_true(st$no_early)
  expect_true(is.na(st$starts[["mu_early"]]))
  expect_null(st$phases)
})

test_that("rounding noise in the early scale is no early phase", {
  # An exactly linear Nelson curve, H(t) = 0.1 * t: the S-curve's best scale
  # is about 1e-16, which must read as zero at a zero threshold.
  tt <- 10 * cumsum(1 / (100:1))
  st <- hzr_cumhaz_starts(tt, rep(1, 100), tail_share = 0,
                          early_min_share = 0)
  expect_true(st$no_early)
  expect_null(st$phases)
  expect_equal(st$starts[["mu_constant"]], 0.1, tolerance = 1e-6)
})

test_that("avc reads near the notes' AV canal values and fits from them", {
  data(avc, package = "TemporalHazard", envir = environment())
  st <- hzr_cumhaz_starts(avc$int_dead, avc$dead)
  # The notes read MUE ~ 0.22 and a slope ~ 0.0007/month by eye off a 1994
  # printout of the AV canal curve; this is the same cohort, so the reading
  # should land near, not on, those values.
  expect_equal(st$starts[["mu_early"]], 0.22, tolerance = 0.15)
  expect_equal(st$starts[["mu_constant"]], 0.0007, tolerance = 0.5)
  expect_true(is.na(st$reason))
  expect_named(st$theta, c("early.log_mu", "early.log_t_half", "early.nu",
                           "early.m", "constant.log_mu"))
  expect_equal(st$theta[["early.log_t_half"]], log(st$starts[["t_half"]]))
  expect_equal(st$phases$early$t_half, st$starts[["t_half"]])
  expect_output(print(st), "edge intercept")

  fit <- hazard(survival::Surv(int_dead, dead) ~ 1, data = avc,
                dist = "multiphase", phases = st$phases, theta = st$theta,
                fit = TRUE)
  expect_true(fit$fit$converged)
  # The optimum a neutral start (t_half = 0.5) also reaches, there with ten
  # Hessian warnings on the way.
  expect_equal(fit$fit$objective, -210.4734, tolerance = 1e-6)

  # A Surv object reads the same as the two vectors.
  st_surv <- hzr_cumhaz_starts(survival::Surv(avc$int_dead, avc$dead))
  expect_equal(st_surv$starts, st$starts)
})

test_that("a bend that pulls the constant rate low is flagged (#845)", {
  # valves with NYHA recorded: the edge's slope reads 0.00218 per month,
  # below every early-plus-constant fit (0.00257 to 0.00357 across the four
  # early shapes in #845), and late_rising stays FALSE. The reading must say
  # so, and its mean rate must land inside the fits' range.
  data(valves, package = "TemporalHazard", envir = environment())
  v <- valves[!is.na(valves$nyha), ]
  st <- hzr_cumhaz_starts(v$int_dead, v$dead)
  expect_false(st$late_rising)
  expect_lt(st$starts[["mu_constant"]], 0.00257)
  expect_true(st$constant_low)
  expect_gte(st$bend_share, 0.25)
  expect_gte(st$mu_constant_mean, 0.00257)
  expect_lte(st$mu_constant_mean, 0.00357)
  expect_output(print(st), "Constant mu may read low")
})

test_that("constant_low stays quiet without a bend and tracks the truth with one", {
  data(avc, package = "TemporalHazard", envir = environment())
  st <- hzr_cumhaz_starts(avc$int_dead, avc$dead)
  expect_false(st$constant_low)
  expect_equal(st$mu_constant_mean, st$starts[["mu_constant"]])

  # Early + constant with no late phase, at n = 2000: the flag is rare, and
  # where the bend is non-zero the mean rate is no further from the true
  # 0.004 than the edge's slope.
  reads <- read_seeds(h_early_const, n = 2000)
  expect_lte(flag_rate(reads, "constant_low"), 0.1)
  err_edge <- vapply(reads, function(r) abs(r$starts[["mu_constant"]] - 0.004),
                     numeric(1))
  err_mean <- vapply(reads, function(r) abs(r$mu_constant_mean - 0.004),
                     numeric(1))
  expect_lte(mean(err_mean), mean(err_edge))
})

test_that("with a late rise the mean rate is not offered as the constant rate", {
  # The mean rate carries the late phase's hazard and reads high, so when
  # late_rising is set print() must not offer it (review of #858).
  reads <- read_seeds(h_early_late)
  flagged <- Filter(function(r) isTRUE(r$constant_low), reads)
  expect_gt(length(flagged), 0)
  for (r in flagged) {
    expect_true(r$late_rising)
    expect_gt(r$mu_constant_mean, 0.004)
    out <- printed_text(r)
    expect_true(grepl("add a late phase instead", out, fixed = TRUE))
    expect_false(grepl("the mean rate over the window is", out,
                       fixed = TRUE))
  }
})

test_that("no starts come back with a reason when the edge has no slope", {
  # Coarse times: every early death at time 0, so the S-curve cannot rise.
  data(avc, package = "TemporalHazard", envir = environment())
  st <- hzr_cumhaz_starts(round(avc$int_dead), avc$dead)
  expect_null(st$phases)
  expect_null(st$theta)
  expect_false(st$no_early)
  expect_match(st$reason, "no positive slope")
  expect_output(print(st), "No early \\+ constant starts proposed: ")
})

test_that("print gives the reason for no early phase, not a wrong one", {
  # A Weibull with shape 0.8: the S-curve fits only with t_half at the top of
  # its range, while the edge meets the axis at a fifth of the curve's height.
  n <- 200
  st <- hzr_cumhaz_starts(stats::qweibull((seq_len(n) - 0.5) / n, 0.8),
                          rep(1, n))
  expect_true(st$no_early)
  early_edge <- st$curve$line[1] - st$starts[["mu_constant"]] * st$curve$time[1]
  expect_gt(early_edge / max(st$curve$cumhaz), 0.15)
  out <- printed_text(st)
  expect_false(grepl("near zero", out, fixed = TRUE))
  expect_match(out, "no early phase: the S-curve carries almost nothing",
               fixed = TRUE)
})

test_that("bad input is refused with a message that names the problem", {
  expect_error(hzr_cumhaz_starts(c(1, 2, 3), c(1, 2, 0)),
               class = "hzr_cumhaz_starts_censoring")
  expect_error(hzr_cumhaz_starts(c(1, 2, 3), c(1, -1, 0)),
               class = "hzr_cumhaz_starts_censoring")
  expect_error(hzr_cumhaz_starts(c(1, 2, 3), c(1, 3, 0)), "coded 0")
  expect_error(hzr_cumhaz_starts(c(1, NA, 3), c(1, 1, 0)), "missing")
  expect_error(hzr_cumhaz_starts(c(1, 2, 3), c(1, NA, 0)), "missing")
  expect_error(hzr_cumhaz_starts(c(1, -2, 3), c(1, 1, 0)), "negative")
  expect_error(hzr_cumhaz_starts(c(1, Inf, 3), c(1, 1, 0)), "finite")
  expect_error(hzr_cumhaz_starts(c(1, 2), c(1, 1)), "at least 4")
  expect_error(hzr_cumhaz_starts(survival::Surv(c(0, 1), c(2, 3), c(1, 0))),
               "entry times")
  expect_error(hzr_cumhaz_starts(survival::Surv(1:3, c(1, 0, 1)), c(1, 0, 1)),
               "not both")
})

test_that("the offered mean rate carries its condition: no late phase", {
  # A late phase too weak to set `late_rising` still inflates the mean rate,
  # past the edge's own error, so the line that offers it has to say so.
  moderate <- function(t) h_early_const(t) + 0.5 * (t / 150)^3
  reads <- read_seeds(moderate, seeds = 1:30)
  offered <- Filter(function(r) r$constant_low && !r$late_rising, reads)
  expect_gt(length(offered), 2)
  med <- function(f) stats::median(vapply(offered, f, numeric(1))) / 0.004
  expect_gt(med(function(r) r$mu_constant_mean) - 1,
            1 - med(function(r) r$starts[["mu_constant"]]))
  out <- printed_text(offered[[1L]])
  expect_true(grepl("the mean rate over the window is", out, fixed = TRUE))
  expect_true(grepl("only if there is no late phase", out, fixed = TRUE))
})

test_that("print() wraps each note to the width, with no stray fragment", {
  # The CABGKUL reading's note used to print a line wider than the console
  # and then break by hand, leaving "so it" alone on a line once wrapped.
  data(cabgkul, package = "TemporalHazard", envir = environment())
  data(valves, package = "TemporalHazard", envir = environment())
  vlv <- valves[!is.na(valves$nyha), ]
  late <- hzr_cumhaz_starts(cabgkul$int_dead, cabgkul$dead)
  flat <- hzr_cumhaz_starts(vlv$int_dead, vlv$dead)
  # Both branches of the note must be exercised, or the test covers nothing.
  expect_true(late$constant_low && late$late_rising)
  expect_true(flat$constant_low && !flat$late_rising)
  for (w in c(40L, 60L, 76L, 80L)) {
    for (r in list(late, flat)) {
      out <- withr::with_options(list(width = w),
                                 utils::capture.output(print(r)))
      note <- out[grep("^  Constant mu may read low", out):length(out)]
      expect_lt(max(nchar(note)), w)
      # Every line after the first is a continuation, indented by four.
      expect_true(all(grepl("^    \\S", note[-1L])))
      expect_gt(min(nchar(trimws(note[-length(note)]))), w / 3)
    }
  }
  expect_identical(
    sub("^.*(Constant mu may read low)", "\\1", printed_text(late)),
    paste0("Constant mu may read low: the bend adds ",
           format(round(100 * late$bend_share)),
           "% as much hazard as the edge's slope. The mean rate over the ",
           "window includes the late rise, so it is no guide to the ",
           "constant phase: add a late phase instead.")
  )
})
