# #825: survfit()'s default timefix runs aeqSurv(), which rounds near-equal
# times together and stops when a start/stop interval that hazard() accepted
# (start < stop) collapses to length zero. hzr_gof() then stopped on data a
# fit had used without complaint. The first test failed on 065e887 (main).

.gof_split_avc <- function(gap) {
  data(avc, package = "TemporalHazard", envir = environment())
  d <- stats::na.omit(avc)[, c("int_dead", "dead")]
  d$start <- 0
  i <- which(d$dead == 1)[1]
  # The same follow-up as two segments: censored at `gap` before the
  # event, then a segment `gap` long that ends in it.
  first <- d[i, ]
  first$int_dead <- d$int_dead[i] - gap
  first$dead <- 0
  second <- d[i, ]
  second$start <- first$int_dead
  list(whole = d, split = rbind(d[-i, ], first, second))
}

.gof_split_fit <- function(d) {
  hazard(time = d$int_dead, status = d$dead, time_lower = d$start,
         dist = "weibull", theta = c(0.1, 1), fit = TRUE)
}

test_that("a split segment survfit() would collapse still gets a table", {
  for (gap in c(1e-16, 1e-9)) {
    dd <- .gof_split_avc(gap)
    split <- dd$split
    seg <- split[nrow(split), ]
    info <- paste("gap =", gap)
    # The scenario: hazard() accepts the segment, as start < stop holds.
    expect_lt(seg$start, seg$int_dead, label = info)
    fit_split <- .gof_split_fit(split)
    fit_whole <- .gof_split_fit(dd$whole)
    g_split <- hzr_gof(fit_split)
    g_whole <- hzr_gof(fit_whole)
    s_split <- attr(g_split, "summary")
    s_whole <- attr(g_whole, "summary")
    # Every event is counted, and the same ones as from the unsplit data.
    expect_equal(s_split$total_observed, sum(dd$whole$dead), info = info)
    expect_equal(sum(g_split$n_event), sum(g_whole$n_event), info = info)
    expect_equal(g_split$cum_observed[nrow(g_split)],
                 g_whole$cum_observed[nrow(g_whole)], info = info)
    # Splitting a segment does not change the likelihood, so the expected
    # count matches too.
    expect_equal(s_split$total_expected, s_whole$total_expected,
                 tolerance = 1e-6, info = info)
  }
})

test_that("unmerged exits closer than the grid tolerance keep their own counts", {
  # With timefix off, two exit times a few ulps apart stay two Kaplan-Meier
  # times, closer together than the tolerance hzr_gof() matches times to the
  # grid with. Each must keep its own event, censor and risk counts.
  dd <- .gof_split_avc(1e-16)
  d <- dd$split
  t0 <- d$int_dead[nrow(d)]
  # A second subject whose event falls just after t0, within the tolerance.
  extra <- d[1, ]
  extra$start <- 0
  extra$int_dead <- t0 * (1 + 4 * .Machine$double.eps)
  extra$dead <- 1
  d <- rbind(d, extra)
  expect_true(extra$int_dead > t0)
  km <- survival::survfit(survival::Surv(d$start, d$int_dead, d$dead) ~ 1,
                          timefix = FALSE)
  # The scenario: both times are distinct Kaplan-Meier times.
  expect_equal(sum(km$time %in% c(t0, extra$int_dead)), 2)
  g <- hzr_gof(.gof_split_fit(d))
  expect_equal(g$time, km$time)
  expect_equal(g$n_event, km$n.event)
  expect_equal(g$n_censor, km$n.censor)
  expect_equal(g$n_risk, km$n.risk)
  expect_equal(attr(g, "summary")$total_observed, sum(d$dead))
})

test_that("unmerged exits matching one custom grid point are all counted", {
  # Three exits within the grid tolerance of t = 1, one of them on an
  # interval only an ulp long, so timefix is off and none is merged. A grid
  # at 1 holds all three; its counts used to keep only the last one's.
  e <- .Machine$double.eps
  f <- hazard(time = c(1 - e, 1, 1 + 4 * e, 2, 3),
              status = c(0, 1, 1, 0, 1),
              time_lower = c(0, 1 - e, 0, 0, 0),
              dist = "exponential", theta = c(log_rate = 0), fit = TRUE)
  g <- suppressWarnings(hzr_gof(f, time_grid = 1))
  expect_equal(g$n_event, 2)
  expect_equal(g$n_censor, 1)
  expect_equal(g$cum_observed, 2)
})
