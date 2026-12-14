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
