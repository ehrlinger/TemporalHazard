# make-repeat-weighted-csv.R -- Regenerate payload/repeat-weighted.csv, the
# synthetic repeated-events data for the WEIGHT + LCENSOR parity capture (#804).
#
# Usage, from the project root:
#   Rscript inst/extdata/weights-fixtures/make-repeat-weighted-csv.R
#
# Each subject is followed from 0 to a censoring time on one clock, with
# events from a two-phase hazard: an early CDF phase (t_half, nu and m fixed
# at the AVC values, as in avc-weighted.sas) plus a constant phase, each
# scaled by exp(beta * x). One row per interval between events, in counting-
# process form: (start, stop] with ev = 1 at an event and 0 on the last,
# censored interval. The weight wt is a fixed function of x, constant within
# a subject, in (0.5, 1.5).
#
# The data are simulated, so the file can be committed and read identically
# by SAS and R. The seed only decides which data; nothing reads it later.

t_half <- 0.1512095
nu <- 1.438652
m <- 1
mu_e <- 0.4
mu_c <- 0.15
beta_e <- 0.5
beta_c <- -0.3
n <- 300L

g_early <- function(t) TemporalHazard::hzr_decompos(t, t_half, nu, m)$G

set.seed(20261209L)
x <- round(stats::rnorm(n), 3)
cens <- round(stats::runif(n, 1, 10), 4)
rows <- vector("list", n)
for (i in seq_len(n)) {
  me <- mu_e * exp(beta_e * x[i])
  mc <- mu_c * exp(beta_c * x[i])
  cum <- function(t) me * g_early(t) + mc * t
  start <- 0
  out <- NULL
  repeat {
    target <- cum(start) + stats::rexp(1)
    if (cum(cens[i]) <= target) break
    stop <- stats::uniroot(function(t) cum(t) - target, c(start, cens[i]), tol = 1e-10)$root
    # Four decimals, as SAS and R both read the CSV, and strictly after start.
    stop <- max(round(stop, 4), round(start, 4) + 1e-4)
    if (stop >= cens[i]) break
    out <- rbind(out, c(start, stop, 1))
    start <- stop
  }
  out <- rbind(out, c(start, cens[i], 0))
  rows[[i]] <- data.frame(id = i, start = out[, 1], stop = out[, 2], ev = out[, 3],
                          x = x[i], wt = round(0.5 + stats::plogis(x[i]), 4))
}
d <- do.call(rbind, rows)
utils::write.csv(d, "inst/extdata/weights-fixtures/payload/repeat-weighted.csv",
                 row.names = FALSE)
message(nrow(d), " rows, ", sum(d$ev), " events, ", sum(d$start > 0), " rows with start > 0")
