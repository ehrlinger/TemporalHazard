# A translated job fits only the rows complete over every phase-statement
# variable, as PROC HAZARD's readobs.c deletes the rest, and says how many
# it dropped and for which variables (#395, decided with #519).

.cr_job <- function(stmts, extra = "", env = parent.frame()) {
  f <- withr::local_tempfile(fileext = ".sas", .local_envir = env)
  writeLines(paste(
    "%HAZARD( PROC HAZARD DATA=D CONDITION=14; EVENT DEAD; TIME TT;", extra,
    "PARMS MUE=0.2 THALF=0.15 NU=1 MUC=0.0005;", stmts, ");"
  ), f)
  suppressWarnings(hzr_translate_sas(f))
}

.cr_data <- function(n = 300, seed = 7) {
  set.seed(seed)
  d <- data.frame(A = stats::rnorm(n), B = stats::rnorm(n),
                  C = stats::rnorm(n))
  d$TT <- stats::rexp(n, rate = 0.2 * exp(0.5 * d$A))
  d$DEAD <- stats::rbinom(n, 1, 0.8)
  d
}

# Run the status chunk on D and return the warnings it raised and D.
.cr_status <- function(job, D) {
  env <- new.env(parent = globalenv())
  env$D <- D
  warns <- character(0)
  withCallingHandlers(
    eval(job$calls$status, env),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(warnings = warns, D = env$D, env = env)
}

test_that("an /E variable's missing rows are dropped and counted, not a stop", {
  job <- .cr_job("EARLY A, B/E; CONSTANT C;")
  D <- .cr_data()
  D$A[1:3] <- NA
  D$B[3:6] <- NA
  D$C[10] <- NA
  r <- .cr_status(job, D)
  # Rows 1-6 and 10: seven, row 3 counted once though two values are missing.
  expect_identical(which(!r$D$.hzr_keep), c(1:6, 10L))
  expect_length(r$warnings, 1L)
  expect_match(r$warnings, "dropped as PROC HAZARD drops them", fixed = TRUE)
  expect_match(r$warnings, ": 7 rows of 300.", fixed = TRUE)
  expect_match(r$warnings, "A 3, C 1, B 4.", fixed = TRUE)
  # And the fit reads only the kept rows.
  expect_identical(
    job$calls$fit[[3L]][["data"]],
    quote(D[D$.hzr_keep, , drop = FALSE])
  )
})

test_that("a job with no missing values keeps every row, quietly", {
  job <- .cr_job("EARLY A; CONSTANT C;")
  r <- .cr_status(job, .cr_data())
  expect_true(all(r$D$.hzr_keep))
  expect_length(r$warnings, 0L)
})

test_that("a row the ICENSOR rules drop is not counted again", {
  job <- .cr_job("EARLY A;", extra = "ICENSOR C3 = CT;")
  D <- .cr_data()
  D$C3 <- as.numeric(seq_len(nrow(D)) %% 7 == 0 & D$DEAD == 0)
  D$CT <- ifelse(D$C3 > 0, D$TT * 0.5, NA)
  i <- which(D$C3 > 0)[1:2]
  D$CT[i[1L]] <- NA          # dropped by the ICENSOR rule
  D$A[i[1L]] <- NA           # ... and missing A: counted there only
  D$A[1L] <- NA              # dropped for A alone
  r <- .cr_status(job, D)
  expect_identical(sum(!r$D$.hzr_keep), 2L)
  hit <- grep("missing phase variable", r$warnings, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, ": 1 row of", fixed = TRUE)
  # Only variables with a missing value are listed.
  expect_match(hit, "by variable among those rows: A 1.", fixed = TRUE)
  expect_length(grep("Degenerate ICENSOR", r$warnings), 1L)
})

test_that("the translated fit uses exactly the complete rows", {
  skip_on_cran()
  job <- .cr_job("EARLY A/E; CONSTANT C;")
  D <- .cr_data()
  D$A[1:5] <- NA
  r <- .cr_status(job, D)
  fit <- suppressWarnings(eval(job$calls$fit, r$env))
  expect_s3_class(fit, "hazard")
  expect_identical(length(fit$data$time), nrow(D) - 5L)
})
