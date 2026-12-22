# Evaluate a translated job's emitted chunks the way rendering the .qmd
# would: in a clean environment holding only the input data. Asserting the
# SHAPE of emitted calls cannot distinguish a document that runs from one
# that errors -- every defect in #151/#152 was invisible to shape assertions
# and visible to this in one line.

# The render environment's parent. globalenv() is not one: an unrelated
# global `fit`, or any leftover symbol from another test file, satisfies a
# broken translation and this helper reports "ok" -- an oracle that ambient
# state can satisfy is not an oracle.
#
# Nor is the attached package environment. Name lookup from it walks the
# rest of the search path, so `predict` resolved only when package:stats
# happened to sit after it. testthat's parallel workers attach the package
# in callr's load hook, before R attaches the default packages above it, so
# there stats is not reached and every predict() chunk failed (#330). Build
# the layer explicitly instead: the exports of stats and TemporalHazard over
# baseenv(), whose parent is emptyenv(), so no search-path state can decide
# the verdict in either direction.
.render_parent <- function() {
  e <- new.env(parent = baseenv())
  for (pkg in c("stats", "TemporalHazard")) {
    ns <- asNamespace(pkg)
    for (s in getNamespaceExports(pkg)) assign(s, get(s, envir = ns), envir = e)
  }
  e
}

render_sim <- function(job, data = list()) {
  env <- new.env(parent = .render_parent())
  for (nm in names(data)) assign(nm, data[[nm]], envir = env)
  res <- character(0)
  # The class of each chunk's error, so a caller can match a refusal by class
  # rather than by its message (#735); NULL for a chunk that ran.
  classes <- list()
  for (nm in names(job$calls)) {
    # job$calls holds quoted calls emitted by this package's own
    # hzr_translate_sas(), not arbitrary external input -- evaluating them
    # is exactly what rendering the translated .qmd does.
    out <- tryCatch({
      eval(job$calls[[nm]], env)
      "ok"
    }, error = function(e) {
      classes[[nm]] <<- class(e)
      paste0("ERROR: ", conditionMessage(e))
    })
    res[[nm]] <- out
  }
  # all(character(0) == "ok") is TRUE, so an empty `res` would report ok
  # having evaluated nothing -- require at least one call ran.
  list(ok = length(res) > 0 && all(res == "ok"), results = res, env = env,
       error_class = classes)
}

# --- synthetic data for a translated SAS job ---------------------------
#
# render_sim(job) with nothing bound cannot exercise anything: every job
# whose PROC HAZARD read a SAS DATA= dataset opens with a guard chunk that
# stop()s when that dataset is absent, so the guard fails first and for
# every job, and the fit/grid/pred chunks are never really tested. The
# helpers below read the column names back off the emitted calls and build a
# small data frame per dataset so the guard passes and the rest actually
# runs. The fit is meaningless -- the point is that the chunks execute.

.sas_strip_assign <- function(cl) {
  if (is.call(cl) && identical(cl[[1L]], as.name("<-"))) cl[[3L]] else cl
}

# The called function of a chunk, looking through the `x <- ...` binding, so
# that classification does not depend on whether the chunk assigns. That
# matters: whether the fit chunk binds its result is exactly the defect this
# test has to be able to catch, so it must not also decide what gets tested.
.sas_head <- function(cl) {
  cl <- .sas_strip_assign(cl)
  if (is.call(cl) && is.name(cl[[1L]])) as.character(cl[[1L]]) else ""
}

# Every symbol in argument position; the function position is dropped, so
# `ifelse`, `hazard`, `~` and friends do not come back as column names.
.sas_syms <- function(x) {
  if (is.name(x)) return(as.character(x))
  if (is.call(x)) return(unlist(lapply(as.list(x)[-1L], .sas_syms)))
  character(0)
}

#' Classify a translated job's chunks.
#'
#' `eligible` says whether synthetic data can make the whole document run:
#' it needs at least one fit chunk (`hazard()`, `hzr_stepwise()` for a
#' SELECTION job, or `hzr_read_outhaz()`), and every `predict()` must name
#' one of those chunks. `refusals` are the chunks the translator
#' deliberately emits as `stop()`, such as a job PROC HAZARD refuses.
sas_job_shape <- function(job) {
  nms <- names(job$calls)
  heads <- vapply(job$calls, .sas_head, character(1))
  # A SELECTION job's `fit` chunk is hzr_stepwise(), a fit predict() can
  # read, so a prediction from it is not dangling (#400).
  fit_chunks <- nms[heads %in% c("hazard", "hzr_stepwise", "hzr_read_outhaz")]
  pred_i <- which(heads == "predict")
  refs <- vapply(pred_i, function(i) as.character(.sas_strip_assign(job$calls[[i]])[[2L]]),
                 character(1))
  dangling <- setdiff(unique(refs), fit_chunks)
  reason <- if (!length(job$calls)) {
    "no calls emitted"
  } else if (!length(fit_chunks)) {
    "no PROC HAZARD block that translates to a fit"
  } else if (length(dangling)) {
    paste0("predict() references a chunk that holds no fit: ", paste(dangling, collapse = ", "))
  } else {
    ""
  }
  list(eligible = !nzchar(reason), reason = reason, heads = heads,
       fit_chunks = fit_chunks, hazard_chunks = nms[heads == "hazard"],
       refusals = nms[heads == "stop"], preds = nms[pred_i])
}

#' Build a synthetic data frame per dataset the job's emitted calls name.
#'
#' Column roles are read off the argument they appear in -- `time=`,
#' `status=`, `time_lower=`, `weights=`, `event_weights=`, and the phase
#' formulas -- so the
#' values are at least of the right kind (positive times, 0/1 status, an
#' entry time below the event time).
#'
#' Only the job's SAS *input* datasets are built. A `newdata=` prediction
#' grid is deliberately NOT: the document is supposed to build its own grid,
#' so fabricating one hands the job the very object it fails to create and
#' counts it as rendered when it cannot run. That is how this oracle went
#' vacuous the last time -- a job whose grid the translator refused rendered
#' anyway, on data no chunk of it produced.
sas_synth_data <- function(job, n = 24L) {
  nms <- names(job$calls)
  heads <- vapply(job$calls, .sas_head, character(1))

  roles <- list()
  add <- function(d, slot, v) {
    v <- setdiff(unique(v), c(".hzr_status", d))
    if (!length(v)) return(invisible(NULL))
    r <- roles[[d]]
    if (is.null(r)) r <- list()
    r[[slot]] <- unique(c(r[[slot]], v))
    roles[[d]] <<- r
  }

  for (k in seq_along(job$calls)) {
    rhs <- .sas_strip_assign(job$calls[[k]])
    if (grepl("^status(_[0-9]+)?$", nms[[k]])) {
      # ICENSOR hoists status into its own chunk, derived into the dataset
      # with <data>[[".hzr_status"]] <- with(<data>, .) so hazard()'s data
      # mask cannot shadow it; with no DATA= it is a bare local binding.
      # A DATA= job's status chunk is a block when it first checks that the
      # dataset has every phase variable (#340 item 9), or derives more than
      # one column; a column assignment is its last expression.
      last <- job$calls[[k]]
      if (is.call(last) && identical(last[[1L]], as.name("{"))) {
        last <- last[[length(last)]]
      }
      # Only two shapes are legitimate: `<data>[[<col>]] <- with(<data>, ...)`,
      # or a bare `.hzr_status <- ...` for a job with no DATA=. Anything else
      # used to fall through to "no dataset", and the synthetic columns went
      # nowhere, surfacing two steps later as an unrelated failure. Say so.
      no_data <- is.call(last) && identical(last[[1L]], as.name("<-")) &&
        identical(last[[2L]], as.name(".hzr_status"))
      if (identical(.sas_head(last), "with")) {
        d <- as.character(.sas_strip_assign(last)[[2L]])
      } else if (no_data) {
        d <- ""
      } else {
        stop("sas_synth_data(): cannot find the dataset in status chunk '",
             nms[[k]], "'; its last expression is neither `<data>[[<col>]] ",
             "<- with(<data>, ...)` nor `.hzr_status <- ...`.",
             call. = FALSE)
      }
      # The keep column (#395) reads every phase variable. Before #395 the
      # status chunk instead held a listwise guard on the phase variables
      # outside the fitted formulas, ahead of the event count, and those
      # took the status role in that order. The oracle assigns columns by
      # role order, so it reads the same names in the same place: the keep
      # column's variables, less its own locals (.keep, .na, ...) and less
      # those in the next fit's phases. The data then stays the data the
      # corpus test's limit pins were measured on; on other data
      # hm.dead.n1surg fit_4 fits instead of refusing.
      blk <- job$calls[[k]]
      keep_stmt <- if (is.call(blk) && identical(blk[[1L]], as.name("{"))) {
        Filter(function(st) {
          is.call(st) && identical(st[[1L]], as.name("<-")) &&
            identical(deparse(st[[2L]]), paste0(d, "[[\".hzr_keep\"]]"))
        }, as.list(blk)[-1L])
      }
      if (length(keep_stmt)) {
        nxt <- which(heads == "hazard" & seq_along(heads) > k)
        modelled <- if (length(nxt)) {
          .sas_syms(as.list(.sas_strip_assign(job$calls[[nxt[[1L]]]]))$phases)
        }
        for (st in keep_stmt) {
          v <- setdiff(.sas_syms(st[[3L]]), modelled)
          add(d, "status", v[!startsWith(v, ".")])
        }
        # The rest of the block is read as before; the keep column is not
        # read twice, which would give its locals and the fit's own
        # covariates the status role.
        rhs <- as.call(Filter(function(st) {
          !any(vapply(keep_stmt, identical, NA, st))
        }, as.list(blk)))
      }
      add(d, "status", .sas_syms(rhs))
    }
    if (identical(heads[[k]], "hazard")) {
      a <- as.list(rhs)[-1L]
      d <- c(all.vars(a$data), "")[[1L]]
      add(d, "time", .sas_syms(a$time))
      add(d, "status", .sas_syms(a$status))
      add(d, "lower", .sas_syms(a$time_lower))
      add(d, "wt", .sas_syms(a$weights))
      add(d, "ewt", .sas_syms(a$event_weights))
      add(d, "cov", .sas_syms(a$phases))
    }
  }

  time_col <- seq_len(n) * (60 / n)
  covs <- function(i) sin(seq_len(n) * i)
  mk <- function(r) {
    cols <- list()
    i <- 0L
    put <- function(v, gen) {
      for (nm in v) {
        if (is.null(cols[[nm]])) {
          i <<- i + 1L
          cols[[nm]] <<- gen(i)
        }
      }
    }
    put(r$time, function(i) time_col)
    # One residue class per count variable, so no two of them ever fire on
    # the same row and one class is left over where none does. EVENT,
    # ICENSOR's C3 and RCENSOR's C2 are SEPARATE counts: a row where two
    # fire is two observations at once, which the translator refuses at fit
    # time (#157, #162). The patterns here used to be `%% (i %% 3L + 2L)`,
    # which coincide at every common multiple -- that generates data the
    # refusal is right to reject, and the rejection then reads as a
    # rendering failure, testing this generator rather than the translation.
    # Disjoint classes still reach every branch of the emitted ifelse(),
    # which is what the old comment was after.
    # A WEIGHT variable is read by the status chunk's guard too (#840), so
    # it is in both roles; it is a weight, and a 0/1 status pattern there
    # could leave no weighted event at all. event_weights also names the
    # counts, which keep their status patterns: only a name it alone carries
    # is the WEIGHT.
    pure_wt <- setdiff(r$ewt, c(r$wt, r$time, r$lower))
    put(pure_wt, function(i) rep(1, n))
    r$status <- setdiff(r$status, pure_wt)
    n_status <- length(r$status)
    status_i <- 0L
    put(r$status, function(i) {
      status_i <<- status_i + 1L
      as.numeric(seq_len(n) %% (n_status + 1L) == status_i - 1L)
    })
    put(r$lower, function(i) time_col * 0.25)
    put(r$wt, function(i) rep(1, n))
    put(r$cov, covs)
    cols
  }

  data <- list()
  free <- list()
  for (d in names(roles)) {
    cols <- mk(roles[[d]])
    if (!nzchar(d)) {
      free <- c(free, cols)
    } else {
      if (is.null(cols[["time"]])) cols[["time"]] <- time_col
      data[[d]] <- as.data.frame(cols)
    }
  }

  c(data, free)
}
