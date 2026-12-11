# Regenerate tests/testthat/fixtures/paren-reset-oracle-480.csv (#480).
#
# The #461 grid (data-raw/paren-reset-oracle.R) measured which syntax
# refusals a later `(` clears. Three of #480's items were reasoned, not run;
# this grid runs them against the binaries:
#   item 3: a PARMS statement closed by a `()` group;
#   item 5: a statement after the clearing `(` that this translation now
#           judges (a one-NAME statement, an all-NAME RESTRICT, a SELECTION
#           whose operands .hzr_selection_syntax() passes), with the refused
#           forms of each beside it;
#   item 7: PROC HAZPRED, whose lexer clears its flag at `(` too
#           (hazpred_l.l:32), and its refusals.
# Run from the package root, with the directory holding the HAZARD and
# HAZPRED binaries of an ehrlinger/hazard build:
#
#   Rscript data-raw/paren-reset-oracle-480.R [path/to/hazard/dist/bin]
#
# The verdict is the PARSE's, read from the fatal-exit reason alone: SYNTAX
# is "refused", no fatal exit or a later one is "runs". Whether a job that
# runs then fits is not this grid's question, and two rows here pass their
# parse and then fail their start on avc. A HAZPRED row that runs stops at
# the INHAZ check (hazverr.c), because the estimates it reads are the C
# binary's own OUTHAZ= file and not the %HAZARD macro's copy; that check
# comes after the parse. SEMANTIC rows are left out: they are not syntax.

args <- commandArgs(TRUE)
bindir <- if (length(args)) args[[1L]] else
  path.expand("~/Documents/GitHub/hazard/dist/bin")
haz <- file.path(bindir, "hazard")
hzp <- file.path(bindir, "hazpred")
stopifnot(file.exists(haz), file.exists(hzp), file.exists("data/avc.rda"))
work <- tempfile("paren-reset-oracle-480-")
dir.create(work)

env <- new.env()
load("data/avc.rda", envir = env)
a <- env$avc[stats::complete.cases(env$avc), ]
D <- data.frame(TT = a$int_dead, DEAD = a$dead,
                AGE = as.numeric(scale(a$age)),
                LOG = as.numeric(scale(a$opmos)), SEX = a$mal)

P <- "PARMS MUE=0.2 THALF=1"
h0 <- function(rest) paste("PROC HAZARD DATA=D; EVENT DEAD; TIME TT;", rest)
# A PROC-line refusal (#431) that the `(` in `EARLY LOG()` clears.
h1 <- function(rest) {
  paste("PROC HAZARD DATA=D NOCOV=1; EVENT DEAD; TIME TT;", P,
        "; EARLY LOG();", rest)
}
hp <- function(opts, rest) {
  paste0("PROC HAZPRED DATA=G INHAZ=O OUT=P", opts, "; ", rest)
}
grid <- list(
  # Item 3: a `()` closing PARMS is harmless; a refusal in that PARMS stands.
  c("HAZARD", "3", h0(paste(P, "(); EARLY AGE;"))),
  c("HAZARD", "3", h0(paste(P, "(); EARLY LOG();"))),
  c("HAZARD", "3", h0(paste(P, "( ); EARLY AGE;"))),
  c("HAZARD", "3", sub("DATA=D", "DATA=D NOCOV=1", h0(paste(P, "(); EARLY AGE;")))),
  c("HAZARD", "3", h0(paste(P, "NU=ABC (); EARLY AGE;"))),
  c("HAZARD", "3", h0("PARMS () MUE=0.2 THALF=1; EARLY AGE;")),
  c("HAZARD", "3", h0("PARMS MUE=0.2 () THALF=1; EARLY AGE;")),
  c("HAZARD", "3", h0("PARMS MUE=0.2 NU=ABC ( THALF=1 ); EARLY AGE;")),
  c("HAZARD", "3", h0(paste(P, "; PARMS (); EARLY AGE;"))),
  c("HAZARD", "3", h0(paste(P, "NU=ABC; PARMS (); EARLY AGE;"))),
  # A `()` after an incomplete operand is not stripped: the operand would
  # pair with the next PARMS statement's.
  c("HAZARD", "3", h0("PARMS MUE=0.2 THALF= (); PARMS 1; EARLY AGE;")),
  c("HAZARD", "3", h0("PARMS MUE=0.2 THALF (); PARMS =1; EARLY AGE;")),
  # Item 5: judged statements after the clearing `(`.
  c("HAZARD", "5", h1("SELECTION SLE=0.2;")),
  c("HAZARD", "5", h1("SELECTION SLE=0.2 SLS=0.1;")),
  c("HAZARD", "5", h1("SELECTION SLE=0.2 FORWARD;")),
  c("HAZARD", "5", h1("WEIGHT SEX;")),
  c("HAZARD", "5", h1("EVENT DEAD;")),
  c("HAZARD", "5", h1("TIME TT;")),
  c("HAZARD", "5", h1("RCENSOR SEX;")),
  c("HAZARD", "5", h1("RESTRICT AGE;")),
  c("HAZARD", "5", h1("RESTRICT AGE SEX;")),
  c("HAZARD", "5", h1("SELECTION SLE=ABC;")),
  c("HAZARD", "5", h1("SELECTION SLE;")),
  c("HAZARD", "5", h1("SELECTION FOO;")),
  c("HAZARD", "5", h1("SELECTION SLE=0.2 X;")),
  c("HAZARD", "5", h1("SELECTION BACKWARD=1;")),
  c("HAZARD", "5", h1("WEIGHT 2W;")),
  c("HAZARD", "5", h1("WEIGHT SEX DEAD;")),
  c("HAZARD", "5", h1("WEIGHT;")),
  c("HAZARD", "5", h1("EVENT;")),
  c("HAZARD", "5", h1("TIME TT DEAD;")),
  c("HAZARD", "5", h1("RESTRICT A*B;")),
  c("HAZARD", "5", h1("RESTRICT;")),
  c("HAZARD", "5", h1("RESTRICT 1A;")),
  c("HAZARD", "5", h1("RESTRICT AGE, SEX;")),
  c("HAZARD", "5", h1("CONSTANT;")),
  # Item 7: PROC HAZPRED. The control, then each refusal with no `(`, with a
  # clean `TIME TT ()` after it, and with a `(` that does not clear it.
  c("HAZPRED", "7", hp("", "TIME TT;")),
  c("HAZPRED", "7", hp("", "TIME TT ();")),
  c("HAZPRED", "7", hp(" = NOCL", "TIME TT;")),
  c("HAZPRED", "7", hp(" = NOCL", "TIME TT ();")),
  c("HAZPRED", "7", hp(" = NOCL", "TIME TT; TIME TT ();")),
  c("HAZPRED", "7", hp(" = NOCL ()", "TIME TT;")),
  c("HAZPRED", "7", hp(" = NOCL", "TIME TT; ID ();")),
  c("HAZPRED", "7", sub("OUT=P", "OUT=1P", hp("", "TIME TT;"))),
  c("HAZPRED", "7", sub("OUT=P", "OUT=1P", hp("", "TIME TT ();"))),
  c("HAZPRED", "7", sub("OUT=P", "OUT=1P", hp(" ()", "TIME TT;"))),
  c("HAZPRED", "7", sub("OUT=P", "OUT=", hp("", "TIME TT;"))),
  c("HAZPRED", "7", sub("OUT=P", "OUT=", hp("", "TIME TT ();"))),
  c("HAZPRED", "7", sub("INHAZ=O", "INHAZ=", hp("", "TIME TT;"))),
  c("HAZPRED", "7", sub("INHAZ=O", "INHAZ=", hp("", "TIME TT ();"))),
  c("HAZPRED", "7", hp("", "TIME TT AGE;")),
  c("HAZPRED", "7", hp("", "TIME TT AGE ();")),
  c("HAZPRED", "7", hp("", "TIME TT AGE SEX ();")),
  c("HAZPRED", "7", hp("", "TIME TT 1X ();")),
  c("HAZPRED", "7", hp("", "TIME TT AGE; TIME TT ();")),
  c("HAZPRED", "7", hp("", "TIME TT AGE; TIME TT ( ) ;")),
  c("HAZPRED", "7", hp("", "TIME TT AGE; TIME TT (); TIME TT;")),
  c("HAZPRED", "7", hp("", "TIME TT AGE; TIME TT () X;")),
  c("HAZPRED", "7", hp("", "TIME TT AGE; TIME TT () 0.5;")),
  c("HAZPRED", "7", hp("", "TIME TT AGE; TIME TT (); ID A B;")),
  c("HAZPRED", "7", hp("", "ID (); TIME TT AGE;")),
  c("HAZPRED", "7", hp("", "TIME TT AGE; ID () X;")),
  c("HAZPRED", "7", hp("", "TIME TT AGE; ID (); FOO;")),
  c("HAZPRED", "7", hp("", "TIME TT; ID ();")),
  c("HAZPRED", "7", hp("", "TIME ();")),
  c("HAZPRED", "7", hp("", "TIME TT; TIME ();")),
  # A NAME after a `(` is unexpected text, with no other error in the block.
  c("HAZPRED", "7", hp("", "TIME (TT);")),
  c("HAZPRED", "7", hp("", "TIME ( ) TT;")),
  c("HAZPRED", "7", hp("", "ID AGE; TIME (TT);")),
  c("HAZPRED", "7", hp("", "TIME TT; ID (AGE);"))
)

run <- function(bin, stem, text, extra) {
  ctl <- file.path(work, paste0(stem, ".sas"))
  lst <- file.path(work, paste0(stem, ".lst"))
  writeLines(c(paste0("(   ", text, "   )"), extra), ctl)
  system(paste0("cd ", shQuote(work), " && TMPDIR=", shQuote(work), " ",
                shQuote(bin), " < ", shQuote(ctl), " > ", shQuote(lst),
                " 2>&1"))
  readLines(lst, warn = FALSE)
}
fatal_reason <- function(out) {
  f <- regmatches(out, regexpr("fatal exit: [A-Za-z ]+ at", out))
  if (length(f)) trimws(sub(" at$", "", sub("fatal exit: ", "", f[[1L]]))) else ""
}

# The estimates PROC HAZPRED reads: a fit's OUTHAZ= file.
haven::write_xpt(D, file.path(work, "hzr.JF.XF.dta"), version = 5,
                 name = "HZRCALL")
fit_out <- run(haz, "hzr.JF.XF",
               "PROC HAZARD DATA=D OUTHAZ=O; EVENT DEAD; TIME TT; PARMS MUE=0.2 THALF=1; EARLY AGE;",
               c(sprintf("; OBSCOUNT %d ;", nrow(D)), "JOBID JF;", "JOBIX XF;"))
stopifnot(file.exists(file.path(work, "hzr.JF.XF.haz")))
n_haz <- nrow(haven::read_xpt(file.path(work, "hzr.JF.XF.haz")))
G <- data.frame(TT = c(0.5, 1, 5, 10), AGE = 0, SEX = 0)

rows <- lapply(seq_along(grid), function(k) {
  g <- grid[[k]]
  ix <- sprintf("X%d", k)
  if (g[[1L]] == "HAZARD") {
    stem <- sprintf("hzr.J480.%s", ix)
    haven::write_xpt(D, file.path(work, paste0(stem, ".dta")), version = 5,
                     name = "HZRCALL")
    out <- run(haz, stem, g[[3L]], c(sprintf("; OBSCOUNT %d ;", nrow(D)),
                                     "JOBID J480;", sprintf("JOBIX %s;", ix)))
  } else {
    stem <- sprintf("hzp.J480.%s", ix)
    haven::write_xpt(G, file.path(work, paste0(stem, ".dta")), version = 5,
                     name = "HZRCALL")
    file.copy(file.path(work, "hzr.JF.XF.haz"),
              file.path(work, paste0(stem, ".haz")))
    out <- run(hzp, stem, g[[3L]], c(sprintf("; OBSCOUNT %d ;", nrow(G)),
                                     sprintf("HAZCOUNT %d ;", n_haz),
                                     "JOBID J480;", sprintf("JOBIX %s;", ix)))
  }
  reason <- fatal_reason(out)
  if (reason == "SEMANTIC") stop("row ", k, " is SEMANTIC: ", g[[3L]])
  data.frame(proc = g[[1L]], item = g[[2L]], job = g[[3L]], reason = reason,
             verdict = if (reason == "SYNTAX") "refused" else "runs",
             stringsAsFactors = FALSE)
})
tab <- do.call(rbind, rows)
version <- grep("C-Version", fit_out, value = TRUE)[[1L]]
dest <- "tests/testthat/fixtures/paren-reset-oracle-480.csv"
writeLines(c(
  "# Generated by data-raw/paren-reset-oracle-480.R; do not edit by hand.",
  paste0("# Binaries: ", sub(path.expand("~"), "~", bindir, fixed = TRUE),
         " (", trimws(sub("^\\$Note:", "", version)), ")"),
  paste0("# Source checkout: ", tryCatch(
    system2("git", c("-C", dirname(dirname(bindir)), "rev-parse", "HEAD"),
            stdout = TRUE, stderr = FALSE),
    error = function(e) "unknown", warning = function(w) "unknown")),
  "# Data: the package's avc (complete cases), written as XPORT.",
  paste0("# Generated: ", format(Sys.Date()))
), dest)
suppressWarnings(utils::write.table(tab, dest, append = TRUE, sep = ",",
                                    row.names = FALSE, qmethod = "double"))
print(tab[, c("proc", "item", "reason", "verdict", "job")], row.names = FALSE)
