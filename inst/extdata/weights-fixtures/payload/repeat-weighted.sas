/* =======================================================================
 * repeat-weighted.sas  --  TemporalHazard WEIGHT + repeated-events capture
 *
 * Run via run.sh, naming this job (HAZAPPS must name HAZARD C-Version
 * 4.4.6, see avc-weighted.sas and #803):
 *
 *   cd /path/to/this/folder
 *   ./run.sh repeat-weighted
 *
 * Produces ./capture/repeat-weighted.lst, which parse-weighted-lst.R
 * (job = "repeat-weighted") parses into
 * inst/fixtures/weighted-repeat-fractional.rds.
 *
 * Purpose (#804): confirm WEIGHT on counting-process data.  Each row is an
 * interval (START, STOP] between a subject's events, on one clock:
 * LCENSOR START gives the entry time, so HAZARD subtracts H(START) from
 * every row (setlik.c, STIME), and WEIGHT multiplies the event rows only.
 * The R side is hazard(Surv(start, stop, ev) ~ 1, weights =
 * ifelse(ev > 0, wt, 1)).
 *
 * Data: payload/repeat-weighted.csv, simulated by
 * make-repeat-weighted-csv.R (300 subjects, 682 rows, 382 events).  The
 * model is the one it was simulated from: an early CDF phase with THALF,
 * NU, M fixed at the AVC values, plus a constant phase, X in both.
 * ===================================================================== */

/* -- Load HAZARD macros ------------------------------------------------- */
%let _macros = %sysget(HZ_MACROS);
%if %length(&_macros) = 0 %then %do;
  %put ERROR: HZ_MACROS env var not set -- run this script via run.sh.;
  %abort;
%end;
OPTIONS SASAUTOS=("&_macros" SASAUTOS);

/* Override TMPDIR so %HAZARD macro and C binary agree on the XPORT path. */
%let _hz_tmp = %sysget(HZ_TMPDIR);
%if %length(&_hz_tmp) = 0 %then %do;
  %let _hz_tmp = /tmp;
%end;
OPTIONS SET=TMPDIR "&_hz_tmp";

/* SAS site config overrides HAZAPPS, and %sysget() then reads the site's
   value, so this cannot restore the shell's. run.sh passes HAZAPPS with
   -set on the sas command line instead, which does override it (#803). */
%let _hz_apps = %sysget(HAZAPPS);
%if %length(&_hz_apps) > 0 %then %do;
  OPTIONS SET=HAZAPPS "&_hz_apps";
%end;

/* -- Paths ---------------------------------------------------------------- */
%LET csv_path = ./repeat-weighted.csv;
%LET out_dir  = ./capture;
%LET run_date = %sysfunc(today(), yymmdd10.);

/* -- Import repeat-weighted.csv ------------------------------------------- */
PROC IMPORT DATAFILE = "&csv_path"
            OUT      = _rep
            DBMS     = CSV
            REPLACE;
  GETNAMES = YES;
RUN;

/* -- Weighted repeated-events fit via PROC HAZARD ------------------------- */
%let hzrdelds = 1;
%HAZARD(
PROC HAZARD DATA = _rep NOCOV NOCOR CONDITION=14;
     TIME STOP;
     LCENSOR START;
     EVENT EV;
     WEIGHT WT;
     PARMS MUE=0.4 THALF=0.1512095 NU=1.438652 M=1 FIXM
           FIXTHALF FIXNU
           MUC=0.15;
     EARLY
       X;
     CONSTANT
       X;
);

/* -- Metadata file -------------------------------------------------------- */
OPTIONS DLCREATEDIR;
LIBNAME _cap "&out_dir";
LIBNAME _cap CLEAR;

DATA _NULL_;
  FILE "&out_dir/repeat-weighted_meta.txt";
  PUT "sas_version=9.4";
  PUT "dataset=repeat-weighted";
  PUT "dist=multiphase";
  PUT "model=early_cdf+constant";
  PUT "covariates=x";
  PUT "weight_var=wt";
  PUT "weight_kind=fractional";
  PUT "conserve=1";
  /* Single quotes: in double quotes SAS expands %HAZARD as a macro call. */
  PUT 'proc_hazard=SAS HAZARD (PROC HAZARD via %HAZARD macro), LCENSOR START, WEIGHT WT';
  PUT "captured_on=&run_date";
RUN;
