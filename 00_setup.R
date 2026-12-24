## =============================================================================
## 00_setup.R
## Nuts & seeds (FPED PF_NUTSDS) and depression / cognition, NHANES 2011-2014
## Adults aged >= 60 y.  Paths, packages, analysis parameters, helper functions.
## =============================================================================

## ---- 0. Version -------------------------------------------------------------
## Every other script checks this. Bump it whenever 00_setup.R gains or changes
## something the other scripts rely on, so a session holding an older copy fails
## immediately with a clear message instead of much later inside a pipeline.
SETUP_VERSION <- "SAP-3.2"

## ---- 1. Project directory ---------------------------------------------------
## The project folder is the folder that holds the R/ folder these scripts live
## in. It is worked out from where 00_setup.R is sourced, so the whole folder
## can be moved, renamed, or copied to another computer without editing a
## path. The project folder must contain the four fped_*.sas7bdat files;
## data_raw/, derived/ and results/ are created inside it.
##
## To point the scripts somewhere else, either define PROJ_DIR_OVERRIDE before
## sourcing (PROJ_DIR_OVERRIDE <- "D:/somewhere") or set the environment
## variable NUTS_PROJ_DIR. When the code is pasted into the console rather than
## sourced there is no file location to read, and the working directory is
## used instead: setwd() to the project folder (or its R/ folder) first.
.locate_project <- function() {
  if (exists("PROJ_DIR_OVERRIDE", envir = globalenv()))
    return(list(dir = get("PROJ_DIR_OVERRIDE", envir = globalenv()),
                how = "PROJ_DIR_OVERRIDE"))
  if (nzchar(Sys.getenv("NUTS_PROJ_DIR")))
    return(list(dir = Sys.getenv("NUTS_PROJ_DIR"), how = "NUTS_PROJ_DIR"))

  ## source() keeps the file name in its frame as `ofile`. Scan every frame,
  ## because 00_setup.R is usually sourced from inside another script.
  here <- NA_character_
  for (i in seq_len(sys.nframe())) {
    of <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL)
    if (is.character(of) && length(of) == 1L && grepl("00_setup\\.R$", of))
      here <- dirname(normalizePath(of, winslash = "/", mustWork = FALSE))
  }
  how <- "location of 00_setup.R"
  if (is.na(here)) {                               # Rscript R/00_setup.R
    fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(fa) && grepl("00_setup\\.R$", fa[1]))
      ## Rscript writes spaces in the path as "~+~"
      here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", fa[1]), fixed = TRUE),
                                    winslash = "/", mustWork = FALSE))
  }
  if (is.na(here)) {                               # pasted into the console
    wd   <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
    here <- if (file.exists(file.path(wd, "R", "00_setup.R"))) file.path(wd, "R") else wd
    how  <- "working directory"
  }
  list(dir = if (basename(here) == "R") dirname(here) else here, how = how)
}
.proj <- .locate_project()
PROJ_DIR <- normalizePath(.proj$dir, winslash = "/", mustWork = FALSE)
if (!dir.exists(PROJ_DIR)) {
  stop("The project folder does not exist:\n  ", PROJ_DIR,
       "\n(found from the ", .proj$how, "). Put the R/ folder inside the ",
       "project folder and source 99_run_all.R from there, or set ",
       "PROJ_DIR_OVERRIDE.", call. = FALSE)
}
message("Project folder (from the ", .proj$how, "): ", PROJ_DIR)

DIR_FPED    <- PROJ_DIR                              # the 4 fped_*.sas7bdat files
DIR_RAW     <- file.path(PROJ_DIR, "data_raw")       # downloaded NHANES .xpt
DIR_DERIVED <- file.path(PROJ_DIR, "derived")
DIR_RES     <- file.path(PROJ_DIR, "results")
DIR_TAB     <- file.path(DIR_RES, "tables")
DIR_FIG     <- file.path(DIR_RES, "figures")
DIR_LOG     <- file.path(DIR_RES, "logs")

for (d in c(DIR_RAW, DIR_DERIVED, DIR_RES, DIR_TAB, DIR_FIG, DIR_LOG)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

## ---- 2. Packages ------------------------------------------------------------
.req <- c("haven", "dplyr", "tidyr", "tibble", "stringr", "purrr", "forcats",
          "survey", "ggplot2", "patchwork", "writexl", "mice", "mitools")

.missing <- .req[!vapply(.req, requireNamespace, logical(1), quietly = TRUE)]
if (length(.missing)) {
  message("Installing missing packages: ", paste(.missing, collapse = ", "))
  install.packages(.missing, repos = "https://cloud.r-project.org")
}

## ragg is optional but worth having: it renders text far better than the base
## device at 600 dpi. It needs compilation on some systems, so a failure here is
## not allowed to stop the run -- save_figure falls back to the base device.
if (!requireNamespace("ragg", quietly = TRUE)) {
  message("Installing ragg (optional, improves text rendering at 600 dpi) ...")
  try(install.packages("ragg", repos = "https://cloud.r-project.org"),
      silent = TRUE)
  if (!requireNamespace("ragg", quietly = TRUE))
    message("  ragg unavailable; using the base PNG device instead.")
}

suppressPackageStartupMessages({
  library(haven); library(dplyr); library(tidyr); library(tibble)
  library(stringr); library(purrr); library(forcats)
  library(survey); library(splines); library(ggplot2); library(writexl)
})

options(survey.lonely.psu = "adjust", stringsAsFactors = FALSE, scipen = 999)
set.seed(20240501)

## ---- 3. Analysis parameters (edit here, not in the model scripts) -----------
PARAMS <- list(
  ## FPED ounce-equivalent -> grams.  USDA Food Patterns: 1/2 oz of nuts = 1 oz-eq,
  ## so 1 oz-eq = 14.175 g and a 1-ounce (28.35 g) "serving" = 2 oz-eq.
  OZEQ_TO_G        = 14.175,

  ## Primary categorical cutpoints, oz-eq/day (0 is its own reference level)
  NUT_CUTS         = c(0, 0.5, 1.0),

  ## Dietary Guidelines anchor: 5 oz-eq/week from nuts/seeds
  DGA_OZEQ_PER_DAY = 5 / 7,

  ## Continuous exposure scaling: report per 0.5 oz-eq/d (~7.1 g/d)
  CONT_SCALE       = 0.5,

  ## Spline knots (weighted percentiles among CONSUMERS only)
  SPLINE_KNOTS_P   = c(0.10, 0.50, 0.90),

  ## Implausible energy intake, kcal/d (sensitivity analysis only)
  KCAL_MIN_M = 800, KCAL_MAX_M = 5000,
  KCAL_MIN_F = 500, KCAL_MAX_F = 3500,

  ## Outcome thresholds
  PHQ_CUT_MAJOR = 10,
  PHQ_CUT_ANY   = 5,
  LOWCOG_PCTILE = 0.25,

  ## Multiple imputation
  MI_M = 20, MI_MAXIT = 10,

  ## Figure output. 600 dpi PNG is the deliverable; a 10 x 8 inch figure at that
  ## resolution is 6000 x 4800 px and several MB, which is expected rather than
  ## a problem. FIG_RAGG uses the ragg device when installed, which renders text
  ## far better than the base device at high dpi. FIG_PDF also writes a vector
  ## copy; set it to FALSE if you only want PNG.
  FIG_DPI = 600, FIG_RAGG = TRUE, FIG_PDF = TRUE,

  ## Post-review analyses (08_revision.R). CP_BOOT is the number of Rao-Wu
  ## subbootstrap replicates for the change-point interval; CP_GRID the number
  ## of candidate change-points searched between the 5th and 95th consumer
  ## percentiles. 200 x 40 x 3 models is a few minutes.
  CP_BOOT = 200, CP_GRID = 40,

  ## Energy per ounce-equivalent, for the energy-matched substitution. USDA:
  ## 1 oz-eq nuts = 1/2 oz (~80-95 kcal); 1 oz-eq meat/poultry/fish = 1 oz
  ## cooked lean (~45-60 kcal); cured meat 1 oz, highly variable. These are
  ## checked against an energy-partition regression in TableR5a.
  KCAL_PER_OZEQ = c(NUTS = 85, MPS_NONCURED = 50, CUREDMEAT = 70),

  ## Propensity-score analysis (09_propensity.R, exploratory). PS_BOOT is the
  ## number of Rao-Wu subbootstrap replicates, each of which re-estimates the
  ## propensity model so the interval reflects that step too. PS_SPLINE_KNOTS
  ## is the number of knots (3, 4 or 5, at Harrell's percentiles) of the
  ## restricted cubic splines for age, income, BMI and energy in the
  ## propensity model. PS_TRUNCATE gives the percentiles at which the
  ## truncated IPTW variant caps the stabilized weights. PS_ADD_DENTITION adds
  ## functional dentition to the propensity model (and restricts to
  ## participants with a dental examination).
  PS_BOOT = 200, PS_SPLINE_KNOTS = 4, PS_TRUNCATE = c(0.01, 0.99),
  PS_ADD_DENTITION = FALSE,

  ## Download NHANES files if not already present in data_raw/
  DOWNLOAD = TRUE
)

## ---- 4. NHANES download / read ---------------------------------------------
## CDC reorganised the NHANES file tree; try current paths first, then legacy.
nh_urls <- function(stem, cycle = NULL) {
  fname <- if (is.null(cycle)) stem else paste0(stem, "_", cycle)
  yr    <- if (is.null(cycle)) "2011" else if (cycle == "G") "2011" else "2013"
  span  <- if (is.null(cycle)) "2011-2012" else if (cycle == "G") "2011-2012" else "2013-2014"
  c(sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%s/DataFiles/%s.xpt", yr, fname),
    sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%s/DataFiles/%s.XPT", yr, fname),
    sprintf("https://wwwn.cdc.gov/Nchs/Nhanes/%s/%s.XPT",  span, fname),
    sprintf("https://wwwn.cdc.gov/Nchs/Nhanes/%s/%s.xpt",  span, fname))
}

#' Download (once) and read one NHANES transport file.
#' @return a tibble with UPPERCASE names and a `cycle` column, or NULL if absent.
read_nhanes <- function(stem, cycle = NULL, required = TRUE) {
  fname <- if (is.null(cycle)) stem else paste0(stem, "_", cycle)
  dest  <- file.path(DIR_RAW, paste0(fname, ".XPT"))

  if (!file.exists(dest) && isTRUE(PARAMS$DOWNLOAD)) {
    for (u in nh_urls(stem, cycle)) {
      ok <- tryCatch({
        utils::download.file(u, dest, mode = "wb", quiet = TRUE); TRUE
      }, error = function(e) FALSE, warning = function(w) FALSE)
      if (ok && file.exists(dest) && file.size(dest) > 2000) break
      if (file.exists(dest)) unlink(dest)
    }
  }

  if (!file.exists(dest)) {
    msg <- paste0("Could not obtain NHANES file: ", fname,
                  "\n  Download manually to: ", DIR_RAW)
    if (required) stop(msg) else { warning(msg); return(NULL) }
  }

  x <- haven::read_xpt(dest)
  names(x) <- toupper(names(x))
  x <- haven::zap_labels(x)
  if (!is.null(cycle)) x$CYCLE <- if (cycle == "G") "2011-2012" else "2013-2014"
  tibble::as_tibble(x)
}

#' Stack the G and H versions of one NHANES component.
read_nhanes_both <- function(stem, required = TRUE) {
  g <- read_nhanes(stem, "G", required)
  h <- read_nhanes(stem, "H", required)
  if (is.null(g) && is.null(h)) return(NULL)
  dplyr::bind_rows(g, h)
}

#' Read one FPED .sas7bdat supplied by the investigator.
read_fped <- function(fname) {
  p <- file.path(DIR_FPED, fname)
  if (!file.exists(p)) stop("FPED file not found: ", p)
  x <- haven::read_sas(p)
  names(x) <- toupper(names(x))
  tibble::as_tibble(haven::zap_labels(x))
}

## ---- 5. Small utilities -----------------------------------------------------

#' Find a column by regex; errors if the match is not unique.
pick_var <- function(df, pattern) {
  hit <- grep(pattern, names(df), value = TRUE, ignore.case = TRUE)
  if (length(hit) == 0) stop("No column matching '", pattern, "'.")
  if (length(hit) > 1)  stop("Ambiguous match for '", pattern, "': ",
                             paste(hit, collapse = ", "))
  hit
}

#' Recode NHANES "refused / don't know" sentinel codes to NA.
na_codes <- function(x, codes) { x[x %in% codes] <- NA; x }

#' Mean of two dietary days; NA (not NaN) when both days are missing.
mean2 <- function(a, b) {
  m <- rowMeans(cbind(a, b), na.rm = TRUE)
  m[is.nan(m)] <- NA_real_
  m
}

#' Weighted quantiles (used for cutpoints and z-score anchors; no SE needed).
wtd_quantile <- function(x, w, probs) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  x <- x[ok]; w <- w[ok]
  if (!length(x)) return(rep(NA_real_, length(probs)))
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  vapply(probs, function(p) x[which(cw >= p)[1]], numeric(1))
}

wtd_mean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  sum(x[ok] * w[ok]) / sum(w[ok])
}

wtd_sd <- function(x, w) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  m <- wtd_mean(x, w)
  sqrt(sum(w[ok] * (x[ok] - m)^2) / sum(w[ok]))
}

#' Tidy a svyglm fit using design degrees of freedom (t, not z).
tidy_svy <- function(fit, exponentiate = FALSE, dfres = NULL) {
  if (is.null(dfres)) dfres <- survey::degf(fit$survey.design)
  s   <- summary(fit)$coefficients
  est <- s[, 1]; se <- s[, 2]
  tq  <- stats::qt(0.975, dfres)
  out <- tibble::tibble(
    term      = rownames(s),
    estimate  = est,
    std.error = se,
    conf.low  = est - tq * se,
    conf.high = est + tq * se,
    statistic = est / se,
    p.value   = 2 * stats::pt(-abs(est / se), dfres),
    df        = dfres
  )
  if (exponentiate) {
    out <- dplyr::mutate(out, dplyr::across(c(estimate, conf.low, conf.high), exp))
  }
  out
}

#' "0.83 (0.71, 0.98)" style formatting.
fmt_ci <- function(est, lo, hi, digits = 2) {
  sprintf(paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"),
          est, lo, hi)
}

fmt_p <- function(p) ifelse(is.na(p), NA_character_,
                            ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

#' Design-based Wald test for a set of terms; NA-safe.
wald_p <- function(fit, terms_formula) {
  out <- tryCatch(survey::regTermTest(fit, terms_formula, method = "Wald"),
                  error = function(e) NULL)
  if (is.null(out)) return(NA_real_)
  as.numeric(out$p)
}

#' E-value (VanderWeele & Ding) for a risk-ratio-scale estimate.
evalue_rr <- function(rr) {
  if (is.na(rr)) return(NA_real_)
  if (rr < 1) rr <- 1 / rr
  rr + sqrt(rr * (rr - 1))
}

#' E-value for a standardised mean difference (approximate RR = exp(0.91 * d)).
evalue_smd <- function(d) evalue_rr(exp(0.91 * abs(d)))

#' NA-safe "any of these indicators is TRUE", as a No/Yes factor.
#'
#' Returns "Yes" if any column is TRUE, "No" if every non-missing column is
#' FALSE, and NA only when the whole row is unobserved. This is the behaviour
#' needed for any NHANES condition built from a screening question plus items
#' that are skipped for people who screen negative: plain `a | b` yields NA for
#' those people, because FALSE | NA is NA in R, which silently deletes everyone
#' WITHOUT the condition from any complete-case analysis and can leave the
#' variable with a single observed level.
any_yes_na <- function(m) {
  m <- as.matrix(m)
  storage.mode(m) <- "logical"
  n_obs   <- rowSums(!is.na(m))
  any_yes <- rowSums(m, na.rm = TRUE) > 0
  factor(ifelse(n_obs == 0, NA_character_, ifelse(any_yes, "Yes", "No")),
         levels = c("No", "Yes"))
}

#' Write a table to CSV and remember it for the combined workbook.
.RESULT_STORE <- new.env(parent = emptyenv())
.RESULT_STORE$tables <- list()
.RESULT_STORE$empty  <- character(0)

#' Write a table to CSV and remember it for the combined workbook.
#' A zero-row table is written anyway (so the run continues and the rest of the
#' output is still produced) but is announced loudly and recorded, because an
#' empty table means an upstream fit failed and that is easy to miss in a long
#' console log.
save_table <- function(df, name) {
  df <- as.data.frame(df)
  utils::write.csv(df, file.path(DIR_TAB, paste0(name, ".csv")), row.names = FALSE)
  .RESULT_STORE$tables[[name]] <- df
  if (nrow(df) == 0L) {
    .RESULT_STORE$empty <- union(.RESULT_STORE$empty, name)
    warning("EMPTY TABLE: ", name, " has no rows. Run diagnose.R to find out why.",
            call. = FALSE, immediate. = TRUE)
    message("  !! wrote  tables/", name, ".csv  WITH NO ROWS")
  } else {
    message("  wrote  tables/", name, ".csv  (", nrow(df), " rows)")
  }
  invisible(df)
}

#' Write a figure to disk.
#'
#' PNG is the deliverable and is written at PARAMS$FIG_DPI (600). At that
#' resolution the default grDevices device renders text poorly on some
#' platforms, so ragg is used when it is installed and the base device is the
#' fallback. PDF is written alongside because it is vector and several journals
#' ask for it; set PARAMS$FIG_PDF to FALSE to skip it.
save_figure <- function(plot, name, width = 7.5, height = 5,
                        dpi = PARAMS$FIG_DPI) {
  png_path <- file.path(DIR_FIG, paste0(name, ".png"))

  wrote <- FALSE
  if (isTRUE(PARAMS$FIG_RAGG) && requireNamespace("ragg", quietly = TRUE)) {
    wrote <- tryCatch({
      ggplot2::ggsave(png_path, plot, width = width, height = height,
                      dpi = dpi, units = "in", bg = "white",
                      device = ragg::agg_png)
      TRUE
    }, error = function(e) FALSE)
  }
  if (!wrote) {
    ggplot2::ggsave(png_path, plot, width = width, height = height,
                    dpi = dpi, units = "in", bg = "white")
  }

  msg <- sprintf("  wrote  figures/%s.png  (%.0f x %.0f px, %.1f MB)", name,
                 width * dpi, height * dpi, file.size(png_path) / 1024^2)

  if (isTRUE(PARAMS$FIG_PDF)) {
    ## cairo_pdf rather than pdf(): the base device uses an 8-bit encoding
    ## and replaces the >=, <= and minus-sign glyphs with dots on Windows.
    pdf_path <- file.path(DIR_FIG, paste0(name, ".pdf"))
    ok <- tryCatch({
      ggplot2::ggsave(pdf_path, plot, width = width, height = height, units = "in",
                      bg = "white", device = grDevices::cairo_pdf)
      TRUE
    }, error = function(e) FALSE)
    if (!ok) ggplot2::ggsave(pdf_path, plot, width = width, height = height,
                             units = "in", bg = "white")
    msg <- paste0(msg, " + .pdf")
  }
  message(msg)
  invisible(plot)
}

## ---- 6. Covariate sets (single source of truth for all model scripts) -------
COVARS <- list(
  m1_dep = c("AGE", "SEX", "RACE", "CYCLE"),
  m1_cog = c("AGE", "SEX", "RACE", "CYCLE", "CFALANG_F"),

  m2_add = c("EDUC", "PIR", "MARITAL", "LIVE_ALONE"),

  m3_add = c("KCAL", "BMI", "SMOKE", "ALCOHOL", "PA_CAT",
             "DIABETES", "HTN", "CVD", "STROKE", "CANCER"),

  m4_add_dep = c("F_TOTAL", "V_TOTAL", "G_WHOLE", "ADD_SUGARS", "ANTIDEP"),
  m4_add_cog = c("F_TOTAL", "V_TOTAL", "G_WHOLE", "ADD_SUGARS", "PHQ9")
)

model_covars <- function(model = c("m1", "m2", "m3", "m4"),
                         outcome_type = c("dep", "cog")) {
  model <- match.arg(model); outcome_type <- match.arg(outcome_type)
  base <- if (outcome_type == "dep") COVARS$m1_dep else COVARS$m1_cog
  if (model == "m1") return(base)
  v <- c(base, COVARS$m2_add)
  if (model == "m2") return(v)
  v <- c(v, COVARS$m3_add)
  if (model == "m3") return(v)
  c(v, if (outcome_type == "dep") COVARS$m4_add_dep else COVARS$m4_add_cog)
}

## ---- 7. Table numbering (single source of truth) ---------------------------
## What each output file is called in the manuscript. 07_tables_publication.R
## titles the Word tables from this, and 06_figures.R uses it for the
## cross-references inside figure legends, so the two cannot disagree. Ten main
## tables is more than most journals accept; move entries to the supplement by
## editing the values here and every title and legend follows.
TABLE_NUMBERING <- c(
  ## main sequence
  Table1_characteristics_depression_sample = "Table 1",
  Table0_primary_results                   = "Table 2",
  Table1c_nutrient_intakes                 = "Table 3",
  Table2_depression_models                 = "Table 4",
  Table3_cognition_models                  = "Table 5",
  Table4_spline_tests                      = "Table 6",
  Table5_effect_modification               = "Table 7",
  Table6_sensitivity_analyses              = "Table 8",
  Table7_substitution_models               = "Table 9",
  Table8_evalues                           = "Table 10",
  ## supplement
  TableS1_sample_flow                        = "Table S1",
  Table1b_characteristics_cognition_sample   = "Table S2",
  TableS2_missingness                        = "Table S3",
  TableS2b_covariate_audit                   = "Table S4",
  TableS2c_prevalence_checks                 = "Table S5",
  TableS2d_model_dimensions                  = "Table S6",
  TableS3_exposure_distribution              = "Table S7",
  TableS4_intake_by_subgroup                 = "Table S8",
  TableS5_nchs_reliability                   = "Table S9",
  TableS6_spline_curve_values                = "Table S10",
  TableS7_measurement_error                  = "Table S11",
  ## post-review (revision) tables. The dentition tables (S12-S15 in v3.1)
  ## were retired in v3.2: dentition is now one row of the sensitivity
  ## analyses (Table 8), so the tables after them moved up four places.
  TableR2a_days_by_category                  = "Table S12",
  TableR2b_days_consumed_models              = "Table S13",
  TableR2c_dose_among_both_day_consumers     = "Table S14",
  TableR3_changepoint                        = "Table S15",
  TableR4_evalues_all_contrasts              = "Table S16",
  TableR5a_kcal_per_ozeq                     = "Table S17",
  TableR5b_substitution_revised              = "Table S18"
)
if (anyDuplicated(TABLE_NUMBERING))
  stop("TABLE_NUMBERING assigns one number to two tables: ",
       paste(TABLE_NUMBERING[duplicated(TABLE_NUMBERING)], collapse = ", "))

#' Manuscript number of a results file, e.g. tab_num("Table5_effect_modification").
tab_num <- function(stem) {
  if (stem %in% names(TABLE_NUMBERING)) TABLE_NUMBERING[[stem]] else stem
}

message("00_setup.R loaded. Project: ", PROJ_DIR)
