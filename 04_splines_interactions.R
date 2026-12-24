## =============================================================================
## 04_splines_interactions.R
## Two-part restricted cubic spline dose-response curves and the pre-specified
## effect-modification tests.
## =============================================================================

## Every script below 99 needs 00_setup.R loaded in the session. Rather than
## just refusing, this finds the file, checks its version, and sources it when
## it matches -- which is the case whenever a script is run on its own, or
## pasted into the console instead of sourced. If it cannot, it says which of
## the two problems it is: a stale copy on disk, or no copy at all.
.NEED <- "SAP-3.2"
if (!identical(if (exists("SETUP_VERSION")) SETUP_VERSION else NA_character_, .NEED)) {
  ## look beside this script first, then in the working directory
  .self <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile, mustWork = FALSE)),
                    error = function(e) character(0))
  .dirs <- unique(c(.self, getwd(), file.path(getwd(), "R")))
  .hit  <- .dirs[file.exists(file.path(.dirs, "00_setup.R"))]
  .ver  <- NA_character_
  if (length(.hit)) {
    .ln  <- grep("^SETUP_VERSION",
                 readLines(file.path(.hit[1], "00_setup.R"), warn = FALSE),
                 value = TRUE)[1]
    ## Pull the quoted version out without a backreference: escaping a
    ## backslash through several layers of tooling is how this line broke once.
    .m <- if (is.na(.ln)) character(0) else regmatches(.ln, regexpr('"[^"]+"', .ln))
    if (length(.m)) .ver <- gsub('"', '', .m)
  }
  if (identical(.ver, .NEED)) {
    message("00_setup.R (", .NEED, ") not loaded in this session; sourcing it from ",
            .hit[1])
    source(file.path(.hit[1], "00_setup.R"))
  } else {
    stop("This script needs 00_setup.R version ", .NEED, ".
",
         "  loaded in this session: ",
         if (exists("SETUP_VERSION")) SETUP_VERSION else "none", "
",
         "  found on disk:          ",
         if (is.na(.ver)) "no 00_setup.R beside this script or in the working directory"
         else paste0(.ver, "  (stale -- copy the current R/ folder across)"), "
",
         "  then run:               source(\"00_setup.R\")", call. = FALSE)
  }
}

message("\n=== 04_splines_interactions.R ===")

d     <- readRDS(file.path(DIR_DERIVED, "analytic.rds"))
DERIV <- readRDS(file.path(DIR_DERIVED, "derivation_params.rds"))
d$NUTS_SCALED <- d$NUTS_OZEQ / PARAMS$CONT_SCALE

for (ot in c("dep", "cog")) {
  vars <- intersect(model_covars("m3", ot), names(d))
  d[[paste0("CC_", ot, "_m3")]] <-
    d[[if (ot == "dep") "IN_DEP" else "IN_COG"]] &
    stats::complete.cases(as.data.frame(d)[, vars, drop = FALSE])
}

des_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WT_2DAY,
                     data = d, nest = TRUE)
des_dep <- subset(des_all, CC_dep_m3)
des_cog <- subset(des_all, CC_cog_m3)

## =============================================================================
## 1. Dose-response
## =============================================================================
## Model:  y ~ NUTS_ANY + RCS1 + RCS2 + covariates
## NUTS_ANY carries the discrete jump from non-consumption to consumption; the
## spline describes the gradient among consumers. Every contrast below is
## against non-consumers (NUTS_ANY = 0, RCS = 0), which is the reference the
## categorical analysis also uses.

spline_fit <- function(des, outcome, ot, family) {
  covars <- intersect(model_covars("m3", ot), names(d))
  f <- stats::reformulate(c("NUTS_ANY", "RCS1", "RCS2", covars), response = outcome)
  survey::svyglm(f, design = des, family = get_family_local(family))
}

get_family_local <- function(f) switch(f,
  gaussian      = stats::gaussian(),
  quasibinomial = stats::quasibinomial(),
  stop("unknown family: ", f))

## Rebuild the spline basis function so the grid uses the same knots as the data
rcs_basis <- function(x, knots) {
  kn <- sort(knots); k <- length(kn)
  cub <- function(u) pmax(u, 0)^3
  den <- (kn[k] - kn[1])^2
  out <- matrix(NA_real_, nrow = length(x), ncol = k - 1)
  out[, 1] <- x
  for (j in seq_len(k - 2)) {
    out[, j + 1] <- (cub(x - kn[j])
                     - cub(x - kn[k - 1]) * (kn[k]     - kn[j]) / (kn[k] - kn[k - 1])
                     + cub(x - kn[k])     * (kn[k - 1] - kn[j]) / (kn[k] - kn[k - 1])) / den
  }
  out
}

spline_curve <- function(fit, knots, xmax, exponentiate) {
  cf <- coef(fit); V <- stats::vcov(fit)
  need <- c("NUTS_ANY", "RCS1", "RCS2")
  if (!all(need %in% names(cf))) return(NULL)
  b <- cf[need]; Vb <- V[need, need, drop = FALSE]
  dfres <- survey::degf(fit$survey.design)

  xg <- seq(min(knots), xmax, length.out = 120)
  B  <- rcs_basis(xg, knots)
  ## contrast vector at x, relative to a non-consumer: (1, RCS1(x), RCS2(x))
  Cm <- cbind(1, B[, 1], B[, 2])

  est <- as.vector(Cm %*% b)
  se  <- sqrt(rowSums((Cm %*% Vb) * Cm))
  tq  <- stats::qt(0.975, dfres)

  out <- tibble::tibble(x_ozeq = xg, x_g = xg * PARAMS$OZEQ_TO_G,
                        est = est, lo = est - tq * se, hi = est + tq * se)
  if (exponentiate) out <- dplyr::mutate(out, dplyr::across(c(est, lo, hi), exp))
  out
}

SPLINE_SPECS <- tibble::tribble(
  ~outcome,    ~ot,   ~family,         ~expo, ~label,                        ~ylab,
  "DEP_MAJOR", "dep", "quasibinomial", TRUE,  "PHQ-9 >= 10",                 "Odds ratio vs non-consumers",
  "PHQ9",      "dep", "gaussian",      FALSE, "PHQ-9 score",                 "Difference in PHQ-9 points",
  "Z_GLOBAL",  "cog", "gaussian",      FALSE, "Global cognition z-score",    "Difference in SD units",
  "Z_DSST",    "cog", "gaussian",      FALSE, "Digit Symbol z-score",        "Difference in SD units"
)

knots <- DERIV$knots
cons  <- d$IN_DEP & !is.na(d$NUTS_OZEQ) & d$NUTS_OZEQ > 0
xmax  <- wtd_quantile(d$NUTS_OZEQ[which(cons)], d$WT_2DAY[which(cons)], 0.95)
xmax  <- max(xmax, max(knots) * 1.05, na.rm = TRUE)

## safe single-value lookup from a tidy_svy table
gv <- function(tt, term, col) {
  v <- tt[[col]][tt$term == term]
  if (!length(v)) NA_real_ else v[1]
}

spline_rows <- list(); nonlin_rows <- list(); spline_err <- list()

for (i in seq_len(nrow(SPLINE_SPECS))) {
  s   <- SPLINE_SPECS[i, ]
  des <- if (s$ot == "dep") des_dep else des_cog
  fit <- tryCatch(spline_fit(des, s$outcome, s$ot, s$family),
                  error = function(e) {
                    message("  ! spline ", s$outcome, ": ", conditionMessage(e))
                    spline_err[[length(spline_err) + 1]] <<- tibble::tibble(
                      Outcome = s$label, Problem = conditionMessage(e))
                    NULL
                  })
  if (is.null(fit)) next

  cur <- spline_curve(fit, knots, xmax, s$expo)
  if (!is.null(cur)) {
    cur$Outcome <- s$label; cur$ylab <- s$ylab
    spline_rows[[length(spline_rows) + 1]] <- cur
  }

  tt <- tidy_svy(fit, exponentiate = s$expo)
  nonlin_rows[[length(nonlin_rows) + 1]] <- tibble::tibble(
    Outcome      = s$label,
    Any_vs_none  = fmt_ci(gv(tt, "NUTS_ANY", "estimate"),
                          gv(tt, "NUTS_ANY", "conf.low"),
                          gv(tt, "NUTS_ANY", "conf.high"), 3),
    p_any        = fmt_p(gv(tt, "NUTS_ANY", "p.value")),
    p_overall    = fmt_p(wald_p(fit, ~ NUTS_ANY + RCS1 + RCS2)),
    p_nonlinear  = fmt_p(wald_p(fit, ~ RCS2)),
    n            = nrow(fit$survey.design$variables),
    df           = survey::degf(fit$survey.design))
}

nonlin_tab <- dplyr::bind_rows(nonlin_rows)

if (!nrow(nonlin_tab)) {
  ## Every spline fit failed. Put the reasons where they will be seen instead
  ## of writing a header-only CSV and leaving the cause in the scrollback.
  message("  !! no spline model fitted. Reasons:")
  if (length(spline_err)) {
    err <- dplyr::bind_rows(spline_err)
    for (i in seq_len(nrow(err))) message("     ", err$Outcome[i], ": ", err$Problem[i])
    save_table(err, "Table4_spline_tests_FAILED")
  }
  message("  !! knots (oz-eq/d): ", paste(round(knots, 4), collapse = ", "))
  if (length(unique(round(knots, 8))) < 3) {
    message("  !! the knots are not distinct, so the basis is rank-deficient.")
    message("  !! widen PARAMS$SPLINE_KNOTS_P, e.g. c(0.05, 0.50, 0.95).")
  }
  message("  !! run diagnose.R for the full picture.")
}

save_table(nonlin_tab, "Table4_spline_tests")

curves <- dplyr::bind_rows(spline_rows)
if (nrow(curves)) {
  save_table(curves, "TableS6_spline_curve_values")
  ## Plotting lives in 06_figures.R so that every figure in the manuscript is
  ## produced by one script with one theme. This file only fits and tabulates.
  saveRDS(list(curves = curves, knots = knots, xmax = xmax),
          file.path(DIR_DERIVED, "spline_curves.rds"))
}

## =============================================================================
## 2. Effect modification
## =============================================================================
message("Testing pre-specified effect modification ...")

MODIFIERS_DEP <- c("SEX", "AGE_CAT", "RACE", "EDUC", "OBESE", "DIABETES")
MODIFIERS_COG <- c(MODIFIERS_DEP, "DEP_MAJOR_F")

d$DEP_MAJOR_F <- factor(ifelse(is.na(d$DEP_MAJOR), NA,
                               ifelse(d$DEP_MAJOR == 1, "Yes", "No")),
                        levels = c("No", "Yes"))
des_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WT_2DAY,
                     data = d, nest = TRUE)
des_dep <- subset(des_all, CC_dep_m3)
des_cog <- subset(des_all, CC_cog_m3)

interaction_row <- function(des, outcome, ot, family, label, modifier) {
  covars <- setdiff(intersect(model_covars("m3", ot), names(d)), modifier)
  f <- stats::reformulate(c(paste0("NUTS_SCALED * ", modifier), covars),
                          response = outcome)
  fit <- tryCatch(survey::svyglm(f, design = des,
                                 family = get_family_local(family)),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  p_int <- wald_p(fit, stats::as.formula(paste0("~ NUTS_SCALED:", modifier)))

  ## SAP section 8.3. An interaction adds one parameter per non-reference level
  ## of the modifier to a Model 3 that is already tight against 32 design df.
  ## For a four-level modifier that is three more, which puts the cognition
  ## models at the limit. Flag it on the row rather than discovering it later.
  n_par <- length(stats::coef(fit))
  dfres <- survey::degf(fit$survey.design)
  dflag <- if (n_par >= dfres) "CI anti-conservative: parameters >= design df"
           else if (n_par > 0.6 * dfres) "tight"
           else "ok"
  if (dflag != "ok")
    message(sprintf("  . %s x %s: %d parameters vs %d design df (%s)",
                    label, modifier, n_par, dfres, dflag))

  ## stratified estimates, whatever the interaction p-value says
  lv <- levels(des$variables[[modifier]])
  strat <- purrr::map_dfr(lv, function(l) {
    sd_ <- tryCatch(eval(bquote(subset(des, .(as.name(modifier)) == .(l)))),
                    error = function(e) NULL)
    if (is.null(sd_) || nrow(sd_$variables) < 30) return(NULL)

    ## A covariate that does not vary within the stratum (every non-Hispanic
    ## Black participant tested in English, say) gives a factor with one
    ## observed level, which model.matrix refuses. A constant column is
    ## absorbed by the intercept, so dropping it changes nothing about the
    ## model; it is recorded on the row. A fit that still fails is recorded
    ## with its reason rather than silently leaving the stratum out of Table 5
    ## and Figure 5, which is what happened in an earlier version.
    varies <- vapply(covars, function(v) {
      x <- sd_$variables[[v]]; x <- x[!is.na(x)]
      length(unique(x)) >= 2
    }, logical(1))
    dropped <- covars[!varies]
    fs <- tryCatch(survey::svyglm(
      stats::reformulate(c("NUTS_SCALED", covars[varies]), response = outcome),
      design = sd_, family = get_family_local(family)), error = function(e) e)
    row <- tibble::tibble(Outcome = label, Modifier = modifier, Level = l,
                          n = nrow(sd_$variables),
                          Estimate = NA_real_, CI = "", p = "",
                          raw_est = NA_real_, raw_lo = NA_real_, raw_hi = NA_real_,
                          Exponentiated = (family == "quasibinomial"),
                          dropped_covariates = paste(dropped, collapse = ", "))
    if (inherits(fs, "error")) {
      message("  ! ", label, " x ", modifier, " = ", l, ": stratum fit failed: ",
              conditionMessage(fs))
      row$CI <- paste0("fit failed: ", conditionMessage(fs))
      return(row)
    }
    tt <- tidy_svy(fs, exponentiate = (family == "quasibinomial"))
    tt <- tt[tt$term == "NUTS_SCALED", ]
    if (!nrow(tt)) { row$CI <- "fit failed: exposure term absent"; return(row) }
    row$Estimate <- round(tt$estimate, 3)
    row$CI       <- fmt_ci(tt$estimate, tt$conf.low, tt$conf.high, 3)
    row$p        <- fmt_p(tt$p.value)
    row$raw_est  <- tt$estimate; row$raw_lo <- tt$conf.low; row$raw_hi <- tt$conf.high
    row
  })
  if (!nrow(strat)) return(NULL)
  strat$n_parameters   <- n_par
  strat$design_df      <- dfres
  strat$df_flag        <- dflag
  strat$p_interaction <- c(fmt_p(p_int), rep("", nrow(strat) - 1))
  strat$raw_p_int     <- c(p_int, rep(NA_real_, nrow(strat) - 1))
  strat
}

int_specs <- dplyr::bind_rows(
  tibble::tibble(outcome = "DEP_MAJOR", ot = "dep", family = "quasibinomial",
                 label = "PHQ-9 >= 10 (OR per 0.5 oz-eq/d)",
                 modifier = MODIFIERS_DEP),
  tibble::tibble(outcome = "Z_GLOBAL", ot = "cog", family = "gaussian",
                 label = "Global cognition z (SD per 0.5 oz-eq/d)",
                 modifier = MODIFIERS_COG))

int_tab <- purrr::pmap_dfr(int_specs, function(outcome, ot, family, label, modifier) {
  des <- if (ot == "dep") des_dep else des_cog
  interaction_row(des, outcome, ot, family, label, modifier)
})

if (nrow(int_tab)) {
  ix <- which(!is.na(int_tab$raw_p_int))
  int_tab$p_interaction_FDR <- ""
  int_tab$p_interaction_FDR[ix] <-
    fmt_p(stats::p.adjust(int_tab$raw_p_int[ix], method = "BH"))
  int_tab$raw_p_int <- NULL
  saveRDS(int_tab, file.path(DIR_DERIVED, "effect_modification.rds"))
  save_table(dplyr::select(int_tab, -raw_est, -raw_lo, -raw_hi, -Exponentiated),
             "Table5_effect_modification")
}

message("04_splines_interactions.R complete.")
