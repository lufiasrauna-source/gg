## =============================================================================
## 05_sensitivity.R
## Pre-specified sensitivity analyses, isocaloric substitution models, and
## E-values for the two primary associations.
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

message("\n=== 05_sensitivity.R ===")

d     <- readRDS(file.path(DIR_DERIVED, "analytic.rds"))
DERIV <- readRDS(file.path(DIR_DERIVED, "derivation_params.rds"))

d$NUTS_SCALED    <- d$NUTS_OZEQ    / PARAMS$CONT_SCALE
d$NUTS_SCALED_D1 <- d$NUTS_OZEQ_D1 / PARAMS$CONT_SCALE
d$NUTS_DENS_S    <- d$NUTS_DENS    / PARAMS$CONT_SCALE   # per 0.5 oz-eq/1000 kcal
d$PF_MPS_TOTAL_S <- d$PF_MPS_TOTAL / PARAMS$CONT_SCALE
d$PF_CUREDMEAT_S <- d$PF_CUREDMEAT / PARAMS$CONT_SCALE

for (ot in c("dep", "cog")) {
  vars <- intersect(model_covars("m3", ot), names(d))
  cc   <- stats::complete.cases(as.data.frame(d)[, vars, drop = FALSE])
  base_flag    <- if (ot == "dep") d$IN_DEP    else d$IN_COG
  base_flag_d1 <- if (ot == "dep") d$IN_DEP_D1 else d$IN_COG_D1
  d[[paste0("CC_", ot, "_m3")]]    <- base_flag    & cc
  d[[paste0("CC_", ot, "_m3_d1")]] <- base_flag_d1 & cc
}

## Functional dentition (>= 20 natural teeth) comes from the NHANES oral health
## examination, read in 01. It is missing for participants without a complete
## dental examination, so its sensitivity row uses a slightly smaller sample.
DENT_OK <- "DENT_FUNC" %in% names(d) && any(!is.na(d$DENT_FUNC))

get_fam <- function(f) switch(f, gaussian = stats::gaussian(),
                              quasibinomial = stats::quasibinomial(),
                              quasipoisson  = stats::quasipoisson(),
                              stop("unknown family"))

mk_des <- function(data, weight) {
  svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
            weights = stats::as.formula(paste0("~", weight)),
            data = data, nest = TRUE)
}

## The two primary contrasts, re-estimated under every sensitivity condition.
PRIMARY <- tibble::tribble(
  ~outcome,    ~ot,   ~family,         ~expo, ~label,
  "DEP_MAJOR", "dep", "quasibinomial", TRUE,  "PHQ-9 >= 10 (OR per 0.5 oz-eq/d)",
  "Z_GLOBAL",  "cog", "gaussian",      FALSE, "Global cognition z (SD per 0.5 oz-eq/d)"
)

#' Re-estimate the primary contrast for one outcome family under one scenario.
#' @param des_fun function(ot) returning the survey design for that outcome family
sens_scenario <- function(scenario, des_fun, exposure = "NUTS_SCALED",
                          extra_covars = character(0),
                          drop_covars = character(0),
                          keep_ot = c("dep", "cog")) {
  purrr::pmap_dfr(PRIMARY, function(outcome, ot, family, expo, label) {
    if (!ot %in% keep_ot) return(NULL)
    des <- tryCatch(des_fun(ot), error = function(e) NULL)
    if (is.null(des)) return(NULL)
    covars <- setdiff(intersect(model_covars("m3", ot), names(des$variables)),
                      drop_covars)
    covars <- unique(c(covars, extra_covars))
    fit <- tryCatch(survey::svyglm(
      stats::reformulate(c(exposure, covars), response = outcome),
      design = des, family = get_fam(family)), error = function(e) NULL)
    if (is.null(fit)) { message("  ! ", scenario, " / ", outcome); return(NULL) }
    tt <- tidy_svy(fit, exponentiate = expo)
    tt <- tt[tt$term == exposure, ]
    if (!nrow(tt)) return(NULL)

    ## SAP section 6.1: the sandwich variance has rank at most the design df,
    ## so a model at or above that count returns intervals that are too narrow
    ## without any warning. Model 4 is knowingly over budget; recording the
    ## count on every row means the flag travels with the estimate into
    ## Table 6 rather than living only in the analyst's memory.
    n_par <- length(stats::coef(fit))
    dfres <- survey::degf(fit$survey.design)
    flag  <- if (n_par >= dfres) "CI anti-conservative: parameters >= design df"
             else if (n_par > 0.6 * dfres) "tight"
             else "ok"

    tibble::tibble(Scenario = scenario, Outcome = label,
                   n = nrow(fit$survey.design$variables),
                   df = dfres,
                   n_parameters = n_par,
                   df_flag = flag,
                   Estimate = round(tt$estimate, 3),
                   CI = fmt_ci(tt$estimate, tt$conf.low, tt$conf.high, 3),
                   p = fmt_p(tt$p.value),
                   raw_est = tt$estimate, raw_lo = tt$conf.low, raw_hi = tt$conf.high)
  })
}

## ---- Residual-method exposure (needs a fitted energy model first) ----------
des2 <- mk_des(d, "WT_2DAY")
res_fit <- tryCatch(survey::svyglm(NUTS_OZEQ ~ KCAL, design = subset(des2, CC_dep_m3)),
                    error = function(e) NULL)
if (!is.null(res_fit)) {
  b <- coef(res_fit)
  pred <- b[1] + b[2] * d$KCAL
  d$NUTS_RESID_S <- ((d$NUTS_OZEQ - pred) +
                       wtd_mean(d$NUTS_OZEQ[d$IN_DEP], d$WT_2DAY[d$IN_DEP])) /
                    PARAMS$CONT_SCALE
} else {
  d$NUTS_RESID_S <- NA_real_
}

des2 <- mk_des(d, "WT_2DAY")
des1 <- mk_des(d, "WT_DAY1")

cc_main <- function(ot) if (ot == "dep") subset(des2, CC_dep_m3) else subset(des2, CC_cog_m3)
cc_d1   <- function(ot) if (ot == "dep") subset(des1, CC_dep_m3_d1) else subset(des1, CC_cog_m3_d1)

## ---- Run the scenarios ------------------------------------------------------
sens_tab <- dplyr::bind_rows(

  sens_scenario("Main analysis (Model 3, 2-day mean)", cc_main),

  sens_scenario("Day-1 recall only (WTDRD1/2)", cc_d1, exposure = "NUTS_SCALED_D1"),

  sens_scenario("Exclude implausible energy reporters",
                function(ot) if (ot == "dep") subset(des2, CC_dep_m3 & !KCAL_IMPLAUSIBLE)
                             else             subset(des2, CC_cog_m3 & !KCAL_IMPLAUSIBLE)),

  sens_scenario("Exclude self-reported stroke",
                function(ot) if (ot == "dep") subset(des2, CC_dep_m3 & STROKE == "No")
                             else             subset(des2, CC_cog_m3 & STROKE == "No"),
                drop_covars = "STROKE"),

  sens_scenario("Exclude antidepressant users",
                function(ot) subset(des2, CC_dep_m3 & ANTIDEP == "No"),
                keep_ot = "dep"),

  sens_scenario("Cognitive testing in English only",
                function(ot) subset(des2, CC_cog_m3 & CFALANG_F == "English"),
                drop_covars = "CFALANG_F", keep_ot = "cog"),

  sens_scenario("Energy adjustment: nutrient density", cc_main,
                exposure = "NUTS_DENS_S"),

  sens_scenario("Energy adjustment: residual method", cc_main,
                exposure = "NUTS_RESID_S", drop_covars = "KCAL"),

  sens_scenario("Model 4: + diet pattern and antidepressants", cc_main,
                extra_covars = intersect(COVARS$m4_add_dep, names(d)),
                keep_ot = "dep"),

  sens_scenario("Model 4: + diet pattern and PHQ-9", cc_main,
                extra_covars = intersect(COVARS$m4_add_cog, names(d)),
                keep_ot = "cog"),

  ## SAP 8.7 item 11. ALCOHOL is collapsed to three levels for the primary
  ## models to fit the design df budget, which pools lifetime abstainers with
  ## former drinkers. Former drinkers include people who stopped because they
  ## were ill, so pooling them can drag the reference group's health downward.
  ## This scenario re-fits with the four-level version to show whether that
  ## compromise moved the estimate.
  sens_scenario("Never and former drinkers separated", cc_main,
                drop_covars = "ALCOHOL", extra_covars = "ALCOHOL_FULL"),

  ## Dentition governs who can chew nuts and is associated with cognition, so
  ## it is a plausible confounder; it may also partly follow from cognitive
  ## decline. The original DAG named it and deferred it as a check, and it is
  ## reported here as one row rather than added to Model 3, where it would
  ## put the categorical cognition model at 32 parameters on 32 design df.
  ## The table footnote gives Model 3 in the same participants without the
  ## dentition term, so the reader can separate the covariate from the change
  ## of sample (computed below).
  if (DENT_OK) sens_scenario(
    "Additional adjustment for functional dentition",
    function(ot) if (ot == "dep") subset(des2, CC_dep_m3 & !is.na(DENT_FUNC))
                 else             subset(des2, CC_cog_m3 & !is.na(DENT_FUNC)),
    extra_covars = "DENT_FUNC"),
  sens_scenario("Model 1 (age, sex, race, cycle only)", cc_main,
                drop_covars = c(COVARS$m2_add, COVARS$m3_add))
)

## ---- Dentition: what the single row needs beside it ------------------------
## The row above changes two things at once: one covariate and the sample (the
## dental examination is missing for some participants). The footnote to the
## sensitivity table separates them by giving Model 3 in the same participants
## without the dentition term. The consumer vs non-consumer contrast and the
## interaction with dentition are kept here too, for the sentence in the
## Results; they are written to a working table, not a manuscript table.
if (DENT_OK) {
  message("Dentition: same-participant comparison ...")
  dent_detail <- purrr::pmap_dfr(PRIMARY, function(outcome, ot, family, expo, label) {
    des <- if (ot == "dep") subset(des2, CC_dep_m3 & !is.na(DENT_FUNC))
           else             subset(des2, CC_cog_m3 & !is.na(DENT_FUNC))
    covars <- intersect(model_covars("m3", ot), names(d))
    fam <- get_fam(family)
    est <- function(terms, term) {
      fit <- tryCatch(survey::svyglm(stats::reformulate(c(terms, covars), response = outcome),
                                     design = des, family = fam), error = function(e) NULL)
      if (is.null(fit)) return(c(NA_real_, NA_real_, NA_real_))
      tt <- tidy_svy(fit, exponentiate = expo)
      tt <- tt[tt$term == term, ]
      if (!nrow(tt)) c(NA_real_, NA_real_, NA_real_) else c(tt$estimate, tt$conf.low, tt$conf.high)
    }
    p_int <- function(main) {
      fit <- tryCatch(survey::svyglm(
        stats::reformulate(c(paste0(main, " * DENT_FUNC"), covars), response = outcome),
        design = des, family = fam), error = function(e) NULL)
      if (is.null(fit)) NA_real_
      else wald_p(fit, stats::as.formula(paste0("~ ", main, ":DENT_FUNC")))
    }
    rows <- list(
      c("Per 0.5 oz-eq/d", "Model 3, same participants", est("NUTS_SCALED", "NUTS_SCALED")),
      c("Per 0.5 oz-eq/d", "Model 3 + functional dentition",
        est(c("NUTS_SCALED", "DENT_FUNC"), "NUTS_SCALED")),
      c("Any vs none", "Model 3, same participants", est("NUTS_ANY", "NUTS_ANY")),
      c("Any vs none", "Model 3 + functional dentition",
        est(c("NUTS_ANY", "DENT_FUNC"), "NUTS_ANY")))
    out <- tibble::tibble(
      Outcome  = label,
      Contrast = vapply(rows, `[`, character(1), 1),
      Model    = vapply(rows, `[`, character(1), 2),
      raw_est  = as.numeric(vapply(rows, `[`, character(1), 3)),
      raw_lo   = as.numeric(vapply(rows, `[`, character(1), 4)),
      raw_hi   = as.numeric(vapply(rows, `[`, character(1), 5)),
      n        = nrow(des$variables))
    out$Estimate <- fmt_ci(out$raw_est, out$raw_lo, out$raw_hi, 3)
    pi <- c("Per 0.5 oz-eq/d" = p_int("NUTS_SCALED"), "Any vs none" = p_int("NUTS_ANY"))
    out$P_interaction_dentition <- fmt_p(unname(pi[out$Contrast]))
    out
  })
  saveRDS(dent_detail, file.path(DIR_DERIVED, "dentition_detail.rds"))
  save_table(dent_detail |>
               dplyr::mutate(Scale = ifelse(grepl("OR", Outcome), "Odds ratio", "Difference, SD"),
                             Outcome = sub(" \\(.*\\)$", "", Outcome)) |>
               dplyr::select(Outcome, Scale, Contrast, Model, Estimate, n,
                             P_interaction_dentition),
             "Working_dentition_detail")
}

## =============================================================================
## Regression calibration for within-person variation in 24-h recalls
## =============================================================================
## Two recalls estimate usual intake with large within-person error, which
## attenuates the coefficient toward the null. The attenuation factor is
##   lambda = var_between / (var_between + var_within / 2)
## and beta_corrected = beta_observed / lambda.
##
## This is an APPROXIMATION: it assumes additive error on the observed scale and
## ignores the uncertainty in lambda, so the corrected interval is too narrow.
## The reference method for episodically consumed foods is the NCI two-part
## model (SAS macros MIXTRAN / DISTRIB). Use that if usual-intake estimates are
## needed for the primary analysis rather than as a check on attenuation.
message("Computing the regression-calibration attenuation factor ...")

ix <- which(d$IN_DEP & !is.na(d$D1_PF_NUTSDS) & !is.na(d$D2_PF_NUTSDS))
x1 <- d$D1_PF_NUTSDS[ix]; x2 <- d$D2_PF_NUTSDS[ix]; wv <- d$WT_2DAY[ix]
var_within  <- wtd_mean((x1 - x2)^2, wv) / 2
var_day     <- wtd_sd(c(x1, x2), c(wv, wv))^2
var_between <- max(var_day - var_within, 1e-8)
lambda      <- var_between / (var_between + var_within / 2)

## ifelse() evaluates log() on the cognition row too, where the lower limit is
## negative; the NaN it makes is never used, so its warning is suppressed.
calib <- suppressWarnings(sens_tab |>
  dplyr::filter(Scenario == "Main analysis (Model 3, 2-day mean)") |>
  dplyr::mutate(
    is_or   = grepl("OR", Outcome),
    lp      = ifelse(is_or, log(raw_est), raw_est),
    lplo    = ifelse(is_or, log(raw_lo),  raw_lo),
    lphi    = ifelse(is_or, log(raw_hi),  raw_hi),
    raw_est = ifelse(is_or, exp(lp   / lambda), lp   / lambda),
    raw_lo  = ifelse(is_or, exp(lplo / lambda), lplo / lambda),
    raw_hi  = ifelse(is_or, exp(lphi / lambda), lphi / lambda),
    Scenario = sprintf("Regression calibration, APPROXIMATE (lambda = %.3f)", lambda),
    Estimate = round(raw_est, 3),
    CI       = fmt_ci(raw_est, raw_lo, raw_hi, 3),
    p        = "see main analysis") |>
  dplyr::select(-is_or, -lp, -lplo, -lphi))

sens_tab <- dplyr::bind_rows(sens_tab, calib)

save_table(tibble::tibble(
  Quantity = c("Within-person variance of daily nuts/seeds (oz-eq^2)",
               "Between-person variance (oz-eq^2)",
               "Attenuation factor lambda for a 2-day mean",
               "Implied inflation of the true coefficient (1/lambda)"),
  Value = round(c(var_within, var_between, lambda, 1 / lambda), 4)),
  "TableS7_measurement_error")

## =============================================================================
## Multiple imputation of covariates
## =============================================================================
message("Multiple imputation (m = ", PARAMS$MI_M, ") ...")

mi_vars <- intersect(unique(c("SDMVPSU", "SDMVSTRA", "WT_2DAY", "IN_DEP", "IN_COG",
                              "NUTS_SCALED", "DEP_MAJOR", "Z_GLOBAL",
                              model_covars("m3", "dep"),
                              model_covars("m3", "cog"))), names(d))
dmi <- as.data.frame(d[d$IN_DEP | d$IN_COG, mi_vars])

mi_res <- tryCatch({
  pm      <- mice::make.predictorMatrix(dmi)
  meth    <- mice::make.method(dmi)
  no_pred <- intersect(c("IN_DEP", "IN_COG"), colnames(pm))
  pm[, no_pred] <- 0
  pm[no_pred, ] <- 0
  meth[no_pred] <- ""
  ## design variables inform the imputation model but are never imputed
  for (v in intersect(c("SDMVPSU", "SDMVSTRA", "WT_2DAY"), names(meth))) meth[v] <- ""

  imp  <- mice::mice(dmi, m = PARAMS$MI_M, maxit = PARAMS$MI_MAXIT,
                     predictorMatrix = pm, method = meth,
                     printFlag = FALSE, seed = 20240501)
  impl <- mitools::imputationList(
    lapply(seq_len(PARAMS$MI_M), function(i) mice::complete(imp, i)))
  desMI <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WT_2DAY,
                     data = impl, nest = TRUE)

  purrr::pmap_dfr(PRIMARY, function(outcome, ot, family, expo, label) {
    sub <- if (ot == "dep") subset(desMI, IN_DEP) else subset(desMI, IN_COG)
    f   <- stats::reformulate(c("NUTS_SCALED",
                                intersect(model_covars("m3", ot), mi_vars)),
                              response = outcome)
    fam  <- get_fam(family)
    fits <- with(sub, survey::svyglm(f, family = fam))
    mic  <- mitools::MIcombine(fits)
    sm   <- summary(mic)
    k    <- which(rownames(sm) == "NUTS_SCALED")
    if (!length(k)) return(NULL)
    est <- sm[k, 1]; lo <- sm[k, 3]; hi <- sm[k, 4]
    ## Wald P on Rubin's degrees of freedom for this coefficient
    kk  <- which(names(stats::coef(mic)) == "NUTS_SCALED")
    pv  <- 2 * stats::pt(-abs(stats::coef(mic)[kk] / sqrt(diag(stats::vcov(mic)))[kk]),
                         df = mic$df[kk])
    if (expo) { est <- exp(est); lo <- exp(lo); hi <- exp(hi) }
    ## n is the analytic sample of this outcome (the imputation itself ran on
    ## everyone eligible for either outcome)
    tibble::tibble(Scenario = "Multiple imputation of covariates",
                   Outcome = label,
                   n = if (ot == "dep") sum(dmi$IN_DEP %in% TRUE) else sum(dmi$IN_COG %in% TRUE),
                   df = NA_real_,
                   Estimate = round(est, 3), CI = fmt_ci(est, lo, hi, 3),
                   p = fmt_p(pv), raw_est = est, raw_lo = lo, raw_hi = hi)
  })
}, error = function(e) {
  message("  ! multiple imputation failed: ", conditionMessage(e))
  NULL
})

if (!is.null(mi_res)) sens_tab <- dplyr::bind_rows(sens_tab, mi_res)

save_table(dplyr::select(sens_tab, -raw_est, -raw_lo, -raw_hi),
           "Table6_sensitivity_analyses")

## Numeric version, for 06_figures.R
saveRDS(sens_tab, file.path(DIR_DERIVED, "sensitivity_numeric.rds"))

## =============================================================================
## Isocaloric substitution
## =============================================================================
## Nuts and the comparison protein food are entered simultaneously with total
## energy held constant; the contrast beta_nuts - beta_comparison estimates
## replacing 0.5 oz-eq/d of the comparison food with nuts and seeds.
message("Fitting substitution models ...")

subst <- purrr::pmap_dfr(PRIMARY, function(outcome, ot, family, expo, label) {
  des    <- cc_main(ot)
  covars <- intersect(model_covars("m3", ot), names(d))
  terms_ <- c("NUTS_SCALED", "PF_MPS_TOTAL_S", "PF_CUREDMEAT_S", covars)
  fit <- tryCatch(survey::svyglm(stats::reformulate(terms_, response = outcome),
                                 design = des, family = get_fam(family)),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  dfres <- survey::degf(fit$survey.design)

  one <- function(comp, comp_label) {
    cl <- stats::setNames(rep(0, length(coef(fit))), names(coef(fit)))
    if (!comp %in% names(cl)) return(NULL)
    cl["NUTS_SCALED"] <- 1; cl[comp] <- -1
    ct <- tryCatch(survey::svycontrast(fit, list(sub = cl)), error = function(e) NULL)
    if (is.null(ct)) return(NULL)
    e0 <- as.numeric(coef(ct)); s <- as.numeric(survey::SE(ct))
    tq <- stats::qt(0.975, dfres)
    lo <- e0 - tq * s; hi <- e0 + tq * s
    pv <- 2 * stats::pt(-abs(e0 / s), dfres)
    if (expo) { e1 <- exp(e0); lo <- exp(lo); hi <- exp(hi) } else e1 <- e0
    tibble::tibble(Outcome = label, Substitution = comp_label,
                   Estimate = round(e1, 3), CI = fmt_ci(e1, lo, hi, 3),
                   p = fmt_p(pv), n = nrow(des$variables), df = dfres,
                   Exponentiated = expo,
                   raw_est = e1, raw_lo = lo, raw_hi = hi)
  }
  dplyr::bind_rows(
    one("PF_MPS_TOTAL_S", "0.5 oz-eq/d meat, poultry & seafood -> nuts/seeds"),
    one("PF_CUREDMEAT_S", "0.5 oz-eq/d cured meat -> nuts/seeds"))
})

if (nrow(subst)) {
  save_table(dplyr::select(subst, -raw_est, -raw_lo, -raw_hi, -Exponentiated),
             "Table7_substitution_models")
  ## Numeric version for 06_figures.R. Every other figure reads a saved numeric
  ## object rather than parsing an already-formatted CI string back into
  ## numbers, and this one should not be the exception.
  saveRDS(subst, file.path(DIR_DERIVED, "substitution_numeric.rds"))
}

## =============================================================================
## E-values for the primary associations
## =============================================================================
message("Computing E-values ...")

main_rows <- dplyr::filter(sens_tab, Scenario == "Main analysis (Model 3, 2-day mean)")
p0_dep <- wtd_mean(d$DEP_MAJOR[d$CC_dep_m3], d$WT_2DAY[d$CC_dep_m3])

if (!nrow(main_rows)) {
  ## Without this guard the pmap below returns a zero-row frame, the
  ## Interpretation column is recycled onto it, and Table 8 is written as a
  ## single boilerplate header with no E-values in it -- which looks like a
  ## formatting problem rather than the failed fit it actually is.
  message("  !! no 'Main analysis' rows in sens_tab, so no E-values can be computed.")
  message("  !! scenarios present: ",
          paste(sQuote(unique(sens_tab$Scenario)), collapse = ", "))
  message("  !! look above for lines starting '  ! Main analysis' -- that is the")
  message("  !! svyglm fit that failed. Run diagnose.R for the reason.")
}
if (is.na(p0_dep) || is.nan(p0_dep)) {
  message("  !! weighted prevalence of PHQ-9 >= 10 is not computable; the ",
          "OR-to-RR conversion and every E-value on that scale will be NA.")
}

## When the confidence interval already includes the null, the E-value for the
## limit is 1 by definition: no unmeasured confounding is needed to move the
## interval to the null because it is already there. Reporting the mechanical
## formula instead would overstate the robustness of a null result.
ev <- purrr::pmap_dfr(main_rows, function(...) {
  r <- list(...)
  if (grepl("OR", r$Outcome)) {
    to_rr    <- function(or) or / ((1 - p0_dep) + p0_dep * or)
    rr       <- to_rr(r$raw_est)
    crosses  <- (r$raw_lo <= 1) && (r$raw_hi >= 1)
    bound    <- if (r$raw_est < 1) to_rr(r$raw_hi) else to_rr(r$raw_lo)
    tibble::tibble(Outcome = r$Outcome, Scale = "OR converted to approximate RR",
                   Point_on_RR_scale = round(rr, 3),
                   E_value_point = round(evalue_rr(rr), 2),
                   E_value_CI    = if (crosses) 1 else round(evalue_rr(bound), 2),
                   CI_includes_null = crosses)
  } else {
    crosses <- (r$raw_lo <= 0) && (r$raw_hi >= 0)
    bound   <- if (r$raw_est < 0) r$raw_hi else r$raw_lo
    tibble::tibble(Outcome = r$Outcome, Scale = "SD difference, approximate RR",
                   Point_on_RR_scale = round(exp(0.91 * r$raw_est), 3),
                   E_value_point = round(evalue_smd(r$raw_est), 2),
                   E_value_CI    = if (crosses) 1 else round(evalue_smd(bound), 2),
                   CI_includes_null = crosses)
  }
})
if (nrow(ev)) {
  ev$Interpretation <- paste(
    "An unmeasured confounder would need associations at least this strong",
    "(risk-ratio scale) with BOTH nuts/seeds intake and the outcome, beyond the",
    "measured covariates, to explain away the estimate.")
}
save_table(ev, "Table8_evalues")

message("05_sensitivity.R complete.")
