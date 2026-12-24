## =============================================================================
## 08_revision.R
## Analyses specified after the primary results had been seen. Every analysis
## in this file is reported as POST HOC (SAP v3.2, section 11). None of them
## changes the pre-specified primary analysis; they interrogate it.
##
##   R2  Days consumed (neither / one / both) as the exposure, and dose-response
##       restricted to both-day consumers
##   R3  Change-point among consumers, with a design-based bootstrap interval
##   R4  E-values for every Model 3 contrast of the two primary outcomes
##   R5  Substitution: the estimand stated explicitly, the cured-meat component
##       separated from the rest of the protein-foods total, and an
##       energy-matched version alongside the equal-amount version
##
## R1 (dentition) was removed in v3.2. Dentition is now a single row of the
## sensitivity analyses in 05_sensitivity.R, with the same-participant
## comparison in that table's footnote.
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
    .m <- if (is.na(.ln)) character(0) else regmatches(.ln, regexpr('"[^"]+"', .ln))
    if (length(.m)) .ver <- gsub('"', '', .m)
  }
  if (identical(.ver, .NEED)) {
    message("00_setup.R (", .NEED, ") not loaded in this session; sourcing it from ",
            .hit[1])
    source(file.path(.hit[1], "00_setup.R"))
  } else {
    stop("This script needs 00_setup.R version ", .NEED, ".\n",
         "  loaded in this session: ",
         if (exists("SETUP_VERSION")) SETUP_VERSION else "none", "\n",
         "  found on disk:          ",
         if (is.na(.ver)) "no 00_setup.R beside this script or in the working directory"
         else paste0(.ver, "  (stale -- copy the current R/ folder across)"), "\n",
         "  then run:               source(\"00_setup.R\")", call. = FALSE)
  }
}

message("\n=== 08_revision.R (post hoc analyses) ===")

d     <- readRDS(file.path(DIR_DERIVED, "analytic.rds"))
DERIV <- readRDS(file.path(DIR_DERIVED, "derivation_params.rds"))
MP    <- readRDS(file.path(DIR_DERIVED, "models_primary.rds"))

d$NUTS_SCALED      <- d$NUTS_OZEQ / PARAMS$CONT_SCALE
d$NUTS_SCALED_BOTH <- d$NUTS_OZEQ_BOTH / PARAMS$CONT_SCALE

for (ot in c("dep", "cog")) {
  vars <- intersect(model_covars("m3", ot), names(d))
  base <- d[[if (ot == "dep") "IN_DEP" else "IN_COG"]]
  cc   <- stats::complete.cases(as.data.frame(d)[, vars, drop = FALSE])
  d[[paste0("CC_", ot, "_m3")]]  <- base & cc
}

des_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WT_2DAY,
                     data = d, nest = TRUE)
sdes <- function(expr) eval(bquote(subset(des_all, .(substitute(expr)))))

fam_of <- function(f) switch(f, gaussian = stats::gaussian(),
                             quasibinomial = stats::quasibinomial(),
                             stop("unknown family: ", f))

PRIMARY <- tibble::tribble(
  ~outcome,    ~ot,   ~family,         ~expo, ~label,
  "DEP_MAJOR", "dep", "quasibinomial", TRUE,  "PHQ-9 >= 10 (OR)",
  "Z_GLOBAL",  "cog", "gaussian",      FALSE, "Global cognition z-score (SD)"
)

## Parameter budget flag (SAP section 6.1), identical to the rule in 03 and 05.
df_flag <- function(fit) {
  p <- length(stats::coef(fit)); k <- survey::degf(fit$survey.design)
  if (p >= k) "CI anti-conservative: parameters >= design df"
  else if (p > 0.6 * k) "tight" else "ok"
}

## Tidy one exposure term (or set of terms) from a fit, with the flag attached.
grab <- function(fit, pattern, expo, label_fun = identity) {
  tt <- tidy_svy(fit, exponentiate = expo)
  tt <- tt[grepl(pattern, tt$term), , drop = FALSE]
  if (!nrow(tt)) return(NULL)
  tibble::tibble(
    Level     = label_fun(tt$term),
    Estimate  = round(tt$estimate, 3),
    CI        = fmt_ci(tt$estimate, tt$conf.low, tt$conf.high, 3),
    p         = fmt_p(tt$p.value),
    raw_est   = tt$estimate, raw_lo = tt$conf.low, raw_hi = tt$conf.high,
    raw_p     = tt$p.value,
    n         = nrow(fit$survey.design$variables),
    n_parameters = length(stats::coef(fit)),
    design_df = survey::degf(fit$survey.design),
    df_flag   = df_flag(fit))
}

## =============================================================================
## R2. Days consumed
## =============================================================================
message("R2: days consumed ...")

## Cross-tabulation: which 2-day-mean category do one-day consumers fall in?
## This is the descriptive fact behind the whole reframing: if the lowest
## consumer category is mostly one-day consumers, a "threshold" at the next
## category is a habitual-versus-episodic contrast wearing a dose costume.
ix <- which(d$IN_DEP & !is.na(d$NUTS_DAYS) & !is.na(d$NUTS_CAT) & d$WT_2DAY > 0)
xt <- purrr::map_dfr(levels(d$NUTS_CAT), function(l) {
  jx <- ix[d$NUTS_CAT[ix] == l]; w <- d$WT_2DAY[jx]
  tibble::tibble(Intake_category = l, n = length(jx),
                 pct_neither = round(100 * wtd_mean(as.numeric(d$NUTS_DAYS[jx] == "Neither day"), w), 1),
                 pct_one_day = round(100 * wtd_mean(as.numeric(d$NUTS_DAYS[jx] == "One day only"), w), 1),
                 pct_both    = round(100 * wtd_mean(as.numeric(d$NUTS_DAYS[jx] == "Both days"), w), 1),
                 mean_ozeq   = round(wtd_mean(d$NUTS_OZEQ[jx], w), 3))
})
save_table(xt, "TableR2a_days_by_category")

OUTS_R2 <- tibble::tribble(
  ~outcome,       ~ot,   ~family,         ~expo, ~label,                           ~primary,
  "DEP_MAJOR",    "dep", "quasibinomial", TRUE,  "PHQ-9 >= 10 (OR)",               TRUE,
  "PHQ9",         "dep", "gaussian",      FALSE, "PHQ-9 score (points)",           FALSE,
  "Z_GLOBAL",     "cog", "gaussian",      FALSE, "Global cognition z-score (SD)",  TRUE,
  "Z_CERAD_IMM",  "cog", "gaussian",      FALSE, "CERAD immediate recall z (SD)",  FALSE,
  "Z_CERAD_DEL",  "cog", "gaussian",      FALSE, "CERAD delayed recall z (SD)",    FALSE,
  "Z_AFT",        "cog", "gaussian",      FALSE, "Animal Fluency z (SD)",          FALSE,
  "Z_DSST",       "cog", "gaussian",      FALSE, "Digit Symbol z (SD)",            FALSE
)

r2 <- purrr::pmap_dfr(OUTS_R2, function(outcome, ot, family, expo, label, primary) {
  purrr::map_dfr(c("m1", "m2", "m3"), function(m) {
    des    <- if (ot == "dep") sdes(CC_dep_m3) else sdes(CC_cog_m3)   # fixed N across models
    covars <- intersect(model_covars(m, ot), names(d))
    fit <- tryCatch(survey::svyglm(stats::reformulate(c("NUTS_DAYS", covars), response = outcome),
                                   des, family = fam_of(family)), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    g <- grab(fit, "^NUTS_DAYS", expo, function(x) sub("^NUTS_DAYS", "", x))
    p_ov <- wald_p(fit, ~ NUTS_DAYS)
    ## both-days vs one-day contrast, which is the habitual-vs-episodic question
    cl <- stats::setNames(rep(0, length(coef(fit))), names(coef(fit)))
    cl["NUTS_DAYSBoth days"] <- 1; cl["NUTS_DAYSOne day only"] <- -1
    ct <- tryCatch(survey::svycontrast(fit, list(c = cl)), error = function(e) NULL)
    bv1 <- NA_character_; pv1 <- NA_character_
    bv1_raw <- c(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
    if (!is.null(ct)) {
      e0 <- as.numeric(coef(ct)); s0 <- as.numeric(survey::SE(ct)); k <- survey::degf(des)
      tq <- stats::qt(0.975, k); lo <- e0 - tq*s0; hi <- e0 + tq*s0
      pv1 <- fmt_p(2 * stats::pt(-abs(e0/s0), k))
      bv1 <- if (expo) fmt_ci(exp(e0), exp(lo), exp(hi), 3) else fmt_ci(e0, lo, hi, 3)
      ## full precision kept for the manuscript tables, on the reported scale
      bv1_raw <- c(est = if (expo) exp(e0) else e0, lo = if (expo) exp(lo) else lo,
                   hi = if (expo) exp(hi) else hi, p = 2 * stats::pt(-abs(e0/s0), k))
    }
    dplyr::bind_rows(
      tibble::tibble(Outcome = label, Model = toupper(m), Level = "Neither day",
                     Estimate = if (expo) 1 else 0, CI = "Reference", p = NA_character_,
                     raw_est = if (expo) 1 else 0, raw_lo = NA_real_, raw_hi = NA_real_,
                     raw_p = NA_real_, n = g$n[1], n_parameters = g$n_parameters[1],
                     design_df = g$design_df[1], df_flag = g$df_flag[1]),
      dplyr::mutate(g, Outcome = label, Model = toupper(m), .before = 1)) |>
      dplyr::mutate(p_overall = fmt_p(p_ov),
                    Both_vs_one_day = bv1, p_both_vs_one = pv1,
                    raw_bv1_est = bv1_raw[["est"]], raw_bv1_lo = bv1_raw[["lo"]],
                    raw_bv1_hi = bv1_raw[["hi"]], raw_bv1_p = bv1_raw[["p"]],
                    is_primary = primary & m == "m3", Family = ot)
  })
})

## FDR within family for the secondary outcomes at Model 3 (both-days contrast)
r2$p_FDR <- NA_character_
for (fg in unique(r2$Family)) {
  ix <- which(r2$Family == fg & r2$Model == "M3" & r2$Level == "Both days" &
              !r2$is_primary & !is.na(r2$raw_p))
  if (length(ix)) r2$p_FDR[ix] <- fmt_p(stats::p.adjust(r2$raw_p[ix], method = "BH"))
}

## Dose-response among both-day consumers only: is there any gradient once the
## habitual/episodic distinction is removed?
r2b <- purrr::pmap_dfr(PRIMARY, function(outcome, ot, family, expo, label) {
  des <- if (ot == "dep") sdes(CC_dep_m3 & NUTS_DAYS == "Both days")
         else             sdes(CC_cog_m3 & NUTS_DAYS == "Both days")
  covars <- intersect(model_covars("m3", ot), names(d))
  fit <- tryCatch(survey::svyglm(stats::reformulate(c("NUTS_SCALED", covars), response = outcome),
                                 des, family = fam_of(family)), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  g <- grab(fit, "^NUTS_SCALED$", expo)
  ## nonlinearity among both-day consumers, with the pre-specified spline basis
  fs <- tryCatch(survey::svyglm(stats::reformulate(c("RCS1", "RCS2", covars), response = outcome),
                                des, family = fam_of(family)), error = function(e) NULL)
  p_nl <- if (is.null(fs)) NA_real_ else wald_p(fs, ~ RCS2)
  tibble::tibble(Outcome = label, Sample = "Both-day consumers only",
                 Per_0.5_ozeq = g$CI, p = g$p,
                 p_nonlinear = fmt_p(p_nl),
                 n = g$n, n_parameters = g$n_parameters, design_df = g$design_df,
                 df_flag = g$df_flag,
                 raw_est = g$raw_est, raw_lo = g$raw_lo, raw_hi = g$raw_hi,
                 raw_p = g$raw_p, raw_p_nonlinear = p_nl)
})

save_table(dplyr::select(r2, -dplyr::starts_with("raw_"), -Family, -is_primary),
           "TableR2b_days_consumed_models")
save_table(dplyr::select(r2b, -dplyr::starts_with("raw_")),
           "TableR2c_dose_among_both_day_consumers")
saveRDS(r2, file.path(DIR_DERIVED, "revision_days.rds"))
saveRDS(r2b, file.path(DIR_DERIVED, "revision_bothday.rds"))

## =============================================================================
## R3. Change-point among consumers
## =============================================================================
## The manuscript described a "threshold". A threshold is a change-point, and a
## change-point is a parameter with a sampling distribution. Here it is
## estimated by profile search over a grid and its uncertainty obtained from a
## design-based (Rao-Wu subbootstrap) replicate distribution. Two forms:
##   step:  y = a + b * I(x > psi)           a jump at psi
##   hinge: y = a + b1 * x + b2 * (x - psi)+ a slope change at psi
## Fitted among consumers only (the two-part model's second part), with Model 3
## covariates. The width of the interval for psi is the result.
message("R3: change-point ...")

CP_B    <- if (!is.null(PARAMS$CP_BOOT)) PARAMS$CP_BOOT else 200
CP_GRID <- if (!is.null(PARAMS$CP_GRID)) PARAMS$CP_GRID else 40

cp_fit_grid <- function(y, X, x, w, grid, form, family) {
  ## Returns the deviance for every candidate psi from a weighted glm.
  ##
  ## The weights are scaled to mean 1 first. glm.fit starts its iteration from
  ## mu = (w*y + 0.5)/(w + 1), which with survey weights in the tens of
  ## thousands is a saturated 0/1 fit; from there the binomial iteration can
  ## stall at the wrong deviance and still report convergence, which gave the
  ## depression profile a jagged shape in an earlier run. svyglm rescales its
  ## weights for the same reason. Scaling multiplies every deviance by one
  ## constant, so the location of the minimum, and hence psi and its
  ## bootstrap distribution, are unchanged; the gaussian (cognition) fits were
  ## never affected because they need no iteration. A fit that does not
  ## converge is Inf and takes no part in the search.
  w <- w / mean(w[w > 0])
  vapply(grid, function(psi) {
    z  <- if (form == "step") as.numeric(x > psi) else pmax(x - psi, 0)
    Xz <- if (form == "step") cbind(X, z) else cbind(X, x, z)
    f  <- tryCatch(suppressWarnings(
            stats::glm.fit(Xz, y, weights = w, family = family,
                           control = stats::glm.control(maxit = 100))),
          error = function(e) NULL)
    if (is.null(f) || !isTRUE(f$converged)) Inf else f$deviance
  }, numeric(1))
}

cp_one <- function(outcome, ot, family, expo, label, form) {
  des_c <- if (ot == "dep") sdes(CC_dep_m3 & NUTS_OZEQ > 0) else sdes(CC_cog_m3 & NUTS_OZEQ > 0)
  ## subset() on a survey design keeps EVERY row and gives excluded rows weight
  ## zero, so the variables and weights must be restricted together, by the
  ## same index, or the model matrix and the outcome vector silently misalign.
  covars <- intersect(model_covars("m3", ot), names(des_c$variables))
  w_all  <- weights(des_c)
  keep   <- w_all > 0 &
            stats::complete.cases(des_c$variables[, c(outcome, "NUTS_OZEQ", covars)])
  dat <- des_c$variables[keep, , drop = FALSE]
  X   <- stats::model.matrix(stats::reformulate(covars), data = dat)
  y   <- dat[[outcome]]; x <- dat$NUTS_OZEQ; w <- w_all[keep]
  stopifnot(nrow(X) == length(y), length(y) == length(w))
  fm  <- fam_of(family)

  ## grid between the 5th and 95th weighted consumer percentiles
  qs   <- wtd_quantile(x, w, c(0.05, 0.95))
  grid <- seq(qs[1], qs[2], length.out = CP_GRID)

  dev  <- cp_fit_grid(y, X, x, w, grid, form, fm)
  if (!any(is.finite(dev))) stop("no candidate change-point converged for ", label, " (", form, ")")
  psi  <- grid[which.min(dev)]
  pct_conv <- round(100 * mean(is.finite(dev)))
  if (pct_conv < 100)
    message(sprintf("  . %s (%s): %d%% of candidate fits converged; the rest are excluded",
                    label, form, pct_conv))

  ## design-based bootstrap of the whole search
  rep_des <- survey::as.svrepdesign(des_c, type = "subbootstrap", replicates = CP_B)
  boot <- survey::withReplicates(rep_des, function(wr, data) {
    dv <- cp_fit_grid(y, X, x, wr[keep], grid, form, fm)
    if (!any(is.finite(dv))) NA_real_ else grid[which.min(dv)]
  }, return.replicates = TRUE)
  ## survey returns the replicate values as an attribute or a component
  ## depending on version; take whichever is present
  reps <- attr(boot, "replicates"); if (is.null(reps)) reps <- boot$replicates
  reps <- as.numeric(reps)
  if (!length(reps) || all(is.na(reps))) stop("no bootstrap replicates returned")
  ci   <- stats::quantile(reps, c(0.025, 0.975), na.rm = TRUE)

  ## effect at the selected psi (post-selection: the interval is optimistic)
  x_all <- des_c$variables$NUTS_OZEQ
  des_c$variables$.z <- if (form == "step") as.numeric(x_all > psi) else pmax(x_all - psi, 0)
  terms <- if (form == "step") c(".z", covars) else c("NUTS_OZEQ", ".z", covars)
  mf <- survey::svyglm(stats::reformulate(terms, response = outcome), des_c, family = fm)
  g  <- grab(mf, "^\\.z$", expo)

  tibble::tibble(
    Outcome = label, Form = form,
    psi_ozeq = round(psi, 3), psi_g = round(psi * PARAMS$OZEQ_TO_G, 1),
    boot_CI_ozeq = sprintf("%.3f, %.3f", ci[1], ci[2]),
    boot_CI_g    = sprintf("%.1f, %.1f", ci[1] * PARAMS$OZEQ_TO_G, ci[2] * PARAMS$OZEQ_TO_G),
    CI_width_g   = round((ci[2] - ci[1]) * PARAMS$OZEQ_TO_G, 1),
    ## A percentile interval can be wide because of a small second mode far
    ## from the main one. These columns say where the replicates actually sit.
    boot_CI90_g  = sprintf("%.1f, %.1f", stats::quantile(reps, 0.05, na.rm = TRUE) * PARAMS$OZEQ_TO_G,
                                         stats::quantile(reps, 0.95, na.rm = TRUE) * PARAMS$OZEQ_TO_G),
    pct_reps_below_1ozeq = round(100 * mean(reps <= 1, na.rm = TRUE), 0),
    pct_reps_below_2ozeq = round(100 * mean(reps <= 2, na.rm = TRUE), 0),
    boot_median_g = round(stats::median(reps, na.rm = TRUE) * PARAMS$OZEQ_TO_G, 1),
    grid_range_g = sprintf("%.1f-%.1f", grid[1] * PARAMS$OZEQ_TO_G, grid[CP_GRID] * PARAMS$OZEQ_TO_G),
    pct_of_grid_in_CI = round(100 * (ci[2] - ci[1]) / (grid[CP_GRID] - grid[1]), 0),
    Effect_at_psi = g$CI, p_at_psi_POST_SELECTION = g$p,
    n_consumers = length(y), B = CP_B, pct_grid_converged = pct_conv,
    n_reps_used = sum(!is.na(reps)), df_flag = g$df_flag,
    reps = list(reps), dev = list(dev), grid = list(grid))
}

r3 <- tryCatch(dplyr::bind_rows(
  cp_one("Z_GLOBAL",  "cog", "gaussian",      FALSE, "Global cognition z-score (SD)", "step"),
  cp_one("Z_GLOBAL",  "cog", "gaussian",      FALSE, "Global cognition z-score (SD)", "hinge"),
  cp_one("DEP_MAJOR", "dep", "quasibinomial", TRUE,  "PHQ-9 >= 10 (OR)",              "step")
), error = function(e) { message("  ! change-point failed: ", conditionMessage(e)); NULL })

if (!is.null(r3) && nrow(r3)) {
  save_table(dplyr::select(r3, -reps, -dev, -grid), "TableR3_changepoint")
  saveRDS(r3, file.path(DIR_DERIVED, "revision_changepoint.rds"))
  message(sprintf("  global cognition, step model: psi = %.1f g/d, bootstrap 95%% CI %s g/d (%d%% of the searched range)",
                  r3$psi_g[1], r3$boot_CI_g[1], r3$pct_of_grid_in_CI[1]))
}

## =============================================================================
## R4. E-values for every Model 3 contrast of the primary outcomes
## =============================================================================
## The submitted paper reported E-values for the continuous term only (1.11 for
## cognition) and then used them to discuss the categorical finding. The
## E-value belongs to the contrast it was computed from. Here every Model 3
## contrast gets its own, with the conversion stated in the table.
message("R4: E-values for all contrasts ...")

RES <- MP$results
p0_dep <- wtd_mean(d$DEP_MAJOR[d$CC_dep_m3], d$WT_2DAY[d$CC_dep_m3])

ev_row <- function(outcome_label, level, est, lo, hi, expo, source) {
  if (is.na(lo)) return(NULL)
  if (expo) {
    to_rr <- function(or) or / ((1 - p0_dep) + p0_dep * or)
    rr <- to_rr(est); crosses <- lo <= 1 && hi >= 1
    bound <- if (est < 1) to_rr(hi) else to_rr(lo)
    tibble::tibble(Outcome = outcome_label, Contrast = level, Source = source,
                   Estimate = fmt_ci(est, lo, hi, 3),
                   Conversion = sprintf("OR -> RR via RR = OR / [(1 - p0) + p0 * OR], p0 = %.3f", p0_dep),
                   RR_scale = round(rr, 3), E_value = round(evalue_rr(rr), 2),
                   E_value_CI = if (crosses) 1 else round(evalue_rr(bound), 2),
                   CI_includes_null = crosses)
  } else {
    crosses <- lo <= 0 && hi >= 0
    bound <- if (est < 0) hi else lo
    tibble::tibble(Outcome = outcome_label, Contrast = level, Source = source,
                   Estimate = fmt_ci(est, lo, hi, 3),
                   Conversion = "SD difference d -> RR via RR = exp(0.91 * d) (VanderWeele & Ding 2017)",
                   RR_scale = round(exp(0.91 * est), 3), E_value = round(evalue_smd(est), 2),
                   E_value_CI = if (crosses) 1 else round(evalue_smd(bound), 2),
                   CI_includes_null = crosses)
  }
}

m3 <- dplyr::filter(RES, Model == "M3",
                    Outcome %in% c("PHQ-9 >= 10 (OR)", "Global cognition z-score (SD)"),
                    !is.na(raw_lo))
r4 <- dplyr::bind_rows(
  purrr::pmap_dfr(m3, function(...) {
    r <- list(...)
    ev_row(r$Outcome, paste0(r$Spec, ": ", r$Level), r$raw_est, r$raw_lo, r$raw_hi,
           r$Exponentiated, "Table 3, Model 3")
  }),
  if (exists("r2")) purrr::pmap_dfr(
    dplyr::filter(r2, Model == "M3", is_primary, Level %in% c("One day only", "Both days")),
    function(...) { r <- list(...)
      ev_row(r$Outcome, paste0("days consumed: ", r$Level, " vs neither"),
             r$raw_est, r$raw_lo, r$raw_hi, grepl("OR", r$Outcome), "Table R2b, Model 3") })
)
save_table(r4, "TableR4_evalues_all_contrasts")

## =============================================================================
## R5. Substitution: estimand, components, and an energy-matched version
## =============================================================================
## Two corrections to the submitted Table 4.
##
## 1. PF_MPS_TOTAL in FPED already contains PF_CUREDMEAT, so a model with both
##    terms gives cured meat a coefficient for its increment OVER the rest of
##    meat, poultry and seafood, not for cured meat itself. The "cured meat ->
##    nuts" contrast in the submitted table was therefore mis-specified. The
##    components are separated here: PF_MPS_NONCURED = PF_MPS_TOTAL - PF_CUREDMEAT.
##
## 2. The estimand. In  E[Y] = bN*N + bM*M + bE*E + ..., the contrast bN - bM
##    compares two people who differ by +1 unit of nuts and -1 unit of M with
##    total energy E held equal. Because a unit of nuts carries more energy than
##    a unit of meat, holding E equal while swapping equal units implies an
##    unmodelled compensating change elsewhere in the diet. That is a valid
##    estimand but it is not isocaloric. An isocaloric swap removes
##    kN/kM units of M for every unit of nuts added:  bN - (kN/kM) * bM.
##    Both are reported. kN and kM are kcal per ounce-equivalent, set in PARAMS
##    from USDA values and checked against an energy-partition regression.
message("R5: substitution ...")

K <- if (!is.null(PARAMS$KCAL_PER_OZEQ)) PARAMS$KCAL_PER_OZEQ else
       c(NUTS = 85, MPS_NONCURED = 50, CUREDMEAT = 70)

d$PF_MPS_NONCURED   <- d$PF_MPS_TOTAL - d$PF_CUREDMEAT
d$NUTS_S            <- d$NUTS_OZEQ       / PARAMS$CONT_SCALE
d$MPS_NONCURED_S    <- d$PF_MPS_NONCURED / PARAMS$CONT_SCALE
d$CUREDMEAT_S       <- d$PF_CUREDMEAT    / PARAMS$CONT_SCALE
des_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WT_2DAY,
                     data = d, nest = TRUE)

## Empirical kcal per oz-eq from an energy-partition regression, as a check on
## the assumed values. Coefficients are kcal per unit of each component in the
## diets actually eaten by this sample.
part_vars <- intersect(c("NUTS_OZEQ", "PF_MPS_NONCURED", "PF_CUREDMEAT", "PF_EGGS",
                         "PF_SOY", "PF_LEGUMES", "F_TOTAL", "V_TOTAL", "G_WHOLE",
                         "G_REFINED", "D_TOTAL", "ADD_SUGARS", "SOLID_FATS", "OILS"),
                       names(d))
pf <- tryCatch(survey::svyglm(stats::reformulate(part_vars, response = "KCAL"),
                              sdes(CC_dep_m3)), error = function(e) NULL)
k_emp <- if (is.null(pf)) c(NA, NA, NA) else
  round(coef(pf)[c("NUTS_OZEQ", "PF_MPS_NONCURED", "PF_CUREDMEAT")], 1)
k_tab <- tibble::tibble(
  Component = c("Nuts and seeds", "Meat, poultry, seafood (non-cured)", "Cured meat"),
  kcal_per_ozeq_assumed = unname(K[c("NUTS", "MPS_NONCURED", "CUREDMEAT")]),
  kcal_per_ozeq_empirical_partition = unname(k_emp),
  Note = c("USDA: 1 oz-eq = 1/2 oz nuts, ~80-95 kcal depending on the nut",
           "USDA: 1 oz-eq = 1 oz cooked lean meat/poultry/fish, ~45-60 kcal",
           "1 oz-eq = 1 oz; highly variable (deli turkey ~30, bacon ~150); 70 is a central value"))
save_table(k_tab, "TableR5a_kcal_per_ozeq")

r5 <- purrr::pmap_dfr(PRIMARY, function(outcome, ot, family, expo, label) {
  des    <- if (ot == "dep") sdes(CC_dep_m3) else sdes(CC_cog_m3)
  covars <- intersect(model_covars("m3", ot), names(d))
  fit <- tryCatch(survey::svyglm(
    stats::reformulate(c("NUTS_S", "MPS_NONCURED_S", "CUREDMEAT_S", covars), response = outcome),
    des, family = fam_of(family)), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  k <- survey::degf(des); tq <- stats::qt(0.975, k)
  one <- function(comp, comp_lab, ratio, kind) {
    cl <- stats::setNames(rep(0, length(coef(fit))), names(coef(fit)))
    cl["NUTS_S"] <- 1; cl[comp] <- -ratio
    ct <- tryCatch(survey::svycontrast(fit, list(s = cl)), error = function(e) NULL)
    if (is.null(ct)) return(NULL)
    e0 <- as.numeric(coef(ct)); s0 <- as.numeric(survey::SE(ct))
    lo <- e0 - tq*s0; hi <- e0 + tq*s0; pv <- 2*stats::pt(-abs(e0/s0), k)
    if (expo) { e1 <- exp(e0); lo <- exp(lo); hi <- exp(hi) } else e1 <- e0
    kN <- K[["NUTS"]]; kM <- K[[comp_lab]]
    tibble::tibble(
      Outcome = label,
      Substitution = paste0("0.5 oz-eq/d nuts and seeds replaces ",
                            if (kind == "equal") "0.5" else sprintf("%.2f", 0.5 * ratio),
                            " oz-eq/d ", c(MPS_NONCURED = "meat, poultry and seafood (non-cured)",
                                           CUREDMEAT = "cured meat")[comp_lab]),
      Kind = if (kind == "equal") "Equal amounts, total energy held constant"
             else "Energy-matched (isocaloric)",
      Estimand = if (kind == "equal")
        sprintf("bN - bM; implies an unmodelled %+.0f kcal/d change elsewhere in the diet",
                0.5 * (kN - kM))
        else sprintf("bN - (kN/kM) bM with kN/kM = %.2f; no energy imbalance", ratio),
      Estimate = round(e1, 3), CI = fmt_ci(e1, lo, hi, 3), p = fmt_p(pv),
      n = nrow(des$variables), df_flag = df_flag(fit),
      ## unrounded values for Figure S9; dropped from the published table
      raw_est = e1, raw_lo = lo, raw_hi = hi, Exponentiated = expo,
      Food = comp_lab, Kind_short = kind, Ratio = ratio)
  }
  dplyr::bind_rows(
    one("MPS_NONCURED_S", "MPS_NONCURED", 1, "equal"),
    one("MPS_NONCURED_S", "MPS_NONCURED", K[["NUTS"]] / K[["MPS_NONCURED"]], "iso"),
    one("CUREDMEAT_S",    "CUREDMEAT",    1, "equal"),
    one("CUREDMEAT_S",    "CUREDMEAT",    K[["NUTS"]] / K[["CUREDMEAT"]], "iso"))
})
if (nrow(r5)) {
  saveRDS(r5, file.path(DIR_DERIVED, "revision_substitution.rds"))
  save_table(dplyr::select(r5, -raw_est, -raw_lo, -raw_hi, -Exponentiated,
                           -Food, -Kind_short, -Ratio),
             "TableR5b_substitution_revised")
}

message("08_revision.R complete.")
