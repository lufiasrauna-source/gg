## =============================================================================
## 03_primary_models.R
## Design-based regression of depression and cognitive outcomes on nuts/seeds.
## Primary outcomes: PHQ-9 >= 10 and the global cognitive z-score (Model 3).
## Everything else is secondary and FDR-controlled.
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

message("\n=== 03_primary_models.R ===")

d     <- readRDS(file.path(DIR_DERIVED, "analytic.rds"))
DERIV <- readRDS(file.path(DIR_DERIVED, "derivation_params.rds"))

## Continuous exposure on the reporting scale (per 0.5 oz-eq/d ~ 7.1 g/d)
d$NUTS_SCALED <- d$NUTS_OZEQ / PARAMS$CONT_SCALE

## ---- Complete-case flags, one per (outcome family x model) ------------------
## Defining the analytic subpopulation explicitly keeps N identical across the
## exposure specifications within a model, so the categorical, continuous and
## spline estimates are directly comparable.
for (m in c("m1", "m2", "m3", "m4")) {
  for (ot in c("dep", "cog")) {
    vars <- intersect(model_covars(m, ot), names(d))
    flag <- d[[if (ot == "dep") "IN_DEP" else "IN_COG"]] &
            stats::complete.cases(as.data.frame(d)[, vars, drop = FALSE])
    d[[paste0("CC_", ot, "_", m)]] <- flag
  }
}

des_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WT_2DAY,
                     data = d, nest = TRUE)

sub_des <- function(ot, m) {
  fl <- paste0("CC_", ot, "_", m)
  eval(bquote(subset(des_all, .(as.name(fl)))))
}

## ---- Model size versus design degrees of freedom ---------------------------
## The design-based (sandwich) variance is a sum over PSUs within strata, so its
## rank cannot exceed the design df -- here 32, from ~64 PSUs in ~32 strata over
## two cycles. Estimating more parameters than that leaves the covariance matrix
## rank-deficient, and even approaching it biases standard errors DOWNWARD. The
## model still runs and prints plausible numbers; the confidence intervals are
## just too narrow. That is the dangerous kind of failure, so it is checked
## before any model is fitted rather than discovered in review.
dim_tab <- purrr::map_dfr(c("dep", "cog"), function(ot) {
  purrr::map_dfr(c("m1", "m2", "m3", "m4"), function(m) {
    des   <- sub_des(ot, m)
    dfres <- survey::degf(des)
    purrr::map_dfr(c("categorical", "continuous", "dga"), function(sp) {
      expo   <- switch(sp, categorical = "NUTS_CAT",
                       continuous = "NUTS_SCALED", dga = "DGA_MET")
      covars <- intersect(model_covars(m, ot), names(d))
      mm <- tryCatch(stats::model.matrix(stats::reformulate(c(expo, covars)),
                                         data = des$variables),
                     error = function(e) NULL)
      if (is.null(mm)) return(NULL)
      p <- ncol(mm)
      tibble::tibble(
        Sample = ot, Model = toupper(m), Spec = sp,
        n_parameters = p, design_df = dfres,
        params_per_df = round(p / dfres, 2),
        n_obs = nrow(des$variables),
        flag = if (p >= dfres) "PARAMETERS >= DESIGN df: variance rank-deficient"
               else if (p > 0.6 * dfres) "tight: standard errors likely optimistic"
               else "ok")
    })
  })
})
save_table(dim_tab, "TableS2d_model_dimensions")

over <- dplyr::filter(dim_tab, flag != "ok")
if (nrow(over)) {
  message("  !! model size relative to the survey design:")
  for (i in seq_len(nrow(over)))
    message(sprintf("     %s %s/%s: %d parameters vs %d design df -- %s",
                    over$Sample[i], over$Model[i], over$Spec[i],
                    over$n_parameters[i], over$design_df[i], over$flag[i]))
  if (any(grepl("^PARAMETERS", over$flag))) {
    warning("At least one model estimates more parameters than the design has ",
            "degrees of freedom. Point estimates are usable but the standard ",
            "errors are anti-conservative. Reduce the adjustment set (collapse ",
            "RACE, MARITAL and ALCOHOL levels) and record the change in the ",
            "deviations log BEFORE reading any result. See TableS2d.",
            call. = FALSE, immediate. = TRUE)
  }
}

## ---- Outcome registry -------------------------------------------------------
OUTCOMES <- tibble::tribble(
  ~outcome,        ~ot,   ~family,         ~expo, ~label,                                  ~primary, ~family_grp,
  "DEP_MAJOR",     "dep", "quasibinomial", TRUE,  "PHQ-9 >= 10 (OR)",                      TRUE,     "depression",
  "PHQ9",          "dep", "gaussian",      FALSE, "PHQ-9 score (points)",                  FALSE,    "depression",
  "DEP_ANY",       "dep", "quasibinomial", TRUE,  "PHQ-9 >= 5 (OR)",                       FALSE,    "depression",
  "PHQ_SOMATIC",   "dep", "gaussian",      FALSE, "PHQ-9 somatic subscale (points)",       FALSE,    "depression",
  "PHQ_COGAFF",    "dep", "gaussian",      FALSE, "PHQ-9 cognitive-affective (points)",    FALSE,    "depression",
  "Z_GLOBAL",      "cog", "gaussian",      FALSE, "Global cognition z-score (SD)",         TRUE,     "cognition",
  "Z_CERAD_IMM",   "cog", "gaussian",      FALSE, "CERAD immediate recall z (SD)",         FALSE,    "cognition",
  "Z_CERAD_DEL",   "cog", "gaussian",      FALSE, "CERAD delayed recall z (SD)",           FALSE,    "cognition",
  "Z_AFT",         "cog", "gaussian",      FALSE, "Animal Fluency z (SD)",                 FALSE,    "cognition",
  "Z_DSST",        "cog", "gaussian",      FALSE, "Digit Symbol z (SD)",                   FALSE,    "cognition",
  "LOW_GLOBAL",    "cog", "quasibinomial", TRUE,  "Low global cognition, bottom quartile (OR)", FALSE, "cognition"
)

get_family <- function(f) switch(f,
  gaussian      = stats::gaussian(),
  quasibinomial = stats::quasibinomial(),
  quasipoisson  = stats::quasipoisson(),
  stop("unknown family: ", f))

## ---- Model fitting ----------------------------------------------------------
fit_svyglm <- function(des, outcome, exposure_terms, covars, family) {
  f <- stats::reformulate(c(exposure_terms, covars), response = outcome)
  survey::svyglm(f, design = des, family = get_family(family))
}

#' Fit one outcome x model x exposure specification and return tidy rows.
run_spec <- function(outcome, ot, family, expo, label, family_grp,
                     model, spec = c("categorical", "continuous", "dga")) {
  spec   <- match.arg(spec)
  covars <- intersect(model_covars(model, ot), names(d))
  des    <- sub_des(ot, model)
  dfres  <- survey::degf(des)
  n_un   <- nrow(des$variables)
  n_wt   <- sum(weights(des))

  expo_term <- switch(spec,
                      categorical = "NUTS_CAT",
                      continuous  = "NUTS_SCALED",
                      dga         = "DGA_MET")

  fit <- tryCatch(fit_svyglm(des, outcome, expo_term, covars, family),
                  error = function(e) { message("  ! ", outcome, "/", model, "/",
                                                spec, ": ", conditionMessage(e)); NULL })
  if (is.null(fit)) return(NULL)

  tt <- tidy_svy(fit, exponentiate = expo, dfres = dfres)
  tt <- tt[grepl(paste0("^", expo_term), tt$term), , drop = FALSE]

  ## Overall Wald test for the exposure, and (categorical only) a trend test
  p_overall <- wald_p(fit, stats::as.formula(paste0("~", expo_term)))
  p_trend   <- NA_real_
  if (spec == "categorical") {
    ft <- tryCatch(fit_svyglm(des, outcome, "NUTS_TREND", covars, family),
                   error = function(e) NULL)
    if (!is.null(ft)) {
      tr <- tidy_svy(ft, exponentiate = FALSE, dfres = dfres)
      p_trend <- tr$p.value[tr$term == "NUTS_TREND"]
    }
  }

  ## Reference row so the categorical table reads cleanly
  ref <- NULL
  if (spec == "categorical") {
    ref <- tibble::tibble(
      Outcome = label, Family = family_grp, Model = toupper(model),
      Spec = spec, Level = levels(d$NUTS_CAT)[1],
      Estimate = if (expo) 1 else 0, CI = "reference", p = NA_character_,
      p_overall = NA_character_, p_trend = NA_character_,
      n = n_un, weighted_n = round(n_wt), df = dfres,
      raw_est = if (expo) 1 else 0, raw_lo = NA_real_, raw_hi = NA_real_,
      raw_p = NA_real_, Exponentiated = expo, is_primary = FALSE)
  }

  lev_lab <- switch(spec,
    categorical = sub("^NUTS_CAT", "", tt$term),
    continuous  = sprintf("per %.2f oz-eq/d (%.1f g/d)",
                          PARAMS$CONT_SCALE, PARAMS$CONT_SCALE * PARAMS$OZEQ_TO_G),
    dga         = "Meets DGA equivalent (>=0.71 oz-eq/d) vs not")

  main <- tibble::tibble(
    Outcome = label, Family = family_grp, Model = toupper(model), Spec = spec,
    Level = lev_lab,
    Estimate = round(tt$estimate, 3),
    CI = fmt_ci(tt$estimate, tt$conf.low, tt$conf.high, 3),
    p = fmt_p(tt$p.value),
    p_overall = fmt_p(p_overall),
    p_trend = fmt_p(p_trend),
    n = n_un, weighted_n = round(n_wt), df = dfres,
    raw_est = tt$estimate, raw_lo = tt$conf.low, raw_hi = tt$conf.high,
    raw_p = tt$p.value,
    Exponentiated = expo,
    is_primary = FALSE)

  dplyr::bind_rows(ref, main)
}

## ---- Run the grid -----------------------------------------------------------
message("Fitting models (this takes a minute) ...")

grid <- tidyr::expand_grid(OUTCOMES, model = c("m1", "m2", "m3", "m4"),
                           spec = c("categorical", "continuous", "dga"))

res <- purrr::pmap_dfr(grid, function(outcome, ot, family, expo, label, primary,
                                     family_grp, model, spec) {
  out <- run_spec(outcome, ot, family, expo, label, family_grp, model, spec)
  if (!is.null(out)) out$is_primary <- primary & model == "m3"
  out
})

## ---- Multiplicity -----------------------------------------------------------
## The two primary contrasts (PHQ-9 >= 10 and global cognition z, Model 3) are
## reported unadjusted. Everything else is FDR-controlled within its family, so
## a secondary finding cannot quietly be promoted to a headline result.
res$p_FDR <- NA_character_
for (fg in unique(res$Family)) {
  ix <- which(res$Family == fg & res$Model == "M3" & res$Spec == "continuous" &
              !res$is_primary & !is.na(res$raw_p))
  if (length(ix)) res$p_FDR[ix] <- fmt_p(stats::p.adjust(res$raw_p[ix], method = "BH"))
}

res_dep <- dplyr::filter(res, Family == "depression")
res_cog <- dplyr::filter(res, Family == "cognition")

## The CSVs are the manuscript tables, so the raw numeric columns are dropped
## here; 06_figures.R reads them back from models_primary.rds instead.
.drop_raw <- function(x) dplyr::select(x, -raw_est, -raw_lo, -raw_hi, -Exponentiated)

save_table(.drop_raw(res_dep), "Table2_depression_models")
save_table(.drop_raw(res_cog), "Table3_cognition_models")

## ---- Headline summary -------------------------------------------------------
head_tab <- res |>
  dplyr::filter(is_primary, Spec %in% c("categorical", "continuous")) |>
  dplyr::select(Outcome, Model, Spec, Level, Estimate, CI, p, p_trend, n, df)

if (!nrow(head_tab)) {
  ## Table 0 is res filtered to the two primary outcomes at Model 3. If it is
  ## empty those fits did not produce rows, so name them rather than writing a
  ## header-only file and moving on.
  want <- c("PHQ-9 >= 10 (OR)", "Global cognition z-score (SD)")
  for (o in want) {
    got <- res[res$Outcome == o, ]
    message("  !! no primary rows for '", o, "': ",
            if (!nrow(got)) "the outcome failed in every model"
            else paste0("fitted in ", paste(sort(unique(got$Model)), collapse = "/"),
                        " but not M3"))
  }
  message("  !! look further up the log for lines starting '  ! ", want[1],
          "' and run diagnose.R")
}

save_table(head_tab, "Table0_primary_results")

message("Primary results (Model 3):")
print(as.data.frame(head_tab), row.names = FALSE)

saveRDS(list(results = res, design = des_all), file.path(DIR_DERIVED, "models_primary.rds"))
message("03_primary_models.R complete.")
