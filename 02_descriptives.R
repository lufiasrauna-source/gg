## =============================================================================
## 02_descriptives.R
## Table 1 (weighted characteristics by nuts/seeds category), the exposure
## distribution, and NCHS reliability flags for key prevalence estimates.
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

message("\n=== 02_descriptives.R ===")

d     <- readRDS(file.path(DIR_DERIVED, "analytic.rds"))
DERIV <- readRDS(file.path(DIR_DERIVED, "derivation_params.rds"))

## ---- Survey design ----------------------------------------------------------
## Built on the FULL file, then subset. Deleting rows before building the design
## changes the variance estimates, which is why the subpopulation approach is
## the only correct one here.
des_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WT_2DAY,
                     data = d, nest = TRUE)
des_dep <- subset(des_all, IN_DEP)
des_cog <- subset(des_all, IN_COG)

DF_DEP <- degf(des_dep)
DF_COG <- degf(des_cog)
message("  design df: depression = ", DF_DEP, ", cognition = ", DF_COG)

## ---- Helpers ----------------------------------------------------------------
f_ <- function(x) stats::as.formula(paste0("~", x))

## Weighted mean (SE) overall and by group, plus a design-based Wald p-value.
row_cont <- function(des, var, by = "NUTS_CAT", digits = 1) {
  ov <- survey::svymean(f_(var), des, na.rm = TRUE)
  bg <- survey::svyby(f_(var), f_(by), des, survey::svymean, na.rm = TRUE)
  p  <- tryCatch({
    fit <- survey::svyglm(stats::as.formula(paste(var, "~", by)), design = des)
    wald_p(fit, f_(by))
  }, error = function(e) NA_real_)

  vals <- sprintf(paste0("%.", digits, "f (%.", digits, "f)"),
                  bg[[2]], bg[[3]])
  names(vals) <- as.character(bg[[1]])
  c(Variable = var, Level = "mean (SE)",
    Overall = sprintf(paste0("%.", digits, "f (%.", digits, "f)"),
                      coef(ov)[1], survey::SE(ov)[1]),
    vals, P = fmt_p(p))
}

## Weighted % (SE) of each level, plus a Rao-Scott corrected chi-square p-value.
rows_cat <- function(des, var, by = "NUTS_CAT", digits = 1) {
  lv <- levels(des$variables[[var]])
  p  <- tryCatch(as.numeric(survey::svychisq(
          stats::as.formula(paste("~", var, "+", by)), des, statistic = "F")$p.value),
          error = function(e) NA_real_)

  out <- lapply(seq_along(lv), function(i) {
    ind <- paste0("I(", var, " == '", lv[i], "')")
    ov  <- survey::svymean(f_(ind), des, na.rm = TRUE)
    bg  <- survey::svyby(f_(ind), f_(by), des, survey::svymean, na.rm = TRUE)
    ## svymean on a logical returns FALSE and TRUE columns; take TRUE.
    ## If a level is entirely absent there is no TRUE column at all, so report 0
    ## rather than falling over on a zero-length subscript.
    kt <- grep("TRUE$", names(coef(ov)))
    if (!length(kt)) {
      return(c(Variable = if (i == 1) var else "", Level = lv[i], Overall = "0.0",
               stats::setNames(rep("0.0", nlevels(des$variables[[by]])),
                               levels(des$variables[[by]])),
               P = if (i == 1) fmt_p(p) else ""))
    }
    vals <- sprintf(paste0("%.", digits, "f"), 100 * bg[[1 + kt]])
    names(vals) <- as.character(bg[[1]])
    c(Variable = if (i == 1) var else "",
      Level = lv[i],
      Overall = sprintf(paste0("%.", digits, "f"), 100 * coef(ov)[kt]),
      vals,
      P = if (i == 1) fmt_p(p) else "")
  })
  do.call(rbind, out)
}

## ---- Table 1 ----------------------------------------------------------------
CONT_BASE <- c("AGE", "PIR", "BMI", "KCAL", "PA_METMIN", "N_RX", "N_TEETH",
               "NUTS_OZEQ", "NUTS_G", "F_TOTAL", "V_TOTAL", "G_WHOLE",
               "ADD_SUGARS", "PF_MPS_TOTAL")
CONT_DEP  <- c(CONT_BASE, "PHQ9")
CONT_COG  <- c(CONT_BASE, "PHQ9", "CERAD_IMM", "CERAD_DEL", "AFT", "DSST", "Z_GLOBAL")
## Table 1 describes with the FULL category detail (RACE_FULL, MARITAL_FULL,
## ALCOHOL_FULL). The collapsed versions exist only to keep the regression
## models inside the design degrees-of-freedom budget; there is no reason to
## hide category detail from a descriptive table, which costs no parameters.
CAT_VARS  <- c("SEX", "AGE_CAT", "RACE_FULL", "EDUC", "MARITAL_FULL",
               "DENT_CAT", "NUTS_DAYS",
               "LIVE_ALONE", "SMOKE", "ALCOHOL_FULL", "PA_CAT", "OBESE",
               "DIABETES", "HTN",
               "CVD", "STROKE", "CANCER", "ANTIDEP", "CFALANG_F")

build_table1 <- function(des, cont_vars, label) {
  digits_for <- function(v) if (v %in% c("NUTS_OZEQ", "NUTS_G", "PIR", "Z_GLOBAL")) 2 else 1
  parts <- list()

  n_un <- table(des$variables$NUTS_CAT)
  parts[[1]] <- c(Variable = "N (unweighted)", Level = "",
                  Overall = as.character(sum(n_un)),
                  stats::setNames(as.character(as.integer(n_un)), names(n_un)), P = "")

  wt <- survey::svytotal(~NUTS_CAT, des, na.rm = TRUE)
  wv <- as.numeric(coef(wt))
  names(wv) <- sub("^NUTS_CAT", "", names(coef(wt)))
  parts[[2]] <- c(Variable = "Weighted % of population", Level = "",
                  Overall = "100.0",
                  stats::setNames(sprintf("%.1f", 100 * wv / sum(wv)), names(wv)),
                  P = "")

  for (v in cont_vars) {
    if (!v %in% names(des$variables)) next
    parts[[length(parts) + 1]] <- tryCatch(
      row_cont(des, v, digits = digits_for(v)),
      error = function(e) { message("  skip ", v, ": ", conditionMessage(e)); NULL })
  }
  for (v in CAT_VARS) {
    if (!v %in% names(des$variables)) next
    parts[[length(parts) + 1]] <- tryCatch(
      rows_cat(des, v),
      error = function(e) { message("  skip ", v, ": ", conditionMessage(e)); NULL })
  }

  parts <- Filter(Negate(is.null), parts)
  cn <- names(parts[[1]])
  tab <- do.call(rbind, lapply(parts, function(x) {
    m <- if (is.matrix(x)) x else matrix(x, nrow = 1, dimnames = list(NULL, names(x)))
    m[, cn, drop = FALSE]
  }))
  tab <- as.data.frame(tab, stringsAsFactors = FALSE)
  attr(tab, "label") <- label
  tab
}

message("Building Table 1 (depression sample) ...")
t1_dep <- build_table1(des_dep, CONT_DEP, "Depression sample")
save_table(t1_dep, "Table1_characteristics_depression_sample")

message("Building Table 1 (cognition sample) ...")
t1_cog <- build_table1(des_cog, CONT_COG, "Cognition sample")
save_table(t1_cog, "Table1b_characteristics_cognition_sample")

## ---- Exposure distribution --------------------------------------------------
message("Summarising the exposure distribution ...")

dd  <- d[d$IN_DEP, ]
w   <- dd$WT_2DAY
qs  <- c(0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)
cn_ <- dd$NUTS_OZEQ > 0

dist_tab <- tibble::tibble(
  Statistic = c("n (unweighted)",
                "Weighted % reporting any nuts/seeds (2-day mean > 0)",
                "Weighted % meeting DGA equivalent (>=0.714 oz-eq/d)",
                "Weighted mean, oz-eq/d (all)",
                "Weighted mean, g/d (all)",
                "Weighted mean, oz-eq/d (consumers only)",
                "Weighted mean, g/d (consumers only)",
                paste0("Consumers, p", 100 * qs, " oz-eq/d")),
  Value = c(
    sprintf("%d", nrow(dd)),
    sprintf("%.1f", 100 * wtd_mean(as.numeric(cn_), w)),
    sprintf("%.1f", 100 * wtd_mean(dd$DGA_MET, w)),
    sprintf("%.3f", wtd_mean(dd$NUTS_OZEQ, w)),
    sprintf("%.2f", wtd_mean(dd$NUTS_G, w)),
    sprintf("%.3f", wtd_mean(dd$NUTS_OZEQ[cn_], w[cn_])),
    sprintf("%.2f", wtd_mean(dd$NUTS_G[cn_],    w[cn_])),
    sprintf("%.3f", wtd_quantile(dd$NUTS_OZEQ[cn_], w[cn_], qs))))
save_table(dist_tab, "TableS3_exposure_distribution")

## Intake by subgroup, for context
by_sub <- function(v) {
  lv <- levels(dd[[v]])
  purrr::map_dfr(lv, function(l) {
    ix <- which(dd[[v]] == l)
    tibble::tibble(Variable = v, Level = l, n = length(ix),
                   pct_consumers = round(100 * wtd_mean(as.numeric(dd$NUTS_OZEQ[ix] > 0),
                                                        w[ix]), 1),
                   mean_ozeq = round(wtd_mean(dd$NUTS_OZEQ[ix], w[ix]), 3),
                   mean_g    = round(wtd_mean(dd$NUTS_G[ix],    w[ix]), 2))
  })
}
sub_tab <- purrr::map_dfr(c("SEX", "AGE_CAT", "RACE_FULL", "EDUC", "SMOKE", "OBESE"), by_sub)
save_table(sub_tab, "TableS4_intake_by_subgroup")

## ---- NCHS reliability flags for key prevalences ----------------------------
## Clopper-Pearson-type intervals on the effective sample size (method = "beta")
## approximate the Korn-Graubard interval recommended by NCHS. Estimates are
## flagged when n_effective < 30 or the relative SE exceeds 30%.
message("Checking NCHS presentation standards for key proportions ...")

prev_check <- function(des, ind, label, dfres) {
  ci <- tryCatch(survey::svyciprop(f_(ind), des, method = "beta", level = 0.95,
                                   na.rm = TRUE),
                 error = function(e) NULL)
  if (is.null(ci)) return(NULL)
  p  <- as.numeric(coef(ci)); se <- as.numeric(survey::SE(ci))
  ne <- if (se > 0) p * (1 - p) / se^2 else NA_real_
  rse <- if (p > 0) 100 * se / p else NA_real_
  tibble::tibble(
    Estimate      = label,
    Percent       = round(100 * p, 1),
    CI            = sprintf("%.1f, %.1f", 100 * confint(ci)[1], 100 * confint(ci)[2]),
    SE            = round(100 * se, 2),
    n_effective   = round(ne, 0),
    RSE_pct       = round(rse, 1),
    df            = dfres,
    Meets_NCHS_standard = ifelse(!is.na(ne) & ne >= 30 & !is.na(rse) & rse <= 30,
                                 "Yes", "Review / suppress"))
}

rel <- dplyr::bind_rows(
  prev_check(des_dep, "I(DEP_MAJOR == 1)", "PHQ-9 >= 10 (depression sample)", DF_DEP),
  prev_check(des_dep, "I(DEP_ANY == 1)",   "PHQ-9 >= 5 (depression sample)",  DF_DEP),
  prev_check(des_dep, "I(NUTS_ANY == 1)",  "Any nuts/seeds (depression sample)", DF_DEP),
  prev_check(des_dep, "I(DGA_MET == 1)",   "Meets DGA nuts/seeds equivalent", DF_DEP),
  prev_check(des_cog, "I(LOW_GLOBAL == 1)", "Low global cognition (bottom weighted quartile)", DF_COG))
save_table(rel, "TableS5_nchs_reliability")

## =============================================================================
## Nutrient intakes by category of nuts and seeds intake
## =============================================================================
## Two versions of the same panel. The absolute column set answers "what do nut
## eaters eat", and will show higher intakes of almost everything simply because
## people who eat more food eat more of everything. The per-1,000-kcal column
## set removes that and shows the nutrient signature of the diet, which is the
## quantity that speaks to the mechanisms in the introduction. Reporting only
## the absolute version is the standard way this table misleads.
message("Building nutrient intake table ...")

NUTR <- DERIV$nutrients
if (is.null(NUTR) || !nrow(NUTR)) {
  message("  !! no nutrient panel in derivation_params.rds; skipping Table 1c")
} else {

  LV <- levels(d$NUTS_CAT)

  nutrient_row <- function(des, stem, label, unit, digits, dens) {
    v <- paste0("N_", stem)
    if (!v %in% names(des$variables)) return(NULL)

    ## Energy density: nutrient per 1,000 kcal. Energy itself has no density
    ## form, and dividing by zero energy is guarded.
    if (dens) {
      if (stem == "KCAL" || !"N_KCAL" %in% names(des$variables)) return(NULL)
      kc <- des$variables$N_KCAL
      xx <- des$variables[[v]]
      des$variables$.y <- ifelse(!is.na(kc) & kc > 0, xx / kc * 1000, NA_real_)
      dg <- digits + 1
    } else {
      des$variables$.y <- des$variables[[v]]
      dg <- digits
    }
    if (all(is.na(des$variables$.y))) return(NULL)

    m  <- tryCatch(svyby(~.y, ~NUTS_CAT, des, svymean, na.rm = TRUE),
                   error = function(e) NULL)
    if (is.null(m)) return(NULL)
    ov <- tryCatch(svymean(~.y, des, na.rm = TRUE), error = function(e) NULL)
    if (is.null(ov)) return(NULL)

    ## Design-based test for a linear trend across categories, using the
    ## weighted median intake of each category as the score.
    p_tr <- tryCatch({
      f <- svyglm(.y ~ NUTS_TREND, design = des)
      tidy_svy(f)$p.value[2]
    }, error = function(e) NA_real_)

    fmtv <- function(e, s) sprintf(paste0("%.", dg, "f (%.", dg, "f)"), e, s)

    ## Fill against the full level set by name. Indexing by position would
    ## shift every later column if svyby dropped an empty category.
    cells <- stats::setNames(rep(NA_character_, length(LV)), LV)
    got   <- as.character(m[[1]])
    cells[got] <- fmtv(m[[2]], m[[3]])

    c(Nutrient = paste0(label, if (dens) "" else paste0(", ", unit)),
      Overall  = fmtv(coef(ov)[1], survey::SE(ov)[1]),
      cells,
      p_trend  = fmt_p(p_tr))
  }

  nutrient_table <- function(des, dens) {
    rows <- purrr::pmap(NUTR, function(stem, label, unit, digits)
      nutrient_row(des, stem, label, unit, digits, dens))
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (!length(rows)) return(NULL)
    as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  }

  abs_tab  <- nutrient_table(des_dep, dens = FALSE)
  dens_tab <- nutrient_table(des_dep, dens = TRUE)

  if (!is.null(abs_tab)) {
    abs_tab$Basis <- "Absolute intake per day"
    if (!is.null(dens_tab)) {
      dens_tab$Basis <- "Per 1,000 kcal"
      dens_tab$Nutrient <- paste0(dens_tab$Nutrient, " per 1,000 kcal")
    }
    nut_tab <- dplyr::bind_rows(abs_tab, dens_tab)
    nut_tab <- dplyr::relocate(nut_tab, Basis, .before = 1)
    save_table(nut_tab, "Table1c_nutrient_intakes")
    message("  values are weighted mean (SE); p_trend from a design-based ",
            "linear test across categories")
  }
}

message("02_descriptives.R complete.")
