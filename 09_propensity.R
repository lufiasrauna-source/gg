## =============================================================================
## 09_propensity.R
## EXPLORATORY. The study re-done with propensity-score weighting, to see
## whether the answer depends on the outcome-regression approach of Model 3.
##
## What it does
##   For each exposure contrast (any vs none; the intake categories; Dietary
##   Guidelines equivalent met vs not; days consumed) and each outcome, it
##   estimates the contrast six ways, all in the same participants:
##     Regression (Model 3)        the paper's approach, for reference
##     Unadjusted                  survey weights only, to show how much the
##                                 adjustment moves anything
##     IPTW (ATE)                  inverse probability of exposure weights
##                                 times the survey weights: the average effect
##                                 in US adults aged 60+ (the primary PS
##                                 estimate)
##     IPTW, truncated (ATE)       the same, with the stabilized weights capped
##                                 at their 1st and 99th percentiles (Cole &
##                                 Hernan 2008): less variance, a little bias
##     Overlap weights (ATO)       the effect in the population where the
##                                 exposure groups overlap most; bounded
##                                 weights, so no truncation is ever needed
##     Doubly robust (IPWRA, ATE)  IPW regression adjustment: the Model 3
##                                 outcome model fitted with the IPTW weights,
##                                 then averaged over everyone. Consistent if
##                                 either the propensity model or the outcome
##                                 model is right, and unlike augmented IPW its
##                                 means cannot leave the range of the outcome
##                                 (AIPW's can, for PHQ-9 >= 10, when a few
##                                 weights are large)
##
## How
##   * The propensity model is fitted with the survey weights (Ridgeway et al.
##     2015; DuGoff et al. 2014) and carries the Model 3 covariates at full
##     detail: six-level race, four-level marital status and alcohol, and
##     restricted cubic splines (4 knots at the 5th, 35th, 65th and 95th
##     percentiles; Harrell 2015) for age, income-to-poverty ratio, energy and
##     BMI, so the fit is linear beyond the outer knots and a handful of
##     extreme values cannot bend it. It can afford these terms because its
##     parameters never enter a design-based variance matrix: the quantity
##     whose variance is estimated is a single contrast. Binary exposures use
##     logistic regression, multi-level ones multinomial logistic regression
##     (nnet::multinom, which ships with R).
##   * Weights are survey weight x propensity weight; marginal means are
##     weighted (Hajek) means; contrasts are mean differences (z-scores) or
##     marginal odds ratios and risk differences (PHQ-9 outcomes).
##   * Confidence intervals come from Rao-Wu subbootstrap replicate weights
##     (PARAMS$PS_BOOT, default 200). Each replicate re-fits the propensity
##     model, so the interval includes the uncertainty of that step, and the
##     replicates respect the strata and PSUs. Intervals use the t
##     distribution on the design degrees of freedom, as everywhere else.
##   * Balance is checked with survey-weighted standardized mean differences
##     before and after weighting (target |SMD| < 0.1, between every pair of
##     exposure levels), and overlap with the distribution of the propensity
##     score in each group. A weighted estimate whose groups are not balanced
##     is flagged in the summary and drawn with a dashed interval in Figure
##     PS3: it should not be read as adjusted.
##
## What it does NOT do
##   It rests on the same assumption as Model 3: no unmeasured confounding given
##   the same covariates. It does nothing for reverse causation, unmeasured
##   healthy-user confounding, or misclassification from two recalls. A
##   propensity-weighted odds ratio is a MARGINAL odds ratio, which differs from
##   Model 3's conditional odds ratio even without confounding (odds ratios are
##   non-collapsible); with PHQ-9 >= 10 near 10% the difference is small.
##
## Run
##   After 99_run_all.R (or at least 01_build_data.R):
##     source("<project folder>/R/09_propensity.R")
##   Outputs go to results/propensity/ and never touch the manuscript outputs.
##   Expect several minutes: each replicate re-fits every propensity model.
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

for (.p in c("nnet", "patchwork")) {
  if (!requireNamespace(.p, quietly = TRUE))
    stop(.p, " is required. Run: install.packages('", .p, "')", call. = FALSE)
}

message("\n=== 09_propensity.R (exploratory propensity-score analysis) ===")
.t0 <- Sys.time()

PS_B     <- if (!is.null(PARAMS$PS_BOOT)) PARAMS$PS_BOOT else 200
PS_KNOTS <- if (!is.null(PARAMS$PS_SPLINE_KNOTS)) PARAMS$PS_SPLINE_KNOTS else 4
PS_TRUNC <- if (!is.null(PARAMS$PS_TRUNCATE)) PARAMS$PS_TRUNCATE else c(0.01, 0.99)
PS_DENT  <- isTRUE(PARAMS$PS_ADD_DENTITION)
## Harrell's knot percentiles (Regression Modeling Strategies, 2nd ed., 2015)
KNOT_Q <- list(`3` = c(0.10, 0.50, 0.90), `4` = c(0.05, 0.35, 0.65, 0.95),
               `5` = c(0.05, 0.275, 0.50, 0.725, 0.95))
if (!as.character(PS_KNOTS) %in% names(KNOT_Q))
  stop("PARAMS$PS_SPLINE_KNOTS must be 3, 4 or 5", call. = FALSE)

DIR_PS <- file.path(DIR_RES, "propensity")
dir.create(DIR_PS, showWarnings = FALSE, recursive = TRUE)

d <- readRDS(file.path(DIR_DERIVED, "analytic.rds"))

## =============================================================================
## 1. Specification
## =============================================================================
## Full-detail versions where 01 made them; the collapsed ones otherwise.
pick <- function(full, short) if (full %in% names(d)) full else short
PS_VARS_BASE <- c("AGE", "SEX", pick("RACE_FULL", "RACE"), "CYCLE", "EDUC", "PIR",
                  pick("MARITAL_FULL", "MARITAL"), "LIVE_ALONE", "KCAL", "BMI",
                  "SMOKE", pick("ALCOHOL_FULL", "ALCOHOL"), "PA_CAT",
                  "DIABETES", "HTN", "CVD", "STROKE", "CANCER")
SPLINED <- c("AGE", "PIR", "KCAL", "BMI")

ps_vars <- function(ot) {
  v <- PS_VARS_BASE
  if (ot == "cog") v <- c(v, "CFALANG_F")          # language of testing, as in Model 3
  if (PS_DENT)     v <- c(v, "DENT_FUNC")
  intersect(v, names(d))
}
## Model terms. A natural cubic spline with its boundary knots at the outer
## percentiles is a restricted cubic spline: cubic between the knots, linear
## outside them. The knots are fixed from the analysis sample, once, so every
## bootstrap replicate uses the same basis. A variable with too few distinct
## values for the knots (an integer age top-coded at 80, say) keeps the
## distinct ones, and is entered linearly if fewer than three remain.
ps_terms <- function(ot, dat) {
  v <- ps_vars(ot)
  vapply(v, function(z) {
    if (!z %in% SPLINED) return(z)
    k <- unique(stats::quantile(dat[[z]], KNOT_Q[[as.character(PS_KNOTS)]],
                                names = FALSE, na.rm = TRUE))
    if (length(k) < 3) return(z)
    sprintf("splines::ns(%s, knots = c(%s), Boundary.knots = c(%s))", z,
            paste(sprintf("%.10g", k[-c(1, length(k))]), collapse = ", "),
            paste(sprintf("%.10g", k[c(1, length(k))]), collapse = ", "))
  }, character(1), USE.NAMES = FALSE)
}

EXPOSURES <- list(
  list(id = "any",  var = "NUTS_ANY",  type = "binary", levels = c("None", "Any"),
       label = "Any nuts and seeds vs none"),
  list(id = "cat",  var = "NUTS_CAT",  type = "multi",
       label = "Intake category vs non-consumers"),
  list(id = "dga",  var = "DGA_MET",   type = "binary", levels = c("Not met", "Met"),
       label = "Dietary Guidelines equivalent met vs not"),
  list(id = "days", var = "NUTS_DAYS", type = "multi",
       label = "Days consumed vs neither day"))
EXPOSURES <- Filter(function(e) e$var %in% names(d), EXPOSURES)

OUTCOMES <- tibble::tribble(
  ~outcome,      ~ot,   ~binary, ~label,                           ~primary,
  "DEP_MAJOR",   "dep", TRUE,    "PHQ-9 >= 10",                    TRUE,
  "DEP_ANY",     "dep", TRUE,    "PHQ-9 >= 5",                     FALSE,
  "Z_GLOBAL",    "cog", FALSE,   "Global cognition z-score",       TRUE,
  "Z_CERAD_IMM", "cog", FALSE,   "CERAD immediate recall z-score", FALSE,
  "Z_CERAD_DEL", "cog", FALSE,   "CERAD delayed recall z-score",   FALSE,
  "Z_AFT",       "cog", FALSE,   "Animal Fluency z-score",         FALSE,
  "Z_DSST",      "cog", FALSE,   "Digit Symbol z-score",           FALSE)
OUTCOMES <- OUTCOMES[OUTCOMES$outcome %in% names(d), ]

METHODS <- c(Regression = "Regression (Model 3)",
             Crude      = "Unadjusted (survey-weighted)",
             IPTW       = "IPTW (ATE)",
             IPTW_T     = "IPTW, truncated (ATE)",
             Overlap    = "Overlap weights (ATO)",
             DR         = "Doubly robust (IPWRA, ATE)")
## which balance column judges each weighting method (the doubly robust
## estimate leans on the outcome model as well, so it is not judged on balance)
BAL_OF <- c(IPTW = "smd_iptw", IPTW_T = "smd_trunc", Overlap = "smd_overlap")

## Readable covariate names for the balance table and plot
VAR_LAB <- c(AGE = "Age, years", SEX = "Sex", RACE_FULL = "Race/ethnicity",
             RACE = "Race/ethnicity", CYCLE = "Survey cycle", EDUC = "Education",
             PIR = "Income-to-poverty ratio", MARITAL_FULL = "Marital status",
             MARITAL = "Marital status", LIVE_ALONE = "Lives alone",
             KCAL = "Energy intake, kcal/d", BMI = "Body mass index",
             SMOKE = "Smoking", ALCOHOL_FULL = "Alcohol", ALCOHOL = "Alcohol",
             PA_CAT = "Physical activity", DIABETES = "Diabetes",
             HTN = "Hypertension", CVD = "Cardiovascular disease",
             STROKE = "Stroke", CANCER = "Cancer",
             CFALANG_F = "Language of cognitive testing",
             DENT_FUNC = "Functional dentition")

## Intake-category labels as 01 writes them, e.g. ">0-<0.5 oz-eq/d (<7.1 g/d)"
nice_level <- function(x) {
  x <- as.character(x)
  x <- ifelse(grepl("non-consumer", x, fixed = TRUE), "Non-consumers", x)
  x <- gsub(">=", "\u2265 ", x, fixed = TRUE)
  x <- gsub(">0-<", "> 0 to < ", x, fixed = TRUE)
  x <- gsub("([0-9])-<", "\\1 to < ", x)
  x <- sub(" \\(.*\\)$", "", x)
  x
}
tx <- function(x) gsub("<=", "\u2264", gsub(">=", "\u2265", x, fixed = TRUE), fixed = TRUE)

## =============================================================================
## 2. Samples: the Model 3 complete cases, so every method sees the same people
## =============================================================================
for (ot in c("dep", "cog")) {
  vars <- unique(c(intersect(model_covars("m3", ot), names(d)), ps_vars(ot),
                   vapply(EXPOSURES, `[[`, character(1), "var"),
                   OUTCOMES$outcome[OUTCOMES$ot == ot]))
  d[[paste0("PS_", ot)]] <- d[[if (ot == "dep") "IN_DEP" else "IN_COG"]] %in% TRUE &
    stats::complete.cases(as.data.frame(d)[, vars, drop = FALSE]) &
    !is.na(d$WT_2DAY) & d$WT_2DAY > 0
  cc_m3 <- d[[if (ot == "dep") "IN_DEP" else "IN_COG"]] %in% TRUE &
    stats::complete.cases(as.data.frame(d)[, intersect(model_covars("m3", ot), names(d)),
                                          drop = FALSE])
  message(sprintf("  %s sample: %d participants (Model 3 complete cases: %d)%s",
                  if (ot == "dep") "Depression" else "Cognition",
                  sum(d[[paste0("PS_", ot)]]), sum(cc_m3),
                  if (sum(d[[paste0("PS_", ot)]]) != sum(cc_m3))
                    "  -- differs: the propensity covariates have extra missing values" else ""))
}

des_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WT_2DAY,
                     data = d, nest = TRUE)

## =============================================================================
## 3. Estimation machinery
## =============================================================================
## Propensity probabilities, one column per exposure level. Weights are scaled
## to mean 1 before fitting: glm.fit and nnet both misbehave numerically with
## raw survey weights in the tens of thousands, and scaling does not change the
## weighted maximum-likelihood estimates. Returns NULL when the fit fails.
ps_probs <- function(A, X, w, start = NULL) {
  w <- w / mean(w)
  if (nlevels(A) == 2) {
    y <- as.numeric(A == levels(A)[2])
    f <- tryCatch(suppressWarnings(stats::glm.fit(
      X, y, weights = w, family = stats::quasibinomial(), start = start$glm,
      control = stats::glm.control(maxit = 100))), error = function(e) NULL)
    if (is.null(f) || !isTRUE(f$converged)) return(NULL)
    P <- cbind(1 - f$fitted.values, f$fitted.values)
    keep_attr <- list(coef = f$coefficients)
  } else {
    Xn <- X[, colnames(X) != "(Intercept)", drop = FALSE]
    args <- list(formula = A ~ Xn, weights = w, trace = FALSE, maxit = 2000,
                 MaxNWts = 100000)
    if (!is.null(start$wts)) args$Wts <- start$wts
    f <- tryCatch(suppressWarnings(do.call(nnet::multinom, args)),
                  error = function(e) NULL)
    if (is.null(f) || !identical(as.integer(f$convergence), 0L)) return(NULL)
    P <- stats::fitted(f)
    keep_attr <- list(wts = f$wts)
  }
  P <- matrix(pmin(pmax(as.numeric(P), 1e-8), 1 - 1e-8), nrow = nrow(P))
  colnames(P) <- levels(A)
  for (nm in names(keep_attr)) attr(P, nm) <- keep_attr[[nm]]
  P
}

## Propensity weights. ATE: the marginal share of the level received divided by
## the probability of receiving it (stabilized inverse probability weights).
## ATO: the generalized overlap weight h(x) / e_a(x), h = 1 / sum_k 1/e_k(x),
## which for two levels is 1 - e for the exposed and e for the unexposed
## (Li, Morgan & Zaslavsky 2018; Li & Li 2019).
ps_wts <- function(A, P, estimand, w_s) {
  eA <- P[cbind(seq_along(A), as.integer(A))]
  ## plain vectors: tapply() returns a one-dimensional array, which glm.fit
  ## refuses to multiply by a matrix
  if (estimand == "ATE") {
    marg <- as.numeric(tapply(w_s, A, sum)) / sum(w_s)
    marg[as.integer(A)] / eA
  } else {
    as.numeric((1 / rowSums(1 / P)) / eA)
  }
}

## Weighted (Hajek) mean of y in each exposure level.
hajek <- function(y, A, W) {
  vapply(levels(A), function(a) { i <- A == a; sum(W[i] * y[i]) / sum(W[i]) }, numeric(1))
}

## Stabilized weights capped at the given percentiles of their own
## distribution (recomputed in every replicate, as the weights are).
truncate_w <- function(sw, q = PS_TRUNC) {
  b <- stats::quantile(sw, q, names = FALSE)
  pmin(pmax(sw, b[1]), b[2])
}

## Doubly robust: IPW regression adjustment (Wooldridge 2007; Stata's
## teffects ipwra). The Model 3 outcome model, with the exposure levels as
## main effects, is fitted with the survey x IPTW weights W; each person's
## outcome is then predicted at every exposure level and averaged with the
## survey weights w_s over the whole sample. With a canonical link and an
## indicator for every level, the weighted score equations force the
## IPTW-weighted residuals to sum to zero within each level, which is what
## makes the estimate consistent if either model is right. Its means are
## averages of fitted probabilities, so they stay inside (0, 1).
ipwra <- function(y, A, w_s, W, Xm, family) {
  wt <- as.numeric(W) / mean(W)
  D  <- stats::model.matrix(~ A)[, -1, drop = FALSE]
  f  <- tryCatch(suppressWarnings(stats::glm.fit(
    cbind(Xm, D), y, weights = wt, family = family,
    control = stats::glm.control(maxit = 100))), error = function(e) NULL)
  if (is.null(f) || !isTRUE(f$converged)) return(stats::setNames(rep(NA_real_, nlevels(A)), levels(A)))
  b <- f$coefficients; b[is.na(b)] <- 0
  vapply(levels(A), function(a) {
    Da  <- matrix(as.numeric(levels(A)[-1] == a), nrow(Xm), ncol(D), byrow = TRUE)
    m_a <- family$linkinv(drop(cbind(Xm, Da) %*% b))
    sum(w_s * m_a) / sum(w_s)
  }, numeric(1))
}

## Contrasts of each level against the first, on the analysis scale: a mean
## difference, or a log odds ratio and a risk difference.
contrast_vec <- function(mu, binary, prefix) {
  ref <- mu[1]; out <- numeric(0)
  for (a in names(mu)[-1]) {
    if (binary) {
      out[paste(prefix, a, "logOR", sep = "|")] <- stats::qlogis(mu[a]) - stats::qlogis(ref)
      out[paste(prefix, a, "RD",    sep = "|")] <- mu[a] - ref
    } else {
      out[paste(prefix, a, "diff",  sep = "|")] <- mu[a] - ref
    }
  }
  out
}

## Balance: survey-weighted mean of each covariate (factors as one indicator per
## level; two-level factors as their second level only) and the largest
## absolute standardized difference between any two exposure levels. The
## denominator is fixed at the pooled SD before propensity weighting, so the
## before and after values are on the same scale.
bal_matrix <- function(dat, ot) {
  cols <- list()
  for (v in ps_vars(ot)) {
    x <- dat[[v]]; nm <- if (v %in% names(VAR_LAB)) VAR_LAB[[v]] else v
    if (is.factor(x)) {
      lv <- levels(droplevels(x))
      if (length(lv) == 2) lv <- lv[2]
      for (l in lv) cols[[paste0(nm, ": ", l)]] <- as.numeric(x == l)
    } else {
      cols[[nm]] <- as.numeric(x)
    }
  }
  as.data.frame(cols, check.names = FALSE)
}
wmean <- function(x, w) sum(w * x) / sum(w)
wvar  <- function(x, w) { m <- wmean(x, w); sum(w * (x - m)^2) / sum(w) }
smd_max <- function(x, A, w_den, w) {
  lv <- levels(A); best <- 0
  for (i in seq_len(length(lv) - 1)) for (j in (i + 1):length(lv)) {
    ia <- A == lv[i]; ib <- A == lv[j]
    den <- sqrt((wvar(x[ia], w_den[ia]) + wvar(x[ib], w_den[ib])) / 2)
    if (!is.finite(den) || den <= 0) next
    best <- max(best, abs(wmean(x[ia], w[ia]) - wmean(x[ib], w[ib])) / den)
  }
  best
}

## Kish effective sample size
ess <- function(w) sum(w)^2 / sum(w^2)

## Survey-weighted c-statistic of a binary propensity model: the weighted
## probability that a consumer has a higher score than a non-consumer, ties
## counting one half.
w_auc <- function(e, z, w) {
  o <- order(e); e <- e[o]; z <- z[o]; w <- w[o]
  w0 <- ifelse(z == 0, w, 0); w1 <- ifelse(z == 1, w, 0)
  grp   <- match(e, unique(e))                 # tie groups, in increasing order of e
  g0    <- rowsum(w0, grp)[, 1]                # non-consumer weight in each tie group
  below <- c(0, cumsum(g0))[seq_along(g0)]     # non-consumer weight strictly below
  sum(w1 * (below[grp] + 0.5 * g0[grp])) / (sum(w1) * sum(w0))
}

## Regression (Model 3) estimates of the same contrasts, from the Taylor-series
## design, exactly as the paper computes them.
reg_estimates <- function(des_s, ex, outs, ot) {
  covars <- intersect(model_covars("m3", ot), names(des_s$variables))
  rows <- list()
  for (j in seq_len(nrow(outs))) {
    o <- outs[j, ]
    fit <- tryCatch(survey::svyglm(
      stats::reformulate(c(ex$var, covars), response = o$outcome), design = des_s,
      family = if (o$binary) stats::quasibinomial() else stats::gaussian()),
      error = function(e) NULL)
    if (is.null(fit)) next
    tt <- tidy_svy(fit, exponentiate = o$binary)
    if (ex$type == "binary") {
      tt <- tt[tt$term == ex$var, ]; tt$level <- ex$levels[2]
    } else {
      tt <- tt[startsWith(tt$term, ex$var), ]; tt$level <- substring(tt$term, nchar(ex$var) + 1)
    }
    if (!nrow(tt)) next
    rows[[length(rows) + 1]] <- tibble::tibble(
      outcome = o$outcome, level = tt$level, method = "Regression",
      stat = if (o$binary) "OR" else "diff",
      est = tt$estimate, lo = tt$conf.low, hi = tt$conf.high, p = tt$p.value,
      n_parameters = length(stats::coef(fit)), reps_used = NA_integer_)
  }
  dplyr::bind_rows(rows)
}

## =============================================================================
## 4. Run
## =============================================================================
EST <- list(); BAL <- list(); DIAG <- list(); PSDIST <- list()

for (ot in c("dep", "cog")) {
  flag  <- paste0("PS_", ot)
  des_s <- eval(bquote(subset(des_all, .(as.name(flag)))))
  dat   <- des_s$variables
  stopifnot(nrow(dat) == sum(d[[flag]]))
  dat[] <- lapply(dat, function(x) if (is.factor(x)) droplevels(x) else x)
  w_s   <- as.numeric(stats::weights(des_s))
  dfree <- survey::degf(des_s)
  tq    <- stats::qt(0.975, dfree)
  outs  <- OUTCOMES[OUTCOMES$ot == ot, ]
  Y     <- as.matrix(dat[, outs$outcome, drop = FALSE])
  sample_lab <- if (ot == "dep") "Depression sample" else "Cognition sample"

  ## design matrices, built once: replicates only re-weight rows
  X_ps <- stats::model.matrix(stats::reformulate(ps_terms(ot, dat)), data = dat)
  X_ps <- X_ps[, c(TRUE, apply(X_ps[, -1, drop = FALSE], 2, stats::var) > 0), drop = FALSE]
  X_m3 <- stats::model.matrix(stats::reformulate(intersect(model_covars("m3", ot), names(dat))),
                              data = dat)
  X_m3 <- X_m3[, c(TRUE, apply(X_m3[, -1, drop = FALSE], 2, stats::var) > 0), drop = FALSE]
  B    <- bal_matrix(dat, ot)

  message(sprintf("  %s: propensity model has %d terms (Model 3 outcome model %d); %d replicates",
                  sample_lab, ncol(X_ps), ncol(X_m3), PS_B))
  set.seed(20240501)
  rep_des <- survey::as.svrepdesign(des_s, type = "subbootstrap", replicates = PS_B)
  ## replicate analysis weights (replicate factor x sampling weight), n x B
  W_rep <- as.matrix(stats::weights(rep_des, type = "analysis"))
  stopifnot(nrow(W_rep) == nrow(dat), ncol(W_rep) == PS_B)

  for (ex in EXPOSURES) {
    A <- if (ex$type == "binary")
           factor(dat[[ex$var]], levels = c(0, 1), labels = ex$levels)
         else droplevels(dat[[ex$var]])
    if (any(table(A) < 30)) {
      message("  - skipped ", ex$id, " in the ", sample_lab, ": a level has fewer than 30 participants")
      next
    }

    ## full-sample fit: starting values for the replicates, and diagnostics
    P_full <- ps_probs(A, X_ps, w_s)
    if (is.null(P_full)) {
      message("  ! propensity model did not converge: ", ex$id, ", ", sample_lab); next
    }
    start <- list(glm = attr(P_full, "coef"), wts = attr(P_full, "wts"))
    if (!is.null(start$glm)) start$glm[is.na(start$glm)] <- 0

    est_fun <- function(w) {
      keep <- w > 0
      Ak <- A[keep]
      if (any(table(Ak) == 0)) return(NULL)
      P <- ps_probs(Ak, X_ps[keep, , drop = FALSE], w[keep], start = start)
      if (is.null(P)) P <- ps_probs(Ak, X_ps[keep, , drop = FALSE], w[keep])
      if (is.null(P)) return(NULL)
      ws <- w[keep]
      sw    <- ps_wts(Ak, P, "ATE", ws)
      W_ate <- ws * sw
      W_tr  <- ws * truncate_w(sw)
      W_ato <- ws * ps_wts(Ak, P, "ATO", ws)
      out <- numeric(0)
      for (j in seq_len(nrow(outs))) {
        y   <- Y[keep, j]; bin <- outs$binary[j]
        fam <- if (bin) stats::quasibinomial() else stats::gaussian()
        mu  <- list(Crude   = hajek(y, Ak, ws),
                    IPTW    = hajek(y, Ak, W_ate),
                    IPTW_T  = hajek(y, Ak, W_tr),
                    Overlap = hajek(y, Ak, W_ato),
                    DR      = ipwra(y, Ak, ws, W_ate, X_m3[keep, , drop = FALSE], fam))
        for (m in names(mu))
          out <- c(out, contrast_vec(mu[[m]], bin, paste(outs$outcome[j], m, sep = "|")))
      }
      out
    }

    full <- est_fun(w_s)
    if (is.null(full) || !length(full)) {
      message("  ! no estimates for ", ex$id, " in the ", sample_lab); next
    }
    n_theta <- length(full)
    theta <- function(w) {
      v <- est_fun(w)
      if (is.null(v) || length(v) != n_theta) rep(NA_real_, n_theta) else v
    }
    t_ex <- Sys.time()
    ## one estimate vector per replicate. The loop is written out rather than
    ## left to survey::withReplicates(), which stops when every replicate has
    ## a missing value somewhere; here a missing value costs only that cell.
    reps <- t(vapply(seq_len(ncol(W_rep)), function(r) theta(W_rep[, r]), numeric(n_theta)))
    ## subbootstrap replicates: the variance is the sample variance of the
    ## replicate estimates (scale 1/(R - 1), rscales 1), so dropping a failed
    ## replicate just reduces R
    se  <- apply(reps, 2, stats::sd, na.rm = TRUE)
    nok <- colSums(!is.na(reps))
    message(sprintf("    %-5s %s: %d of %d replicates usable (%.1f min)", ex$id, sample_lab,
                    min(nok), PS_B, as.numeric(difftime(Sys.time(), t_ex, units = "mins"))))

    key <- do.call(rbind, strsplit(names(full), "|", fixed = TRUE))
    ps_rows <- tibble::tibble(outcome = key[, 1], method = key[, 2], level = key[, 3],
                              stat = key[, 4], b = unname(full), se = unname(se),
                              reps_used = unname(nok)) |>
      dplyr::mutate(
        lo_b = b - tq * se, hi_b = b + tq * se,
        p    = 2 * stats::pt(-abs(b / se), dfree),
        est  = ifelse(stat == "logOR", exp(b), b),
        lo   = ifelse(stat == "logOR", exp(lo_b), lo_b),
        hi   = ifelse(stat == "logOR", exp(hi_b), hi_b),
        stat = ifelse(stat == "logOR", "OR", stat),
        n_parameters = ncol(X_ps)) |>
      dplyr::select(outcome, level, method, stat, est, lo, hi, p, n_parameters, reps_used)

    reg_rows <- reg_estimates(des_s, ex, outs, ot)
    EST[[paste(ot, ex$id)]] <- dplyr::bind_rows(reg_rows, ps_rows) |>
      dplyr::mutate(sample = sample_lab, exposure = ex$label, exposure_id = ex$id,
                    n = nrow(dat))

    ## ---- diagnostics on the full sample ------------------------------------
    sw_ate <- ps_wts(A, P_full, "ATE", w_s)          # stabilized IPT weight alone
    sw_tr  <- truncate_w(sw_ate)
    W_ate <- w_s * sw_ate
    W_tr  <- w_s * sw_tr
    W_ato <- w_s * ps_wts(A, P_full, "ATO", w_s)
    BAL[[paste(ot, ex$id)]] <- tibble::tibble(
      sample = sample_lab, exposure = ex$label, exposure_id = ex$id,
      covariate = names(B),
      smd_before  = vapply(B, smd_max, numeric(1), A = A, w_den = w_s, w = w_s),
      smd_iptw    = vapply(B, smd_max, numeric(1), A = A, w_den = w_s, w = W_ate),
      smd_trunc   = vapply(B, smd_max, numeric(1), A = A, w_den = w_s, w = W_tr),
      smd_overlap = vapply(B, smd_max, numeric(1), A = A, w_den = w_s, w = W_ato))

    eA <- P_full[cbind(seq_along(A), as.integer(A))]
    DIAG[[paste(ot, ex$id)]] <- tibble::tibble(
      sample = sample_lab, exposure = ex$label, exposure_id = ex$id,
      level = levels(A),
      n = as.integer(table(A)),
      weighted_pct = as.numeric(round(100 * tapply(w_s, A, sum) / sum(w_s), 1)),
      ps_own_level_p01 = unname(round(vapply(levels(A), function(a)
        wtd_quantile(eA[A == a], w_s[A == a], 0.01), numeric(1)), 3)),
      ps_own_level_min = as.numeric(round(tapply(eA, A, min), 4)),
      ess_survey  = as.numeric(round(tapply(w_s,   A, ess))),
      ess_iptw    = as.numeric(round(tapply(W_ate, A, ess))),
      ess_trunc   = as.numeric(round(tapply(W_tr,  A, ess))),
      ess_overlap = as.numeric(round(tapply(W_ato, A, ess))),
      max_stabilized_iptw = as.numeric(round(tapply(sw_ate, A, max), 1)),
      trunc_bounds = paste(sprintf("%.2f", range(sw_tr)), collapse = " to "),
      n_truncated  = as.integer(tapply(sw_ate != sw_tr, A, sum)),
      top1pct_weight_share = as.numeric(round(100 * tapply(W_ate, A, function(w)
        sum(sort(w, decreasing = TRUE)[seq_len(max(1, ceiling(0.01 * length(w))))]) / sum(w)), 1)),
      auc = if (nlevels(A) == 2)
              round(w_auc(P_full[, 2], as.integer(A) - 1L, w_s), 3) else NA_real_,
      pct_ps_outside_05_95 = if (nlevels(A) == 2)
              round(100 * mean(P_full[, 2] < 0.05 | P_full[, 2] > 0.95), 1) else NA_real_,
      max_smd_before  = round(max(BAL[[paste(ot, ex$id)]]$smd_before), 3),
      max_smd_iptw    = round(max(BAL[[paste(ot, ex$id)]]$smd_iptw), 3),
      max_smd_trunc   = round(max(BAL[[paste(ot, ex$id)]]$smd_trunc), 3),
      max_smd_overlap = round(max(BAL[[paste(ot, ex$id)]]$smd_overlap), 3))

    if (ex$type == "binary")
      PSDIST[[paste(ot, ex$id)]] <- tibble::tibble(sample = sample_lab, exposure_id = ex$id,
                                                   group = A, ps = P_full[, 2], w = w_s)
  }
}

est <- dplyr::bind_rows(EST)
bal <- dplyr::bind_rows(BAL)
dgn <- dplyr::bind_rows(DIAG)
psd <- dplyr::bind_rows(PSDIST)

if (!nrow(est)) stop("No propensity-score estimates were produced; see the messages above.")

## =============================================================================
## 5. Tables
## =============================================================================
## Balance achieved? Judged per exposure and weighting method by the largest
## |SMD| over all covariates and all pairs of exposure levels.
bal_max <- dplyr::distinct(dgn, sample, exposure_id, max_smd_iptw, max_smd_trunc,
                           max_smd_overlap)
est <- est |>
  dplyr::left_join(dplyr::select(OUTCOMES, outcome, outcome_label = label, primary),
                   by = "outcome") |>
  dplyr::left_join(bal_max, by = c("sample", "exposure_id")) |>
  dplyr::mutate(
    max_smd = dplyr::case_when(method == "IPTW"    ~ max_smd_iptw,
                               method == "IPTW_T"  ~ max_smd_trunc,
                               method == "Overlap" ~ max_smd_overlap,
                               TRUE ~ NA_real_),
    balanced = is.na(max_smd) | max_smd < 0.1) |>
  dplyr::select(-max_smd_iptw, -max_smd_trunc, -max_smd_overlap) |>
  dplyr::mutate(
    method_label = unname(METHODS[method]),
    scale = dplyr::case_when(stat == "OR" ~ "Odds ratio", stat == "RD" ~ "Risk difference",
                             TRUE ~ "Difference, SD"),
    contrast = paste0(nice_level(level), " vs ",
                      dplyr::case_when(exposure_id == "any"  ~ "none",
                                       exposure_id == "dga"  ~ "not met",
                                       exposure_id == "cat"  ~ "non-consumers",
                                       exposure_id == "days" ~ "neither day",
                                       TRUE ~ "reference")),
    contrast = ifelse(exposure_id == "dga", "Met vs not met", contrast),
    contrast = ifelse(exposure_id == "any", "Any vs none", contrast),
    Estimate_CI = ifelse(stat == "RD",
                         fmt_ci(100 * est, 100 * lo, 100 * hi, 1),
                         fmt_ci(est, lo, hi, 3)),
    P = fmt_p(p))

out_est <- est |>
  dplyr::transmute(Sample = sample, Outcome = outcome_label, Primary = primary,
                   Exposure = exposure, Contrast = contrast, Method = method_label,
                   Scale = ifelse(stat == "RD", "Risk difference, percentage points", scale),
                   Estimate_CI, P, n, Replicates_used = reps_used,
                   `Max |SMD| after weighting` = max_smd,
                   `Groups balanced (all |SMD| < 0.1)` = ifelse(is.na(max_smd), NA_character_,
                                                                ifelse(balanced, "Yes", "No")),
                   est = round(est, 4), lo = round(lo, 4), hi = round(hi, 4))

out_bal <- bal |>
  dplyr::mutate(dplyr::across(dplyr::starts_with("smd_"), ~ round(.x, 3))) |>
  dplyr::rename(Sample = sample, Exposure = exposure, Covariate = covariate,
                `|SMD| before weighting` = smd_before,
                `|SMD| after IPTW` = smd_iptw,
                `|SMD| after truncated IPTW` = smd_trunc,
                `|SMD| after overlap weighting` = smd_overlap) |>
  dplyr::select(-exposure_id)

out_dgn <- dgn |>
  dplyr::rename(Sample = sample, Exposure = exposure, Level = level, `No. of participants` = n,
                `Weighted %` = weighted_pct,
                `PS for level received, 1st percentile` = ps_own_level_p01,
                `PS for level received, minimum` = ps_own_level_min,
                `Effective n, survey weights` = ess_survey,
                `Effective n, IPTW` = ess_iptw,
                `Effective n, truncated IPTW` = ess_trunc,
                `Effective n, overlap weights` = ess_overlap,
                `Largest stabilized IPT weight` = max_stabilized_iptw,
                `Truncation bounds, stabilized weight` = trunc_bounds,
                `No. of weights truncated` = n_truncated,
                `Share of weight in top 1%, IPTW` = top1pct_weight_share,
                `C-statistic of PS model` = auc,
                `% with PS < 0.05 or > 0.95` = pct_ps_outside_05_95,
                `Max |SMD| before` = max_smd_before,
                `Max |SMD| after IPTW` = max_smd_iptw,
                `Max |SMD| after truncated IPTW` = max_smd_trunc,
                `Max |SMD| after overlap` = max_smd_overlap) |>
  dplyr::mutate(Level = nice_level(Level)) |>
  dplyr::select(-exposure_id)

utils::write.csv(out_est, file.path(DIR_PS, "PS_estimates.csv"), row.names = FALSE)
utils::write.csv(out_bal, file.path(DIR_PS, "PS_balance.csv"), row.names = FALSE)
utils::write.csv(out_dgn, file.path(DIR_PS, "PS_diagnostics.csv"), row.names = FALSE)
writexl::write_xlsx(list(Estimates = out_est, Balance = out_bal, Diagnostics = out_dgn),
                    file.path(DIR_PS, "Propensity_results.xlsx"))
saveRDS(list(estimates = est, balance = bal, diagnostics = dgn, ps = psd,
             settings = list(B = PS_B, spline_knots = PS_KNOTS, truncation = PS_TRUNC,
                             dentition = PS_DENT,
                             ps_vars = list(dep = ps_vars("dep"), cog = ps_vars("cog")))),
        file.path(DIR_DERIVED, "propensity.rds"))
message("  wrote  propensity/PS_estimates.csv, PS_balance.csv, PS_diagnostics.csv, ",
        "Propensity_results.xlsx")

## =============================================================================
## 6. Figures (same standard as 06: fixed sizes, type at final size, no grid)
## =============================================================================
## Figure labels (the estimands are given in the legend text of the paper and
## in PS_summary.md; the full names would not fit on one legend row)
FIG_M <- c(Regression = "Regression (Model 3)", IPTW = "IPTW", IPTW_T = "IPTW, truncated",
           Overlap = "Overlap weights", DR = "Doubly robust (IPWRA)")
PAL_M <- stats::setNames(c("#7A7A7A", "#2C6E49", "#2C6E49", "#0072B2", "#D55E00"), FIG_M)
SHP_M <- stats::setNames(c(21, 16, 23, 17, 15), FIG_M)
SAMPLE_ORDER <- c("Depression sample", "Cognition sample")

theme_ps <- function() {
  ggplot2::theme_classic(base_size = 8, base_family = "sans") +
    ggplot2::theme(
      axis.line  = ggplot2::element_line(colour = "black", linewidth = 0.35),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.35),
      axis.text  = ggplot2::element_text(colour = "black", size = 7),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0, size = 8),
      strip.placement = "outside",
      legend.position = "bottom", legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 7),
      legend.key.size = ggplot2::unit(3.2, "mm"),
      plot.tag = ggplot2::element_text(face = "bold", size = 10),
      plot.tag.position = "topleft",
      plot.margin = ggplot2::margin(2, 3, 1.5, 1.5, unit = "mm"))
}

ps_save <- function(p, name, w_mm, h_mm) {
  png_path <- file.path(DIR_PS, paste0(name, ".png"))
  ok <- FALSE
  if (requireNamespace("ragg", quietly = TRUE)) {
    ok <- tryCatch({ ggplot2::ggsave(png_path, p, width = w_mm, height = h_mm, units = "mm",
                                     dpi = PARAMS$FIG_DPI, bg = "white", device = ragg::agg_png)
                     TRUE }, error = function(e) FALSE)
  }
  if (!ok) ggplot2::ggsave(png_path, p, width = w_mm, height = h_mm, units = "mm",
                           dpi = PARAMS$FIG_DPI, bg = "white")
  if (isTRUE(PARAMS$FIG_PDF)) {
    pdf_path <- file.path(DIR_PS, paste0(name, ".pdf"))
    ok <- tryCatch({ ggplot2::ggsave(pdf_path, p, width = w_mm, height = h_mm, units = "mm",
                                     bg = "white", device = grDevices::cairo_pdf); TRUE },
                   error = function(e) FALSE)
    if (!ok) ggplot2::ggsave(pdf_path, p, width = w_mm, height = h_mm, units = "mm", bg = "white")
  }
  message("  wrote  propensity/", name, ".png", if (isTRUE(PARAMS$FIG_PDF)) " + .pdf" else "")
}

## ---- PS1. Overlap of the propensity score, any vs none ----------------------
if (nrow(psd)) {
  ov <- dplyr::filter(psd, exposure_id == "any")
  brks <- seq(0, 1, by = 0.025)
  hist_df <- ov |>
    dplyr::mutate(bin = cut(ps, brks, include.lowest = TRUE)) |>
    dplyr::group_by(sample, group, bin) |>
    dplyr::summarise(w = sum(w), .groups = "drop") |>
    dplyr::group_by(sample, group) |>
    dplyr::mutate(share = 100 * w / sum(w)) |>
    dplyr::ungroup() |>
    dplyr::mutate(mid = (brks[-length(brks)] + 0.0125)[as.integer(bin)],
                  share = ifelse(group == "Any", share, -share))
  mk_ov <- function(s, tag) {
    h <- dplyr::filter(hist_df, sample == s)
    lim <- max(abs(h$share)) * 1.1
    ggplot2::ggplot(h, ggplot2::aes(x = mid, y = share, fill = group)) +
      ggplot2::geom_col(width = 0.025, colour = "white", linewidth = 0.15) +
      ggplot2::geom_hline(yintercept = 0, colour = "black", linewidth = 0.3) +
      ggplot2::annotate("text", x = 0.02, y = lim * 0.92, label = "Consumers", hjust = 0,
                        size = 7 / ggplot2::.pt) +
      ggplot2::annotate("text", x = 0.02, y = -lim * 0.92, label = "Non-consumers", hjust = 0,
                        size = 7 / ggplot2::.pt) +
      ggplot2::scale_fill_manual(values = c(None = "#A9A9A9", Any = "#2C6E49"), guide = "none") +
      ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0),
                                  labels = function(b) format(b, drop0trailing = TRUE)) +
      ggplot2::scale_y_continuous(limits = c(-lim, lim), labels = function(b) abs(b)) +
      ggplot2::labs(x = "Propensity score: probability of eating any nuts or seeds",
                    y = "Weighted % of group", tag = tag, subtitle = s) +
      theme_ps() +
      ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 8, face = "bold"))
  }
  sams <- intersect(SAMPLE_ORDER, unique(hist_df$sample))
  p1 <- patchwork::wrap_plots(lapply(seq_along(sams), function(i) mk_ov(sams[i], LETTERS[i])),
                              nrow = 1)
  ps_save(p1, "FigurePS1_overlap", 180, 70)
}

## ---- PS2. Balance (Love plot), any vs none ----------------------------------
lb <- dplyr::filter(bal, exposure_id == "any")
if (nrow(lb)) {
  ord <- lb |> dplyr::group_by(covariate) |> dplyr::summarise(m = max(smd_before)) |>
    dplyr::arrange(m)
  long <- tidyr::pivot_longer(lb, c(smd_before, smd_iptw, smd_overlap),
                              names_to = "when", values_to = "smd") |>
    dplyr::mutate(when = factor(when, levels = c("smd_before", "smd_iptw", "smd_overlap"),
                                labels = c("Before weighting", "IPTW (ATE)",
                                           "Overlap weights (ATO)")),
                  covariate = factor(covariate, levels = ord$covariate))
  mk_love <- function(s, tag, show_y) {
    ggplot2::ggplot(dplyr::filter(long, sample == s),
                    ggplot2::aes(x = smd, y = covariate, colour = when, shape = when)) +
      ggplot2::geom_vline(xintercept = 0.1, linetype = "22", colour = "grey40", linewidth = 0.35) +
      ggplot2::geom_point(size = 1.5, stroke = 0.5) +
      ggplot2::scale_colour_manual(values = c("Before weighting" = "#7A7A7A",
                                              "IPTW (ATE)" = "#2C6E49",
                                              "Overlap weights (ATO)" = "#0072B2")) +
      ggplot2::scale_shape_manual(values = c("Before weighting" = 21, "IPTW (ATE)" = 16,
                                             "Overlap weights (ATO)" = 17)) +
      ## a little room left of zero, so a point at exactly 0 is drawn whole
      ggplot2::scale_x_continuous(limits = c(0, max(0.12, max(long$smd) * 1.05)),
                                  expand = ggplot2::expansion(add = c(0.012, 0.005))) +
      ## the same rows in both panels (a covariate that does not apply to one
      ## sample, such as language of testing, is an empty row there), so the
      ## labels on the left panel serve the right one too
      ggplot2::scale_y_discrete(drop = FALSE) +
      ggplot2::labs(x = "Absolute standardized mean difference", y = NULL, tag = tag,
                    subtitle = s) +
      theme_ps() +
      ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank(),
                     axis.text.y = if (show_y) ggplot2::element_text(size = 7)
                                   else ggplot2::element_blank(),
                     ## subtitle set beside the panel tag, not under it
                     plot.title.position = "plot",
                     plot.subtitle = ggplot2::element_text(size = 8, face = "bold",
                                                           margin = ggplot2::margin(l = 14, b = 3)),
                     panel.grid.major.y = ggplot2::element_line(colour = "grey93",
                                                                linewidth = 0.25))
  }
  sams <- intersect(SAMPLE_ORDER, unique(long$sample))
  p2 <- patchwork::wrap_plots(lapply(seq_along(sams), function(i)
                                mk_love(sams[i], LETTERS[i], show_y = i == 1)),
                              nrow = 1, guides = "collect") +
    patchwork::plot_annotation(theme = ggplot2::theme(legend.position = "bottom"))
  ps_save(p2, "FigurePS2_balance", 180, min(225, 4.0 * dplyr::n_distinct(long$covariate) + 30))
}

## ---- PS3. The estimates, method by method, primary outcomes -----------------
fe <- est |>
  dplyr::filter(primary, method != "Crude", stat %in% c("OR", "diff")) |>
  dplyr::mutate(method_label = factor(unname(FIG_M[method]), levels = unname(FIG_M)),
                bal = factor(ifelse(balanced, "ok", "poor"), levels = c("ok", "poor")),
                group = factor(c(any = "Any consumption", cat = "Intake category",
                                 dga = "Dietary Guidelines", days = "Days consumed")[exposure_id],
                               levels = c("Any consumption", "Intake category",
                                          "Dietary Guidelines", "Days consumed")),
                row = dplyr::case_when(exposure_id == "any" ~ "Any vs none",
                                       exposure_id == "dga" ~ "Met vs not met",
                                       TRUE ~ nice_level(level)))
if (nrow(fe)) {
  ## one row position per contrast, shared by both panels so they line up
  rows_tab <- dplyr::distinct(fe, group, row) |> dplyr::arrange(group)
  rows_tab$y0 <- rev(seq_len(nrow(rows_tab)))
  mk_est <- function(o, tag, show_y = TRUE) {
    df <- dplyr::filter(fe, outcome == o)
    if (!nrow(df)) return(NULL)
    is_or <- df$stat[1] == "OR"
    ## manual vertical dodge: one position per contrast, unique across the
    ## facets so one set of axis labels serves them all, one offset per method
    off <- seq(0.32, -0.32, length.out = length(FIG_M))[as.integer(df$method_label)]
    df <- dplyr::left_join(df, rows_tab, by = c("group", "row")) |>
      dplyr::mutate(y = y0 + off)
    labs_df <- rows_tab
    p <- ggplot2::ggplot(df, ggplot2::aes(x = est, y = y, colour = method_label,
                                          shape = method_label)) +
      ggplot2::geom_vline(xintercept = if (is_or) 1 else 0, linetype = "22",
                          colour = "grey40", linewidth = 0.35) +
      ## dashed interval: the weighting left some covariate unbalanced
      ggplot2::geom_segment(ggplot2::aes(x = lo, xend = hi, yend = y, linetype = bal),
                            linewidth = 0.45) +
      ggplot2::geom_point(size = 1.4, fill = "white", stroke = 0.5) +
      ggplot2::scale_colour_manual(values = PAL_M, drop = FALSE,
                                   guide = ggplot2::guide_legend(nrow = 1, order = 1)) +
      ggplot2::scale_shape_manual(values = SHP_M, drop = FALSE,
                                  guide = ggplot2::guide_legend(nrow = 1, order = 1)) +
      ggplot2::scale_linetype_manual(
        values = c(ok = "solid", poor = "22"), breaks = "poor",
        labels = "Weighted groups not balanced (some |SMD| \u2265 0.1)",
        guide = ggplot2::guide_legend(order = 2,
                                      override.aes = list(colour = "black", shape = NA))) +
      ggplot2::scale_y_continuous(breaks = labs_df$y0, labels = labs_df$row,
                                  expand = ggplot2::expansion(add = 0.5)) +
      ggplot2::facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
      ggplot2::labs(x = if (is_or) "Odds ratio (95% CI)" else "Difference, SD (95% CI)",
                    y = NULL, tag = tag, subtitle = tx(df$outcome_label[1])) +
      theme_ps() +
      ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank(),
                     axis.text.y = if (show_y) ggplot2::element_text(size = 7)
                                   else ggplot2::element_blank(),
                     strip.text.y.left = if (show_y)
                       ggplot2::element_text(angle = 0, face = "bold", hjust = 1, size = 7)
                       else ggplot2::element_blank(),
                     plot.title.position = "plot",
                     plot.subtitle = ggplot2::element_text(size = 8, face = "bold",
                                                           margin = ggplot2::margin(l = 14, b = 3)),
                     panel.spacing.y = ggplot2::unit(1.5, "mm"))
    if (is_or) {
      ## ticks evenly spaced on the log scale: doublings over a wide range,
      ## finer steps over a narrow one, so the labels never collide
      rng <- range(c(df$lo, df$hi, 1), na.rm = TRUE)
      cand <- if (rng[2] / rng[1] > 8) 2^(-4:4)
              else c(0.25, 0.5, 0.67, 1, 1.5, 2, 4)
      p <- p + ggplot2::scale_x_log10(breaks = cand[cand >= rng[1] / 1.05 & cand <= rng[2] * 1.05],
                                      labels = function(b) format(b, drop0trailing = TRUE))
    }
    p
  }
  pp <- Filter(Negate(is.null), list(mk_est("DEP_MAJOR", "A"),
                                     mk_est("Z_GLOBAL", "B", show_y = FALSE)))
  if (length(pp)) {
    p3 <- patchwork::wrap_plots(pp, nrow = 1, guides = "collect") +
      patchwork::plot_annotation(theme = ggplot2::theme(legend.position = "bottom",
                                                        legend.box = "vertical",
                                                        legend.spacing.y = ggplot2::unit(0.5, "mm")))
    n_rows <- dplyr::n_distinct(paste(fe$group, fe$row))
    ps_save(p3, "FigurePS3_estimates", 180, 16 * n_rows + 34)
  }
}

## =============================================================================
## 7. A short written summary, generated from the numbers
## =============================================================================
## Rows of the summary table. A weighted estimate whose groups were left
## unbalanced carries a dagger.
fmt_row <- function(o, ex_id, lev = NULL) {
  r <- est[est$outcome == o & est$exposure_id == ex_id & est$stat %in% c("OR", "diff"), ]
  if (!is.null(lev)) r <- r[r$level == lev, ]
  if (!nrow(r)) return(NULL)
  v <- stats::setNames(paste0(r$Estimate_CI, ifelse(r$balanced, "", " \u2020")), r$method)
  paste0("| ", tx(r$outcome_label[1]), " | ", r$contrast[1], " | ",
         paste(vapply(names(METHODS), function(m) if (m %in% names(v)) v[[m]] else "",
                      character(1)), collapse = " | "), " |")
}
ex_ids <- vapply(EXPOSURES, `[[`, character(1), "id")
## 0.01 -> "1st", 0.99 -> "99th"
pct_ord <- function(p) vapply(100 * p, function(x) {
  if (x != round(x)) return(paste0(format(x), "th"))
  paste0(x, if (x %% 100 %in% 11:13) "th"
            else c("th", "st", "nd", "rd", rep("th", 6))[x %% 10 + 1])
}, character(1))
summ_rows <- unlist(lapply(ex_ids, function(x)
  unlist(lapply(unique(est$level[est$exposure_id == x]), function(l)
    c(fmt_row("DEP_MAJOR", x, l), fmt_row("Z_GLOBAL", x, l))))))

## Balance and weights, every exposure
bal_tab <- dgn |>
  dplyr::group_by(sample, exposure, exposure_id) |>
  dplyr::summarise(before = max_smd_before[1], iptw = max_smd_iptw[1],
                   trunc = max_smd_trunc[1], ato = max_smd_overlap[1],
                   maxw = max(max_stabilized_iptw), ess_i = min(ess_iptw),
                   ess_t = min(ess_trunc), auc = auc[1], extreme = pct_ps_outside_05_95[1],
                   .groups = "drop") |>
  dplyr::arrange(match(sample, SAMPLE_ORDER), match(exposure_id, ex_ids))
f3 <- function(x) ifelse(x < 0.1, sprintf("%.3f", x), sprintf("**%.3f**", x))
bal_lines <- c(
  "| Sample | Exposure | Before | IPTW | IPTW, truncated | Overlap | Largest stabilized weight | Smallest effective n, IPTW / truncated | C-statistic | % with PS < 0.05 or > 0.95 |",
  "|---|---|---|---|---|---|---|---|---|---|",
  sprintf("| %s | %s | %s | %s | %s | %s | %.1f | %d / %d | %s | %s |",
          sub(" sample", "", bal_tab$sample), bal_tab$exposure, f3(bal_tab$before),
          f3(bal_tab$iptw), f3(bal_tab$trunc), f3(bal_tab$ato), bal_tab$maxw,
          as.integer(bal_tab$ess_i), as.integer(bal_tab$ess_t),
          ifelse(is.na(bal_tab$auc), "\u2013", sprintf("%.3f", bal_tab$auc)),
          ifelse(is.na(bal_tab$extreme), "\u2013", sprintf("%.1f", bal_tab$extreme))))

md <- c(
  "# Propensity-score analysis (exploratory)", "",
  paste0("Generated by 09_propensity.R on ", format(Sys.Date()), ". ", PS_B,
         " Rao-Wu subbootstrap replicates, each re-fitting the propensity model. ",
         "Propensity model: the Model 3 covariates at full detail, with restricted cubic ",
         "splines (", PS_KNOTS, " knots at Harrell's percentiles) for age, income-to-poverty ",
         "ratio, energy and BMI", if (PS_DENT) ", plus functional dentition" else "",
         ". Truncated IPTW caps the stabilized weights at their ",
         paste(pct_ord(PS_TRUNC), collapse = " and "), " percentiles."), "",
  "## Primary outcomes", "",
  paste0("| Outcome | Contrast | ", paste(unname(METHODS), collapse = " | "), " |"),
  paste0("|", paste(rep("---", length(METHODS) + 2), collapse = "|"), "|"),
  summ_rows, "",
  "PHQ-9 rows are odds ratios (the regression OR is conditional, the weighted ORs marginal);",
  "cognition rows are differences in SD units. 95% CIs in parentheses.",
  paste0("\u2020 The weighting left at least one covariate with |SMD| \u2265 0.1 between two ",
         "exposure groups (table below): read that estimate as not fully adjusted."), "",
  "## Balance and weights", "",
  "Largest |SMD| over all covariates and all pairs of exposure levels (bold: 0.1 or more).", "",
  bal_lines, "",
  "## How to read this", "",
  paste0("- Where the balanced weighted estimates and the doubly robust estimate agree with ",
         "the regression estimate, the finding does not depend on how Model 3 enters the ",
         "covariates. Where they disagree, look first at balance and at the largest weights ",
         "(PS_balance.csv, PS_diagnostics.csv)."),
  paste0("- Truncation trades a little bias for less variance; if truncated and untruncated ",
         "IPTW differ, a few participants with very large weights are driving the untruncated ",
         "estimate (PS_diagnostics.csv lists the largest weight per group)."),
  paste0("- The doubly robust estimate (IPW regression adjustment) is consistent if either ",
         "the propensity model or the Model 3 outcome model is correct; it is not judged on ",
         "balance."),
  paste0("- Every method here assumes no unmeasured confounding given the same covariates. ",
         "Agreement between them is evidence about modelling, not about causation."),
  paste0("- Figures: FigurePS1_overlap (propensity score by group, any vs none), ",
         "FigurePS2_balance (standardized differences before and after weighting, any vs ",
         "none), FigurePS3_estimates (each contrast by method, primary outcomes; dashed ",
         "intervals mark unbalanced weighted estimates)."))
writeLines(enc2utf8(md), file.path(DIR_PS, "PS_summary.md"), useBytes = TRUE)
message("  wrote  propensity/PS_summary.md")

message(sprintf("09_propensity.R complete in %.1f minutes. Results in: %s",
                as.numeric(difftime(Sys.time(), .t0, units = "mins")), DIR_PS))
