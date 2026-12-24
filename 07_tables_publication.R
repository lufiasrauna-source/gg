## =============================================================================
## 07_tables_publication.R
## Turns the analysis tables in results/tables/ into submission-ready Word
## tables in results/manuscript/.
##
## Nothing here recomputes a number. It reads the CSVs that 01-05 wrote and
## changes only presentation: titles, spanning headers, typography, footnotes,
## and the removal of columns that exist for the analyst rather than the reader.
## If a value differs between results/tables/ and results/manuscript/, that is a
## bug in this script, not a difference of opinion about the analysis.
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

message("\n=== 07_tables_publication.R ===")

DIR_MS <- file.path(PROJ_DIR, "results", "manuscript")
dir.create(DIR_MS, showWarnings = FALSE, recursive = TRUE)

HAVE_FT <- requireNamespace("flextable", quietly = TRUE) &&
           requireNamespace("officer",   quietly = TRUE)
if (!HAVE_FT) {
  message("Installing flextable and officer ...")
  try(install.packages(c("flextable", "officer"),
                       repos = "https://cloud.r-project.org"), silent = TRUE)
  HAVE_FT <- requireNamespace("flextable", quietly = TRUE) &&
             requireNamespace("officer",   quietly = TRUE)
}
if (!HAVE_FT)
  message("  flextable/officer unavailable; writing formatted HTML instead of .docx")

## ---- Typography -------------------------------------------------------------
## Journals expect real symbols, not their ASCII stand-ins. The tricky part is
## that a hyphen means three different things in these tables: a range (60-69),
## a minus sign (-0.02), and an ordinary hyphen (Non-Hispanic, PHQ-9). The
## lookarounds below distinguish them; all three cases are covered by tests.
typo <- function(x) {
  x <- as.character(x)
  x <- gsub(">=", "\u2265", x, fixed = TRUE)
  x <- gsub("<=", "\u2264", x, fixed = TRUE)
  x <- gsub("(?<=[0-9])-(?=[<0-9])", "\u2013", x, perl = TRUE)   # range
  x <- gsub("(?<![A-Za-z0-9])-(?=[0-9.])", "\u2212", x, perl = TRUE)  # minus
  x
}

clean_df <- function(df) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  for (j in seq_along(df)) {
    df[[j]] <- typo(df[[j]])
    df[[j]] <- ifelse(is.na(df[[j]]) | df[[j]] == "NA", "", df[[j]])
  }
  df
}

#' Mark the reference row of a model table.
#'
#' These tables carry the reference category as an estimate with no interval.
#' Left blank it reads as a missing result; filled with an em dash it reads as
#' "not applicable", which is also wrong. "Reference" is what it means.
mark_reference <- function(df) {
  if (!all(c("Estimate", "CI") %in% names(df))) return(df)
  is_ref <- trimws(df$CI) == "" & trimws(df$Estimate) != ""
  df$CI[is_ref] <- "Reference"
  df
}

## ---- Table numbering --------------------------------------------------------
## What each output file is called in the manuscript lives in TABLE_NUMBERING
## in 00_setup.R, because 06_figures.R needs the same numbers for the
## cross-references inside figure legends. Edit it there; nothing below
## hard-codes a number.
NUMBERING <- TABLE_NUMBERING

## Two tables carrying the same number is the kind of error that is invisible
## in the files and obvious to a reviewer.
if (anyDuplicated(NUMBERING)) {
  dup <- unique(NUMBERING[duplicated(NUMBERING)])
  stop("Duplicate table numbers in NUMBERING: ", paste(dup, collapse = ", "),
       "\n  assigned to: ",
       paste(names(NUMBERING)[NUMBERING %in% dup], collapse = ", "),
       call. = FALSE)
}

read_tab <- function(name) {
  p <- file.path(DIR_TAB, paste0(name, ".csv"))
  if (!file.exists(p)) return(structure(list(), status = "missing"))
  out <- tryCatch(utils::read.csv(p, check.names = FALSE, colClasses = "character",
                                  na.strings = c("NA", "")),
                  error = function(e) NULL)
  if (is.null(out)) return(structure(list(), status = "unreadable"))
  ## An empty table is a failed analysis, not an absent one. Saying so here
  ## stops it being reported as "file not found" when the file is right there.
  if (!nrow(out)) return(structure(list(), status = "empty"))
  out
}

## ---- Unweighted N per exposure category, for the column headers -------------
d <- tryCatch(readRDS(file.path(DIR_DERIVED, "analytic.rds")),
              error = function(e) NULL)
cat_n <- function(sample = c("dep", "cog")) {
  sample <- match.arg(sample)
  if (is.null(d) || !"NUTS_CAT" %in% names(d)) return(NULL)
  fl <- if (sample == "dep") "CC_dep_m3" else "CC_cog_m3"
  ix <- if (fl %in% names(d)) which(d[[fl]]) else
        which(if (sample == "dep") d$IN_DEP else d$IN_COG)
  tb <- table(d$NUTS_CAT[ix])
  stats::setNames(as.integer(tb), names(tb))
}

#' Append "(n = ...)" to the exposure-category column headers.
#' A reader should not have to look elsewhere to find out how many people sit
#' behind each column.
header_with_n <- function(cols, ns) {
  vapply(cols, function(cn) {
    key <- typo(cn)
    hit <- names(ns)[typo(names(ns)) == key]
    if (!length(hit)) return(key)
    paste0(key, "\nn = ", format(ns[[hit[1]]], big.mark = ","))
  }, character(1), USE.NAMES = FALSE)
}

## ---- Shared footnote text ---------------------------------------------------
FN_WEIGHT <- paste0(
  "All estimates account for the NHANES complex survey design (Taylor series ",
  "linearisation, strata SDMVSTRA, primary sampling units SDMVPSU) and are ",
  "weighted using the 2-day dietary weight WTDR2D divided by 2 for the two ",
  "pooled cycles. Confidence intervals use the t distribution on 32 design ",
  "degrees of freedom. Sample sizes are unweighted.")

FN_UNITS <- paste0(
  "Nuts and seeds intake is the mean of two 24-hour dietary recalls, from the ",
  "USDA Food Patterns Equivalents Database component PF_NUTSDS (peanuts, tree ",
  "nuts and seeds; coconut excluded). In the USDA Food Patterns half an ounce ",
  "of nuts counts as one ounce-equivalent, so 1 oz-eq \u2248 14.2 g and a ",
  "1-ounce (28.35 g) serving equals 2 oz-eq.")

FN_MODELS <- paste0(
  "Model 1: age, sex, race and Hispanic origin, survey cycle (and language of ",
  "cognitive testing for cognitive outcomes). Model 2: Model 1 plus education, ",
  "family income-to-poverty ratio, marital status and living alone. Model 3 ",
  "(primary): Model 2 plus total energy intake, body mass index, smoking, ",
  "alcohol, physical activity, diabetes, hypertension, cardiovascular disease, ",
  "stroke and cancer. Model 4: Model 3 plus total fruit, total vegetables, ",
  "whole grains and added sugars, plus antidepressant use (depression models) ",
  "or PHQ-9 score (cognitive models).")

FN_DF <- paste0(
  "Model 4 estimates more parameters than the survey design has degrees of ",
  "freedom, so its confidence intervals are anti-conservative and no inference ",
  "rests on them; the point estimates are reported to show whether the Model 3 ",
  "estimate moves under further adjustment.")

FN_ABBR_DEP <- paste0(
  "Abbreviations: BMI, body mass index; CI, confidence interval; oz-eq, ",
  "ounce-equivalent; PHQ-9, Patient Health Questionnaire-9; SE, standard error.")

FN_ABBR_COG <- paste0(
  "Abbreviations: CERAD, Consortium to Establish a Registry for Alzheimer's ",
  "Disease; CI, confidence interval; DSST, Digit Symbol Substitution Test; ",
  "oz-eq, ounce-equivalent; SD, standard deviation.")

FN_FDR <- paste0(
  "The two primary contrasts (PHQ-9 \u2265 10 and the global cognitive ",
  "composite, Model 3) are reported unadjusted. All other comparisons are ",
  "controlled for multiplicity within family using the Benjamini-Hochberg ",
  "false discovery rate.")

FN_POSTHOC <- paste0(
  "This analysis was specified after the primary results had been seen. It is ",
  "reported as post hoc and is recorded as such in the analysis plan (version ",
  "3.2, section 11).")

## ---- Table registry ---------------------------------------------------------
## Per-table title, footnotes, columns to drop, and header renames. Writing this
## out is the work: a generic formatter produces a tidy table, not a publishable
## one, because it has nothing to say about what the columns mean.
SPEC <- list(
  Table0_primary_results = list(
    span = TRUE, sample = "dep",
    title = paste0("Association of nuts and seeds intake with clinically ",
                   "relevant depressive symptoms and global cognitive ",
                   "function, US adults aged 60 years and older, NHANES ",
                   "2011-2014"),
    drop = c("Spec"),
    rename = c(Level = "Intake", n = "No. of participants", df = "Design df",
               p = "P value", p_trend = "P for trend"),
    notes = c(FN_WEIGHT, FN_UNITS, FN_MODELS, FN_FDR, FN_ABBR_DEP)),

  Table1_characteristics_depression_sample = list(
    span = TRUE, sample = "dep",
    title = paste0("Characteristics of US adults aged 60 years and older by ",
                   "category of nuts and seeds intake, depression analytic ",
                   "sample, NHANES 2011-2014"),
    rename = c(P = "P value"),
    notes = c(paste0("Values are weighted mean (SE) for continuous variables ",
                     "and weighted per cent for categorical variables. P ",
                     "values are from design-based Wald F tests for continuous ",
                     "variables and Rao-Scott chi-square tests for categorical ",
                     "variables."),
              FN_WEIGHT, FN_UNITS, FN_ABBR_DEP)),

  Table1b_characteristics_cognition_sample = list(
    span = TRUE, sample = "cog",
    title = paste0("Characteristics of US adults aged 60 years and older by ",
                   "category of nuts and seeds intake, cognition analytic ",
                   "sample, NHANES 2011-2014"),
    rename = c(P = "P value"),
    notes = c(paste0("Values are weighted mean (SE) for continuous variables ",
                     "and weighted per cent for categorical variables."),
              FN_WEIGHT, FN_UNITS, FN_ABBR_COG)),

  Table1c_nutrient_intakes = list(
    span = TRUE, sample = "dep", group_col = "Basis",
    title = paste0("Nutrient intakes by category of nuts and seeds intake, US ",
                   "adults aged 60 years and older, NHANES 2011-2014"),
    rename = c(p_trend = "P for trend"),
    notes = c(paste0("Values are weighted mean (SE) of the two-day mean ",
                     "intake. P for trend is from a design-based linear test ",
                     "across categories, scoring each category by its weighted ",
                     "median intake."),
              paste0("Both bases are shown deliberately. Absolute intakes ",
                     "largely reflect that people who eat more food eat more ",
                     "of everything; intakes per 1,000 kcal describe the ",
                     "composition of the diet, which is what the hypothesised ",
                     "mechanisms concern."),
              paste0("This table is descriptive and is not adjusted for ",
                     "confounders."),
              FN_WEIGHT, FN_UNITS)),

  Table2_depression_models = list(
    span = FALSE,
    title = paste0("Association of nuts and seeds intake with depressive ",
                   "symptoms, by adjustment model, NHANES 2011-2014"),
    drop = c("Family", "is_primary"),
    rename = c(Level = "Intake", n = "No. of participants", df = "Design df",
               p = "P value", p_trend = "P for trend", p_FDR = "FDR P value"),
    notes = c(FN_WEIGHT, FN_UNITS, FN_MODELS, FN_DF, FN_FDR, FN_ABBR_DEP)),

  Table3_cognition_models = list(
    span = FALSE,
    title = paste0("Association of nuts and seeds intake with cognitive test ",
                   "performance, by adjustment model, NHANES 2011-2014"),
    drop = c("Family", "is_primary"),
    rename = c(Level = "Intake", n = "No. of participants", df = "Design df",
               p = "P value", p_trend = "P for trend", p_FDR = "FDR P value"),
    notes = c(paste0("Cognitive scores are expressed as design-weighted ",
                     "internal z-scores, so one unit is one standard deviation ",
                     "in US adults aged 60 years and older."),
              FN_WEIGHT, FN_UNITS, FN_MODELS, FN_DF, FN_FDR, FN_ABBR_COG)),

  Table4_spline_tests = list(
    span = FALSE,
    title = paste0("Tests of non-linearity in the dose-response between nuts ",
                   "and seeds intake and depressive and cognitive outcomes"),
    notes = c(paste0("Fitted as a two-part model: a binary term for any ",
                     "consumption plus a three-knot restricted cubic spline ",
                     "among consumers, with knots at the 10th, 50th and 90th ",
                     "weighted percentiles of intake among consumers. ",
                     "Non-consumers are the reference throughout and are not ",
                     "treated as the low end of a gradient."),
              FN_WEIGHT, FN_UNITS)),

  Table5_effect_modification = list(
    span = FALSE,
    title = paste0("Association of nuts and seeds intake with depressive ",
                   "symptoms and global cognition, by pre-specified subgroup"),
    drop = c("raw_p_int", "n_parameters", "design_df"),
    rename = c(n = "No. of participants", df_flag = "Note",
               p_interaction = "P for interaction",
               p_interaction_FDR = "FDR P for interaction",
               dropped_covariates = "Covariates constant within stratum"),
    notes = c(paste0("Stratified estimates are shown for every pre-specified ",
                     "modifier regardless of the interaction test result. ",
                     "Interaction tests are FDR-adjusted; the adjusted value ",
                     "governs interpretation."),
              paste0("A covariate that takes a single value within a stratum ",
                     "(for example, language of cognitive testing) is omitted ",
                     "from that stratum's model, where it would be absorbed by ",
                     "the intercept; such covariates are named in the last column."),
              paste0("Rows marked in the Note column come from models that ",
                     "estimate as many parameters as the design has degrees of ",
                     "freedom, so their confidence intervals are ",
                     "anti-conservative."),
              FN_WEIGHT, FN_UNITS, FN_MODELS)),

  Table6_sensitivity_analyses = list(
    span = FALSE,
    title = "Sensitivity analyses for the two primary contrasts",
    drop = c("n_parameters"),
    rename = c(n = "No. of participants", df = "Design df", df_flag = "Note",
               p = "P value"),
    notes = c(paste0("Each row re-estimates the primary continuous contrast ",
                     "under a single change from the main analysis."),
              FN_DF, FN_WEIGHT, FN_UNITS)),

  Table7_substitution_models = list(
    span = FALSE,
    title = paste0("Modelled isocaloric substitution of nuts and seeds for ",
                   "other protein foods"),
    notes = c(paste0("Estimated by entering nuts and seeds, the comparison ",
                     "protein-food component and total energy in the same ",
                     "model; the contrast is the difference between the two ",
                     "food coefficients. These are statistical substitutions ",
                     "within observational data, not the effect of an ",
                     "intervention."),
              FN_WEIGHT, FN_UNITS, FN_MODELS)),

  Table8_evalues = list(
    span = FALSE,
    title = "E-values for the two primary contrasts",
    notes = c(paste0("The E-value is the minimum strength of association, on ",
                     "the risk-ratio scale, that an unmeasured confounder ",
                     "would need with both the exposure and the outcome, ",
                     "beyond the measured covariates, to explain away the ",
                     "observed estimate. Where a confidence interval already ",
                     "includes the null the E-value for the limit is 1 by ",
                     "definition."),
              FN_WEIGHT)),

  ## ---- Supplement -----------------------------------------------------------

  TableS1_sample_flow = list(
    span = FALSE,
    title = paste0("Derivation of the analytic samples, NHANES 2011-2014"),
    rename = c(n = "No. of participants"),
    notes = c(paste0("Counts are unweighted. The two analytic samples overlap: ",
                     "a participant with both a complete PHQ-9 and a complete ",
                     "cognitive battery contributes to both."),
              paste0("The same counts are shown as a flow diagram in the ",
                     "supplementary figures; journals that accept the diagram ",
                     "will not also need this table."),
              FN_UNITS)),

  TableS2_missingness = list(
    span = FALSE,
    title = paste0("Missing covariate data before imputation, by analytic ",
                   "sample"),
    rename = c(n_missing_dep = "No. missing, depression sample",
               pct_missing_dep = "% missing, depression sample",
               n_missing_cog = "No. missing, cognition sample",
               pct_missing_cog = "% missing, cognition sample"),
    notes = c(paste0("Primary analyses are complete-case. Multiple imputation ",
                     "by chained equations (m = 20) is reported as a ",
                     "sensitivity analysis. Outcomes and the exposure are not ",
                     "imputed, because eligibility for each analytic sample is ",
                     "defined by having them."),
              paste0("Family income-to-poverty ratio accounts for most of the ",
                     "complete-case exclusions. Income non-response in NHANES ",
                     "is not missing at random, so the complete-case sample is ",
                     "not a random subset of the eligible sample."),
              "Percentages are unweighted.")),

  TableS2b_covariate_audit = list(
    span = FALSE,
    recode = list(Sample = c(dep = "Depression", cog = "Cognition")),
    title = paste0("Covariate audit: missingness, unique case loss and ",
                   "observed levels in each analytic sample"),
    rename = c(n_eligible = "No. eligible", pct_missing = "% missing",
               n_lost_uniquely = "No. lost to this variable alone",
               levels_observed = "Levels observed",
               modal_pct = "% in modal level"),
    notes = c(paste0("\"No. lost to this variable alone\" counts participants ",
                     "who are complete on every other Model 3 covariate but ",
                     "missing this one. It identifies which single variable is ",
                     "driving complete-case exclusions, which the marginal ",
                     "percentage missing does not."),
              paste0("\"Levels observed\" is counted among complete cases. A ",
                     "categorical covariate with fewer than two observed ",
                     "levels cannot be fitted and halts the analysis at the ",
                     "data-construction stage."),
              paste0("This table is a data-quality check rather than a result."))),

  TableS2c_prevalence_checks = list(
    span = FALSE,
    title = paste0("Verification of derived binary covariates against ",
                   "published NHANES estimates for adults aged 60 years and ",
                   "older"),
    rename = c(weighted_pct = "Weighted prevalence, %",
               expected_range = "Expected range, %",
               pct_missing = "% missing", flag = "Check",
               Benchmark = "Benchmark definition"),
    notes = c(paste0("Each derived covariate is compared with published ",
                     "estimates before any model is fitted. A value outside ",
                     "the expected range is a signal to re-examine the ",
                     "derivation, not a finding."),
              paste0("This check exists because an earlier version of the ",
                     "derivation mishandled NHANES skip patterns, producing a ",
                     "hypertension variable that could take only the value ",
                     "\"yes\". Marginal missingness alone did not reveal it."),
              FN_WEIGHT)),

  TableS2d_model_dimensions = list(
    span = FALSE,
    recode = list(Sample = c(dep = "Depression", cog = "Cognition"),
                  Spec = c(categorical = "Categorical",
                           continuous = "Continuous",
                           dga = "DGA-anchored binary")),
    title = paste0("Estimated parameters relative to the survey design ",
                   "degrees of freedom, by model and exposure specification"),
    rename = c(n_parameters = "No. of parameters", design_df = "Design df",
               params_per_df = "Parameters per design df",
               n_obs = "No. of participants", flag = "Status"),
    notes = c(paste0("The design-based variance is a sum over primary sampling ",
                     "units within strata, so its rank cannot exceed the design ",
                     "degrees of freedom. A model at or above that count has a ",
                     "rank-deficient covariance matrix; a model approaching it ",
                     "has standard errors biased downward. Neither condition ",
                     "produces an error, so it is checked before fitting."),
              FN_DF, FN_MODELS)),

  TableS3_exposure_distribution = list(
    span = FALSE,
    title = paste0("Distribution of nuts and seeds intake, US adults aged 60 ",
                   "years and older, NHANES 2011-2014"),
    notes = c(paste0("Percentiles are weighted. Because a large proportion of ",
                     "this population reports no nuts or seeds on either recall ",
                     "day, the lower percentiles of the whole-sample ",
                     "distribution are zero; percentiles among consumers are ",
                     "shown separately and are what the spline knots are ",
                     "placed on."),
              FN_WEIGHT, FN_UNITS)),

  TableS4_intake_by_subgroup = list(
    span = FALSE,
    title = paste0("Nuts and seeds consumption and mean intake by ",
                   "demographic and lifestyle subgroup"),
    rename = c(n = "No. of participants",
               pct_consumers = "Consumers, weighted %",
               mean_ozeq = "Mean intake, oz-eq/day",
               mean_g = "Mean intake, g/day"),
    notes = c(paste0("Consumers are participants reporting any nuts or seeds ",
                     "on the two-day mean. Mean intake is across all ",
                     "participants in the subgroup, consumers and ",
                     "non-consumers together."),
              FN_WEIGHT, FN_UNITS)),

  TableS5_nchs_reliability = list(
    span = FALSE,
    title = paste0("Reliability of key proportions against the NCHS Data ",
                   "Presentation Standards for Proportions"),
    rename = c(Percent = "Weighted %", SE = "Standard error",
               n_effective = "Effective sample size", RSE_pct = "RSE, %",
               df = "Design df",
               Meets_NCHS_standard = "Meets NCHS standard"),
    notes = c(paste0("Confidence intervals are Clopper-Pearson-type on the ",
                     "effective sample size, which approximates the ",
                     "Korn-Graubard interval. An estimate is flagged when the ",
                     "effective sample size is below 30 or the relative ",
                     "standard error exceeds 30%."),
              FN_WEIGHT)),

  TableS6_spline_curve_values = list(
    span = FALSE,
    title = paste0("Fitted dose-response values underlying the spline ",
                   "figures"),
    rename = c(x_ozeq = "Intake, oz-eq/day", x_g = "Intake, g/day",
               est = "Estimate", lo = "Lower 95% CI", hi = "Upper 95% CI"),
    notes = c(paste0("These are the plotted values from the two-part spline ",
                     "models, tabulated so the curves can be read numerically. ",
                     "Every contrast is against non-consumers, and the curves ",
                     "begin at the first knot rather than at zero because ",
                     "non-consumption is modelled as a separate state and not ",
                     "as the low end of a gradient."),
              FN_WEIGHT, FN_UNITS, FN_MODELS)),

  TableR2a_days_by_category = list(
    span = FALSE,
    title = paste0("Composition of each 2-day-mean intake category by the number ",
                   "of recall days on which nuts or seeds were reported"),
    rename = c(Intake_category = "2-day-mean intake category", n = "No. of participants",
               pct_neither = "Neither day, %", pct_one_day = "One day only, %",
               pct_both = "Both days, %", mean_ozeq = "Mean intake, oz-eq/day"),
    notes = c(paste0("Two 24-hour recalls cannot distinguish habitual abstainers from ",
                     "episodic consumers, but they do distinguish participants reporting ",
                     "nuts on neither, one or both days. This table shows which of those ",
                     "groups each intake category is made of."),
              FN_POSTHOC, FN_WEIGHT, FN_UNITS)),

  TableR2b_days_consumed_models = list(
    span = FALSE,
    title = paste0("Association of the number of recall days with nuts or seeds ",
                   "reported (neither, one, both) with depressive symptoms and ",
                   "cognitive performance, by adjustment model"),
    drop = c("n_parameters", "design_df"),
    rename = c(Level = "Days with nuts or seeds", n = "No. of participants",
               p_overall = "P, overall", Both_vs_one_day = "Both vs one day",
               p_both_vs_one = "P, both vs one", p_FDR = "FDR P value", df_flag = "Note"),
    notes = c(paste0("Participants are the Model 3 complete-case sample in every model, so ",
                     "estimates are comparable across the adjustment ladder. The both-days ",
                     "versus one-day contrast is the closest this design comes to ",
                     "habitual versus episodic consumption."),
              FN_POSTHOC, FN_MODELS, FN_FDR, FN_WEIGHT, FN_UNITS)),

  TableR2c_dose_among_both_day_consumers = list(
    span = FALSE,
    title = paste0("Dose-response among participants reporting nuts or seeds on ",
                   "both recall days"),
    drop = c("n_parameters", "design_df"),
    rename = c(Per_0.5_ozeq = "Per 0.5 oz-eq/day", p_nonlinear = "P, non-linearity",
               n = "No. of participants", df_flag = "Note"),
    notes = c(paste0("Restricting to both-day consumers removes the habitual-versus-",
                     "episodic contrast and asks whether any gradient remains with amount."),
              FN_POSTHOC, FN_MODELS, FN_WEIGHT, FN_UNITS)),

  TableR3_changepoint = list(
    span = FALSE,
    title = paste0("Estimated change-point in the association between nuts and seeds ",
                   "intake and the primary outcomes among consumers, with ",
                   "design-based bootstrap intervals"),
    rename = c(Form = "Model", psi_ozeq = "Change-point, oz-eq/day",
               psi_g = "Change-point, g/day", boot_CI_ozeq = "95% bootstrap interval, oz-eq/day",
               boot_CI_g = "95% bootstrap interval, g/day", CI_width_g = "Interval width, g/day",
               boot_CI90_g = "90% bootstrap interval, g/day", boot_median_g = "Bootstrap median, g/day",
               pct_reps_below_1ozeq = "Replicates placing it below 1 oz-eq/day (14 g), %",
               pct_reps_below_2ozeq = "Replicates placing it below 2 oz-eq/day (28 g), %",
               grid_range_g = "Range searched, g/day",
               pct_of_grid_in_CI = "Interval as % of range searched",
               Effect_at_psi = "Effect at the estimated change-point",
               p_at_psi_POST_SELECTION = "P at change-point (post-selection, optimistic)",
               n_consumers = "No. of consumers", B = "Bootstrap replicates", df_flag = "Note"),
    notes = c(paste0("Step model: a jump at the change-point. Hinge model: a change of ",
                     "slope at the change-point. The change-point is found by profile ",
                     "search over a grid of candidates between the 5th and 95th weighted ",
                     "percentiles of intake among consumers, with Model 3 covariates; ",
                     "its interval is the 2.5th and 97.5th percentiles of the change-point ",
                     "selected in Rao-Wu subbootstrap replicates of the whole search. ",
                     "The width of that interval relative to the range searched is the ",
                     "answer to whether the data locate a threshold."),
              paste0("The effect at the selected change-point is estimated after ",
                     "selecting the change-point from the same data, so its P value is ",
                     "optimistic and is shown for completeness only."),
              FN_POSTHOC, FN_WEIGHT, FN_UNITS)),

  TableR4_evalues_all_contrasts = list(
    span = FALSE,
    title = paste0("E-values for every Model 3 contrast of the two primary outcomes"),
    rename = c(RR_scale = "Estimate on RR scale", E_value = "E-value, point estimate",
               E_value_CI = "E-value, confidence limit", CI_includes_null = "CI includes null"),
    notes = c(paste0("The E-value is the minimum strength of association, on the ",
                     "risk-ratio scale, that an unmeasured confounder would need with ",
                     "both the exposure and the outcome, beyond the measured covariates, ",
                     "to explain away the estimate. Odds ratios are converted to ",
                     "approximate risk ratios using the outcome prevalence among the ",
                     "unexposed; standardised mean differences are converted using ",
                     "RR = exp(0.91 d) (VanderWeele & Ding, Ann Intern Med 2017). ",
                     "Where the confidence interval includes the null, the E-value for ",
                     "the limit is 1 by definition. Each E-value belongs to the contrast ",
                     "it was computed from."),
              FN_WEIGHT)),

  TableR5a_kcal_per_ozeq = list(
    span = FALSE,
    title = "Energy per ounce-equivalent used in the energy-matched substitution models",
    rename = c(kcal_per_ozeq_assumed = "Assumed, kcal/oz-eq",
               kcal_per_ozeq_empirical_partition = "Energy-partition regression, kcal/oz-eq"),
    notes = c(paste0("The empirical column is the coefficient on each component in a ",
                     "design-based regression of total energy on all Food Patterns ",
                     "components, i.e. the energy carried by one unit of that component ",
                     "in the diets actually reported."),
              paste0("The empirical value for nuts and seeds is roughly half the ",
                     "food-composition value because the Food Patterns Equivalents ",
                     "Database assigns the fat naturally present in nuts and seeds to ",
                     "its OILS component, not to PF_NUTSDS; the regression therefore ",
                     "attributes nut fat to OILS. The energy-matched substitution uses ",
                     "the food-composition values, which describe the food as eaten."),
              FN_POSTHOC, FN_UNITS)),

  TableR5b_substitution_revised = list(
    span = FALSE,
    title = paste0("Modelled substitution of nuts and seeds for other protein foods: ",
                   "equal-amount and energy-matched estimands"),
    rename = c(n = "No. of participants", df_flag = "Note", p = "P value"),
    notes = c(paste0("In a model containing nuts (N), the comparison food (M) and total ",
                     "energy (E), the contrast bN - bM compares participants differing by ",
                     "+1 unit of N and -1 unit of M at equal E. Because a unit of nuts ",
                     "carries more energy than a unit of meat, holding E equal while ",
                     "swapping equal units implies an unmodelled compensating change ",
                     "elsewhere in the diet, whose size is shown. An isocaloric swap ",
                     "removes kN/kM units of M per unit of N added, giving bN - (kN/kM) bM. ",
                     "Both estimands are reported."),
              paste0("Cured meat is separated from the rest of the meat, poultry and ",
                     "seafood total, which in the Food Patterns Equivalents Database ",
                     "includes it. The previously reported cured-meat contrast entered ",
                     "both the total and the cured-meat component together and was ",
                     "therefore mis-specified; it is superseded by this table."),
              "These are statistical substitutions within observational data, not interventions.",
              FN_POSTHOC, FN_MODELS, FN_WEIGHT, FN_UNITS)),

  TableS7_measurement_error = list(
    span = FALSE,
    title = paste0("Within- and between-person variance in nuts and seeds ",
                   "intake and the resulting attenuation factor"),
    notes = c(paste0("Two 24-hour recalls estimate usual intake with ",
                     "substantial within-person error, and for an episodically ",
                     "consumed food that error attenuates associations toward ",
                     "the null. The attenuation factor is lambda = ",
                     "between-person variance divided by the sum of the ",
                     "between-person variance and half the within-person ",
                     "variance."),
              paste0("This correction is APPROXIMATE. The reference method for ",
                     "episodically consumed foods is the National Cancer ",
                     "Institute two-part usual-intake model, implemented in ",
                     "the MIXTRAN and DISTRIB SAS macros. The figures here are ",
                     "reported as a check on the likely magnitude of ",
                     "attenuation, not as corrected estimates."),
              FN_WEIGHT, FN_UNITS))
)

## ---- Dentition footnote for the sensitivity table ----------------------------
## The dentition row of the sensitivity table changes the covariate set and the
## sample together. Its footnote gives Model 3 in the same participants without
## the dentition term, read from what 05 saved, so the footnote cannot drift
## from the row it explains.
.dd <- tryCatch(readRDS(file.path(DIR_DERIVED, "dentition_detail.rds")),
                error = function(e) NULL)
if (!is.null(.dd) && nrow(.dd) && "Table6_sensitivity_analyses" %in% names(SPEC)) {
  .piece <- function(lab, what) {
    r  <- .dd[.dd$Outcome == lab & .dd$Contrast == "Per 0.5 oz-eq/d" &
              .dd$Model == "Model 3, same participants", , drop = FALSE]
    pi <- .dd$P_interaction_dentition[.dd$Outcome == lab &
                                        .dd$Contrast == "Per 0.5 oz-eq/d"][1]
    if (!nrow(r)) return(NULL)
    list(est = sprintf("%s %.3f (95%% CI %.3f, %.3f; n = %s)", what, r$raw_est[1],
                       r$raw_lo[1], r$raw_hi[1], format(r$n[1], big.mark = ",")),
         p   = pi)
  }
  .dep <- .piece("PHQ-9 >= 10 (OR per 0.5 oz-eq/d)", "OR")
  .cog <- .piece("Global cognition z (SD per 0.5 oz-eq/d)", "SD difference")
  .parts <- Filter(Negate(is.null), list(.dep, .cog))
  if (length(.parts)) {
    .note <- paste0(
      "Functional dentition is 20 or more natural teeth on the NHANES oral ",
      "health examination; that row is restricted to participants with a ",
      "complete examination. In the same participants without the dentition ",
      "term, Model 3 gave ",
      paste(vapply(.parts, `[[`, character(1), "est"), collapse = " and "),
      ". P for interaction between intake and dentition: ",
      paste(vapply(.parts, function(x) if (is.na(x$p)) "not estimable" else x$p,
                   character(1)), collapse = " and "), ".")
    SPEC$Table6_sensitivity_analyses$notes <-
      append(SPEC$Table6_sensitivity_analyses$notes, typo(.note), after = 1)
  }
}

## ---- Builders ---------------------------------------------------------------
prep <- function(df, sp) {
  if (!is.null(sp$drop)) df <- df[, setdiff(names(df), sp$drop), drop = FALSE]
  df <- clean_df(df)
  ## Relabel cell values that are analyst shorthand. "dep" and "categorical"
  ## are fine in a working file and wrong in a submitted one.
  if (!is.null(sp$recode)) {
    for (cn in intersect(names(sp$recode), names(df))) {
      map <- sp$recode[[cn]]
      hit <- df[[cn]] %in% names(map)
      df[[cn]][hit] <- unname(map[df[[cn]][hit]])
    }
  }
  df <- mark_reference(df)
  ## Drop columns that carry nothing. A column of blanks is an artefact of the
  ## analysis table, not information.
  keep <- vapply(df, function(cl) any(trimws(cl) != ""), logical(1))
  df <- df[, keep, drop = FALSE]
  if (!is.null(sp$rename)) {
    hit <- intersect(names(sp$rename), names(df))
    names(df)[match(hit, names(df))] <- unname(sp$rename[hit])
  }
  df
}

build_ft <- function(df, sp, name) {
  ft <- flextable::flextable(df)

  ## Spanning header over the exposure-category columns, with each column's
  ## unweighted N underneath.
  if (isTRUE(sp$span) && !is.null(d)) {
    ns   <- cat_n(if (is.null(sp$sample)) "dep" else sp$sample)
    cats <- names(df)[typo(names(df)) %in% typo(names(ns))]
    if (length(cats) >= 2 && !is.null(ns)) {
      lab <- stats::setNames(as.list(header_with_n(cats, ns)), cats)
      ft  <- flextable::set_header_labels(ft, values = lab)
      before <- match(cats[1], names(df)) - 1
      after  <- ncol(df) - before - length(cats)
      ft <- flextable::add_header_row(
        ft,
        values   = c(rep("", before),
                     "Nuts and seeds intake, oz-equivalents/day",
                     rep("", after)),
        colwidths = c(rep(1, before), length(cats), rep(1, after)),
        top = TRUE)
      ft <- flextable::align(ft, i = 1, align = "center", part = "header")
    }
  }

  ## Panel headings for tables that stack two bases (absolute / per 1,000 kcal)
  if (!is.null(sp$group_col) && sp$group_col %in% names(df)) {
    ft <- flextable::merge_v(ft, j = sp$group_col)
    ft <- flextable::valign(ft, j = sp$group_col, valign = "top", part = "body")
  }

  ft <- flextable::theme_booktabs(ft)
  ft <- flextable::font(ft, fontname = "Arial", part = "all")
  ft <- flextable::fontsize(ft, size = 8, part = "all")
  ft <- flextable::fontsize(ft, size = 8, part = "header")
  ft <- flextable::bold(ft, part = "header")
  ft <- flextable::align(ft, j = seq_len(ncol(df))[-1], align = "center",
                         part = "all")
  ft <- flextable::align(ft, j = 1, align = "left", part = "all")
  ft <- flextable::padding(ft, padding.top = 1.5, padding.bottom = 1.5,
                           part = "all")
  ft <- flextable::line_spacing(ft, space = 1, part = "all")

  for (n in rev(sp$notes)) {
    ft <- flextable::add_footer_lines(ft, values = n)
  }
  ft <- flextable::fontsize(ft, size = 7, part = "footer")
  ft <- flextable::italic(ft, part = "footer")
  ft <- flextable::set_caption(ft, paste0(sp$num, ". ", sp$title))
  flextable::set_table_properties(ft, layout = "autofit", width = 1)
}

## ---- HTML fallback ----------------------------------------------------------
html_table <- function(df, sp) {
  esc <- function(x) { x <- gsub("&", "&amp;", x); x <- gsub("<", "&lt;", x)
                       gsub(">", "&gt;", x) }
  th <- paste0("<th>", esc(names(df)), "</th>", collapse = "")
  tr <- apply(df, 1, function(r)
    paste0("<tr>", paste0("<td>", esc(r), "</td>", collapse = ""), "</tr>"))
  paste0(
    "<h3>", esc(paste0(sp$num, ". ", sp$title)), "</h3>\n",
    "<table><thead><tr>", th, "</tr></thead><tbody>\n",
    paste(tr, collapse = "\n"), "\n</tbody></table>\n",
    paste0("<p class='fn'>", esc(sp$notes), "</p>", collapse = "\n"))
}

## ---- Run --------------------------------------------------------------------
built <- list(); status <- character(0)

for (nm in names(SPEC)) {
  raw <- read_tab(nm)
  if (!is.data.frame(raw)) {
    status[nm] <- attr(raw, "status"); next
  }
  sp  <- SPEC[[nm]]
  sp$num <- if (nm %in% names(NUMBERING)) unname(NUMBERING[nm]) else nm
  df  <- prep(raw, sp)
  built[[nm]] <- list(df = df, sp = sp)
  message(sprintf("  %-10s %-44s %d rows, %d cols", sp$num, nm,
                  nrow(df), ncol(df)))
}

## Anything in NUMBERING with no spec would silently never be formatted.
unspecced <- setdiff(names(NUMBERING), names(SPEC))
if (length(unspecced))
  message("  !! numbered but no formatting spec: ",
          paste(unspecced, collapse = ", "))

if (length(status)) {
  for (s in unique(status)) {
    which_nm <- names(status)[status == s]
    msg <- switch(s,
      missing    = "not found in results/tables/",
      empty      = "present but has NO ROWS, so the analysis behind it failed",
      unreadable = "could not be read")
    message("  !! ", msg, ": ", paste(which_nm, collapse = ", "))
  }
  if (any(status == "empty"))
    message("  !! run diagnose.R to find out why an empty table is empty")
}

if (!length(built)) {
  message("  !! no tables to format. Run 99_run_all.R first.")
} else if (HAVE_FT) {
  ## One file per table, plus a combined document. Journals differ on whether
  ## they want tables in one file or separately, so both are produced.
  doc <- officer::read_docx()
  for (nm in names(built)) {
    b   <- built[[nm]]
    ft  <- build_ft(b$df, b$sp, nm)
    land <- ncol(b$df) >= 7

    one <- officer::read_docx()
    one <- flextable::body_add_flextable(one, ft, align = "left")
    if (land) one <- officer::body_end_section_landscape(one)
    print(one, target = file.path(DIR_MS, paste0(nm, ".docx")))

    doc <- flextable::body_add_flextable(doc, ft, align = "left")
    doc <- officer::body_add_break(doc)
  }
  print(doc, target = file.path(DIR_MS, "All_tables.docx"))
  message("  wrote ", length(built), " .docx tables + All_tables.docx to")
  message("  ", DIR_MS)
} else {
  css <- paste0("<style>body{font-family:Arial,sans-serif;font-size:11px;",
                "margin:28px;} table{border-collapse:collapse;margin-bottom:6px;}",
                "th,td{padding:3px 7px;text-align:center;}",
                "td:first-child,th:first-child{text-align:left;}",
                "thead tr{border-top:1.4px solid #000;border-bottom:1px solid #000;}",
                "tbody tr:last-child{border-bottom:1.4px solid #000;}",
                "h3{font-size:12px;margin:22px 0 6px;}",
                ".fn{font-size:9px;color:#333;font-style:italic;margin:2px 0;}",
                "</style>")
  body <- vapply(built, function(b) html_table(b$df, b$sp), character(1))
  writeLines(c("<!DOCTYPE html><html><head><meta charset='utf-8'>", css,
               "</head><body>", body, "</body></html>"),
             file.path(DIR_MS, "All_tables.html"), useBytes = TRUE)
  message("  wrote All_tables.html to ", DIR_MS)
  message("  install flextable and officer for .docx output")
}

message("07_tables_publication.R complete.")
