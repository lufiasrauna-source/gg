## =============================================================================
## 01_build_data.R
## Merge FPED with NHANES 2011-2014, derive exposure / outcomes / covariates,
## write derived/analytic.rds plus the sample-flow and missingness tables.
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

message("\n=== 01_build_data.R ===")

## ---- 1. FPED ----------------------------------------------------------------
message("Reading FPED files ...")

fped_d1 <- dplyr::bind_rows(read_fped("fped_dr1tot_1112.sas7bdat"),
                            read_fped("fped_dr1tot_1314.sas7bdat"))
fped_d2 <- dplyr::bind_rows(read_fped("fped_dr2tot_1112.sas7bdat"),
                            read_fped("fped_dr2tot_1314.sas7bdat"))

## Food Pattern components carried forward.  PF_NUTSDS is the exposure:
## peanuts, tree nuts and seeds in ounce-equivalents, EXCLUDING coconut.
FPED_KEEP <- c("PF_NUTSDS", "PF_TOTAL", "PF_MPS_TOTAL", "PF_LEGUMES", "PF_SOY",
               "PF_EGGS", "PF_MEAT", "PF_CUREDMEAT", "PF_POULT",
               "PF_SEAFD_HI", "PF_SEAFD_LOW",
               "F_TOTAL", "V_TOTAL", "G_WHOLE", "G_REFINED",
               "D_TOTAL", "ADD_SUGARS", "SOLID_FATS", "OILS")

grab_fped <- function(df, day) {
  want <- paste0("DR", day, "T_", FPED_KEEP)
  have <- want[want %in% names(df)]
  miss <- setdiff(want, have)
  if (length(miss)) message("  note: FPED day ", day, " lacks: ",
                            paste(miss, collapse = ", "))
  out <- as.data.frame(df)[, c("SEQN", have), drop = FALSE]
  names(out) <- c("SEQN", paste0("D", day, "_",
                                 sub(paste0("^DR", day, "T_"), "", have)))
  tibble::as_tibble(out)
}

fped <- dplyr::full_join(grab_fped(fped_d1, 1), grab_fped(fped_d2, 2), by = "SEQN")
if (!"D1_PF_NUTSDS" %in% names(fped))
  stop("PF_NUTSDS not found in the day-1 FPED file. Check the FPED variable names.")
message("  FPED rows: ", nrow(fped))

## ---- 2. NHANES components ---------------------------------------------------
message("Reading NHANES components (downloaded to data_raw/ on first run) ...")

demo <- read_nhanes_both("DEMO")
dr1  <- read_nhanes_both("DR1TOT")
dr2  <- read_nhanes_both("DR2TOT")
cfq  <- read_nhanes_both("CFQ")
dpq  <- read_nhanes_both("DPQ")
bmx  <- read_nhanes_both("BMX")
smq  <- read_nhanes_both("SMQ")
alq  <- read_nhanes_both("ALQ")
paq  <- read_nhanes_both("PAQ")
slq  <- read_nhanes_both("SLQ",    required = FALSE)
diq  <- read_nhanes_both("DIQ")
bpq  <- read_nhanes_both("BPQ")
mcq  <- read_nhanes_both("MCQ")
ghb  <- read_nhanes_both("GHB",    required = FALSE)
rxq  <- read_nhanes_both("RXQ_RX", required = FALSE)
## Dentition exam (revision, post review): added as a confounder check and
## effect modifier. Not required so that an offline run without the file still
## completes; the revision models then report it as unavailable.
ohx  <- read_nhanes_both("OHXDEN", required = FALSE)

keep <- function(df, vars) {
  if (is.null(df)) return(NULL)
  df[, unique(c("SEQN", intersect(vars, names(df)))), drop = FALSE]
}

demo <- keep(demo, c("CYCLE", "RIDSTATR", "RIAGENDR", "RIDAGEYR", "RIDRETH3",
                     "DMDEDUC2", "DMDMARTL", "INDFMPIR", "DMDHHSIZ",
                     "WTINT2YR", "WTMEC2YR", "SDMVPSU", "SDMVSTRA"))
## ---- Nutrient panel ---------------------------------------------------------
## Nutrients chosen for their relevance to nuts and seeds: the fatty-acid
## profile (nuts are MUFA/PUFA-rich and low in SFA), the micronutrients nuts
## are a leading source of (vitamin E, magnesium, copper, selenium), and the
## macronutrient context needed to judge whether nut eaters simply eat more.
## Stems are appended to DR1T/DR2T. Verified against the DR1TOT_H codebook.
NUTRIENTS <- tibble::tribble(
  ~stem,    ~label,                              ~unit,   ~digits,
  "KCAL",   "Energy",                            "kcal",  0,
  "PROT",   "Protein",                           "g",     1,
  "CARB",   "Carbohydrate",                      "g",     1,
  "SUGR",   "Total sugars",                      "g",     1,
  "FIBE",   "Dietary fiber",                     "g",     1,
  "TFAT",   "Total fat",                         "g",     1,
  "SFAT",   "Saturated fat",                     "g",     1,
  "MFAT",   "Monounsaturated fat",               "g",     1,
  "PFAT",   "Polyunsaturated fat",               "g",     1,
  "P182",   "Linoleic acid (18:2)",              "g",     2,
  "P183",   "Alpha-linolenic acid (18:3)",       "g",     2,
  "CHOL",   "Cholesterol",                       "mg",    0,
  "ATOC",   "Vitamin E (alpha-tocopherol)",      "mg",    2,
  "FDFE",   "Folate",                            "mcg DFE", 0,
  "VB6",    "Vitamin B6",                        "mg",    2,
  "VC",     "Vitamin C",                         "mg",    1,
  "VK",     "Vitamin K",                         "mcg",   1,
  "CALC",   "Calcium",                           "mg",    0,
  "MAGN",   "Magnesium",                         "mg",    0,
  "PHOS",   "Phosphorus",                        "mg",    0,
  "POTA",   "Potassium",                         "mg",    0,
  "SODI",   "Sodium",                            "mg",    0,
  "IRON",   "Iron",                              "mg",    2,
  "ZINC",   "Zinc",                              "mg",    2,
  "COPP",   "Copper",                            "mg",    3,
  "SELE",   "Selenium",                          "mcg",   1,
  "CAFF",   "Caffeine",                          "mg",    0,
  "ALCO",   "Alcohol",                           "g",     1
)

dr1  <- keep(dr1,  c("WTDRD1", "WTDR2D", "DR1DRSTZ", "DRDINT",
                     paste0("DR1T", NUTRIENTS$stem)))
dr2  <- keep(dr2,  c("DR2DRSTZ", paste0("DR2T", NUTRIENTS$stem)))
cfq  <- keep(cfq,  c("CFASTAT", "CFALANG", "CFDCCS", "CFDCST1", "CFDCST2",
                     "CFDCST3", "CFDCSR", "CFDAPP", "CFDAST", "CFDDPP", "CFDDS"))
dpq  <- keep(dpq,  c(sprintf("DPQ0%d0", 1:9), "DPQ100"))
bmx  <- keep(bmx,  c("BMXBMI", "BMXWAIST"))
smq  <- keep(smq,  c("SMQ020", "SMQ040"))
alq  <- keep(alq,  c("ALQ101", "ALQ110", "ALQ120Q", "ALQ120U", "ALQ130"))
paq  <- keep(paq,  c("PAQ605", "PAQ610", "PAD615", "PAQ620", "PAQ625", "PAD630",
                     "PAQ635", "PAQ640", "PAD645", "PAQ650", "PAQ655", "PAD660",
                     "PAQ665", "PAQ670", "PAD675"))
slq  <- keep(slq,  c("SLD010H", "SLQ050", "SLQ060"))
diq  <- keep(diq,  c("DIQ010", "DIQ050", "DIQ070"))
bpq  <- keep(bpq,  c("BPQ020", "BPQ040A", "BPQ050A", "BPQ080", "BPQ090D"))
mcq  <- keep(mcq,  c("MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F", "MCQ220"))
ghb  <- keep(ghb,  c("LBXGH"))
TOOTH_VARS <- sprintf("OHX%02dTC", 1:32)
ohx  <- keep(ohx,  c("OHDEXSTS", "OHDDESTS", TOOTH_VARS))

## Antidepressant use and polypharmacy from the prescription-medication file.
## Name-based classification: bupropion is also used for smoking cessation and
## trazodone/doxepin frequently for insomnia, so this over-counts treated
## depression. That misclassification is why ANTIDEP sits in Model 4 and in a
## sensitivity analysis rather than in the primary model.
ANTIDEP_RX <- paste(c(
  "fluoxetine", "sertraline", "paroxetine", "citalopram", "escitalopram",
  "fluvoxamine", "venlafaxine", "desvenlafaxine", "duloxetine", "levomilnacipran",
  "milnacipran", "bupropion", "mirtazapine", "trazodone", "vilazodone",
  "vortioxetine", "nefazodone", "amitriptyline", "nortriptyline", "imipramine",
  "desipramine", "doxepin", "clomipramine", "protriptyline", "trimipramine",
  "amoxapine", "maprotiline", "phenelzine", "tranylcypromine", "isocarboxazid",
  "selegiline"), collapse = "|")

if (!is.null(rxq) && "RXDDRUG" %in% names(rxq)) {
  rx_flags <- rxq |>
    dplyr::mutate(DRUG = tolower(trimws(as.character(RXDDRUG)))) |>
    dplyr::filter(!DRUG %in% c("", "55555", "77777", "99999", "na")) |>
    dplyr::group_by(SEQN) |>
    dplyr::summarise(ANTIDEP_N = as.integer(any(grepl(ANTIDEP_RX, DRUG))),
                     N_RX      = dplyr::n_distinct(DRUG),
                     .groups   = "drop")
} else {
  warning("RXQ_RX unavailable; antidepressant use will be all 'No'.")
  rx_flags <- tibble::tibble(SEQN = numeric(0), ANTIDEP_N = integer(0),
                             N_RX = integer(0))
}

## ---- 3. Merge ---------------------------------------------------------------
raw <- demo |>
  dplyr::left_join(dr1, by = "SEQN") |>
  dplyr::left_join(dr2, by = "SEQN") |>
  dplyr::left_join(fped, by = "SEQN") |>
  dplyr::left_join(cfq,  by = "SEQN") |>
  dplyr::left_join(dpq,  by = "SEQN") |>
  dplyr::left_join(bmx,  by = "SEQN") |>
  dplyr::left_join(smq,  by = "SEQN") |>
  dplyr::left_join(alq,  by = "SEQN") |>
  dplyr::left_join(paq,  by = "SEQN") |>
  dplyr::left_join(diq,  by = "SEQN") |>
  dplyr::left_join(bpq,  by = "SEQN") |>
  dplyr::left_join(mcq,  by = "SEQN") |>
  dplyr::left_join(rx_flags, by = "SEQN")

if (!is.null(slq)) raw <- dplyr::left_join(raw, slq, by = "SEQN")
if (!is.null(ghb)) raw <- dplyr::left_join(raw, ghb, by = "SEQN")
if (!is.null(ohx)) raw <- dplyr::left_join(raw, ohx, by = "SEQN")
if (!"LBXGH"     %in% names(raw)) raw$LBXGH     <- NA_real_
if (!"ANTIDEP_N" %in% names(raw)) raw$ANTIDEP_N <- NA_integer_
if (!"N_RX"      %in% names(raw)) raw$N_RX      <- NA_integer_

message("  merged rows: ", nrow(raw))

## ---- 4. Derive --------------------------------------------------------------
message("Deriving analysis variables ...")

DPQ_ITEMS <- sprintf("DPQ0%d0", 1:9)

d <- raw |>
  dplyr::mutate(
    ## --- survey design -----------------------------------------------------
    CYCLE   = factor(CYCLE, levels = c("2011-2012", "2013-2014")),
    ## Two 2-year cycles pooled -> halve the 2-year dietary weights.
    WT_2DAY = ifelse(is.na(WTDR2D),   0, WTDR2D)   / 2,
    WT_DAY1 = ifelse(is.na(WTDRD1),   0, WTDRD1)   / 2,
    WT_MEC  = ifelse(is.na(WTMEC2YR), 0, WTMEC2YR) / 2,

    ## --- demographics ------------------------------------------------------
    AGE     = RIDAGEYR,
    AGE_CAT = factor(ifelse(RIDAGEYR < 70, "60-69", "70+"),
                     levels = c("60-69", "70+")),
    SEX     = factor(RIAGENDR, levels = c(1, 2), labels = c("Male", "Female")),
    ## RACE_FULL keeps the six RIDRETH3 categories for Table 1 and for the
    ## subgroup analysis. RACE is the four-level version carried into regression
    ## models: with ~32 design df, five race parameters is a quarter of the
    ## variance budget, and the two Hispanic groups and the Asian/other groups
    ## are combined rather than the exposure contrasts being estimated with a
    ## rank-deficient covariance matrix. See SAP section 6.1.
    RACE_FULL = factor(RIDRETH3, levels = c(3, 1, 2, 4, 6, 7),
                       labels = c("Non-Hispanic White", "Mexican American",
                                  "Other Hispanic", "Non-Hispanic Black",
                                  "Non-Hispanic Asian", "Other/multiracial")),
    RACE = factor(dplyr::case_when(
      RIDRETH3 == 3        ~ "Non-Hispanic White",
      RIDRETH3 == 4        ~ "Non-Hispanic Black",
      RIDRETH3 %in% c(1, 2) ~ "Hispanic",
      RIDRETH3 %in% c(6, 7) ~ "Non-Hispanic Asian or other"),
      levels = c("Non-Hispanic White", "Non-Hispanic Black", "Hispanic",
                 "Non-Hispanic Asian or other")),
    EDUC = {
      e <- na_codes(DMDEDUC2, c(7, 9))
      factor(dplyr::case_when(e %in% c(1, 2) ~ "<High school",
                              e == 3         ~ "High school/GED",
                              e == 4         ~ "Some college",
                              e == 5         ~ "College graduate+"),
             levels = c("<High school", "High school/GED",
                        "Some college", "College graduate+"))
    },
    PIR = INDFMPIR,
    ## As with race: MARITAL_FULL describes, MARITAL adjusts. The four-level
    ## version costs three parameters and overlaps heavily with LIVE_ALONE,
    ## which is retained because living arrangement, not marital history, is
    ## the plausible pathway to diet and to social isolation.
    MARITAL_FULL = {
      m <- na_codes(DMDMARTL, c(77, 99))
      factor(dplyr::case_when(m %in% c(1, 6) ~ "Married/partnered",
                              m == 2         ~ "Widowed",
                              m %in% c(3, 4) ~ "Divorced/separated",
                              m == 5         ~ "Never married"),
             levels = c("Married/partnered", "Widowed",
                        "Divorced/separated", "Never married"))
    },
    MARITAL = {
      m <- na_codes(DMDMARTL, c(77, 99))
      factor(dplyr::case_when(m %in% c(1, 6)       ~ "Married/partnered",
                              m %in% c(2, 3, 4, 5) ~ "Not partnered"),
             levels = c("Married/partnered", "Not partnered"))
    },
    LIVE_ALONE = factor(ifelse(DMDHHSIZ == 1, "Yes", "No"), levels = c("No", "Yes")),

    ## --- dietary recall quality and energy ---------------------------------
    D1_OK = !is.na(DR1DRSTZ) & DR1DRSTZ == 1,
    D2_OK = !is.na(DR2DRSTZ) & DR2DRSTZ == 1,
    KCAL  = mean2(DR1TKCAL, DR2TKCAL),
    ## --- EXPOSURE ----------------------------------------------------------
    ## USDA Food Patterns: 1/2 oz of nuts = 1 oz-equivalent of protein foods,
    ## so 1 oz-eq = 14.175 g and a 1-ounce (28.35 g) serving = 2 oz-eq.
    NUTS_OZEQ    = mean2(D1_PF_NUTSDS, D2_PF_NUTSDS),
    NUTS_OZEQ_D1 = D1_PF_NUTSDS,
    NUTS_G       = NUTS_OZEQ * PARAMS$OZEQ_TO_G,
    NUTS_ANY     = ifelse(is.na(NUTS_OZEQ), NA_integer_, as.integer(NUTS_OZEQ > 0)),
    NUTS_DENS    = ifelse(!is.na(KCAL) & KCAL > 0, NUTS_OZEQ / KCAL * 1000, NA_real_),
    DGA_MET      = ifelse(is.na(NUTS_OZEQ), NA_integer_,
                          as.integer(NUTS_OZEQ >= PARAMS$DGA_OZEQ_PER_DAY)),

    ## --- other FPED components (2-day means) -------------------------------
    F_TOTAL      = mean2(D1_F_TOTAL,      D2_F_TOTAL),
    V_TOTAL      = mean2(D1_V_TOTAL,      D2_V_TOTAL),
    G_WHOLE      = mean2(D1_G_WHOLE,      D2_G_WHOLE),
    ADD_SUGARS   = mean2(D1_ADD_SUGARS,   D2_ADD_SUGARS),
    PF_TOTAL     = mean2(D1_PF_TOTAL,     D2_PF_TOTAL),
    PF_MPS_TOTAL = mean2(D1_PF_MPS_TOTAL, D2_PF_MPS_TOTAL),
    PF_LEGUMES   = mean2(D1_PF_LEGUMES,   D2_PF_LEGUMES),
    PF_SOY       = mean2(D1_PF_SOY,       D2_PF_SOY),
    PF_CUREDMEAT = mean2(D1_PF_CUREDMEAT, D2_PF_CUREDMEAT),
    D_TOTAL      = mean2(D1_D_TOTAL,      D2_D_TOTAL),
    PF_EGGS      = mean2(D1_PF_EGGS,      D2_PF_EGGS),
    G_REFINED    = mean2(D1_G_REFINED,    D2_G_REFINED),
    SOLID_FATS   = mean2(D1_SOLID_FATS,   D2_SOLID_FATS),
    OILS         = mean2(D1_OILS,         D2_OILS),

    ## --- DEPRESSION: PHQ-9 -------------------------------------------------
    dplyr::across(dplyr::all_of(DPQ_ITEMS), ~ na_codes(.x, c(7, 9))),
    PHQ_NMISS = rowSums(is.na(dplyr::across(dplyr::all_of(DPQ_ITEMS)))),
    PHQ9      = ifelse(PHQ_NMISS == 0,
                       rowSums(dplyr::across(dplyr::all_of(DPQ_ITEMS)), na.rm = TRUE),
                       NA_real_),
    PHQ9_PRO  = ifelse(PHQ_NMISS <= 2,
                       rowMeans(dplyr::across(dplyr::all_of(DPQ_ITEMS)), na.rm = TRUE) * 9,
                       NA_real_),
    DEP_MAJOR = ifelse(is.na(PHQ9), NA_integer_,
                       as.integer(PHQ9 >= PARAMS$PHQ_CUT_MAJOR)),
    DEP_ANY   = ifelse(is.na(PHQ9), NA_integer_,
                       as.integer(PHQ9 >= PARAMS$PHQ_CUT_ANY)),
    PHQ_SOMATIC = ifelse(PHQ_NMISS == 0, DPQ030 + DPQ040 + DPQ050 + DPQ080, NA_real_),
    PHQ_COGAFF  = ifelse(PHQ_NMISS == 0,
                         DPQ010 + DPQ020 + DPQ060 + DPQ070 + DPQ090, NA_real_),

    ## --- COGNITION ---------------------------------------------------------
    ## Sentinel codes are zapped only where they cannot be real scores.
    ## CERAD trials and delayed recall are 0-10 and Animal Fluency rarely
    ## exceeds 40, so 77/99 are non-responses. DSST ranges up to ~105, so 99 is
    ## a plausible real score and is deliberately NOT zapped.
    CFDCST1 = na_codes(CFDCST1, c(77, 99)),
    CFDCST2 = na_codes(CFDCST2, c(77, 99)),
    CFDCST3 = na_codes(CFDCST3, c(77, 99)),
    CFDCSR  = na_codes(CFDCSR,  c(77, 99)),
    CFDAST  = na_codes(CFDAST,  c(77, 99)),
    CERAD_IMM = CFDCST1 + CFDCST2 + CFDCST3,   # 0-30
    CERAD_DEL = CFDCSR,                        # 0-10
    AFT       = CFDAST,
    DSST      = CFDDS,
    CFALANG_F = factor(dplyr::case_when(CFALANG == 1     ~ "English",
                                        CFALANG == 2     ~ "Spanish",
                                        !is.na(CFALANG)  ~ "Other"),
                       levels = c("English", "Spanish", "Other")),

    ## --- anthropometry -----------------------------------------------------
    BMI   = BMXBMI,
    OBESE = factor(ifelse(BMXBMI >= 30, "Yes", "No"), levels = c("No", "Yes")),

    ## --- smoking -----------------------------------------------------------
    SMOKE = {
      s20 <- na_codes(SMQ020, c(7, 9)); s40 <- na_codes(SMQ040, c(7, 9))
      factor(dplyr::case_when(s20 == 2                    ~ "Never",
                              s20 == 1 & s40 == 3         ~ "Former",
                              s20 == 1 & s40 %in% c(1, 2) ~ "Current"),
             levels = c("Never", "Former", "Current"))
    },

    ## --- alcohol -----------------------------------------------------------
    ALQ120Q_C = na_codes(ALQ120Q, c(777, 999)),
    ALQ130_C  = na_codes(ALQ130,  c(777, 999)),
    DRINKS_DAY = ALQ120Q_C *
      dplyr::case_when(ALQ120U == 1 ~ 52, ALQ120U == 2 ~ 12,
                       ALQ120U == 3 ~ 1,  TRUE ~ NA_real_) *
      ALQ130_C / 365,
    ALCOHOL_FULL = {
      a101 <- na_codes(ALQ101, c(7, 9)); a110 <- na_codes(ALQ110, c(7, 9))
      heavy <- (RIAGENDR == 2 & DRINKS_DAY > 1) | (RIAGENDR == 1 & DRINKS_DAY > 2)
      factor(dplyr::case_when(
        a101 == 2 & (is.na(a110) | a110 == 2)         ~ "Never",
        a101 == 2 & a110 == 1                         ~ "Former",
        !is.na(ALQ120Q_C) & ALQ120Q_C == 0            ~ "Former",
        !is.na(heavy) & heavy                         ~ "Current heavy",
        !is.na(DRINKS_DAY)                            ~ "Current moderate",
        a101 == 1                                     ~ "Current moderate"),
        levels = c("Never", "Former", "Current moderate", "Current heavy"))
    },
    ## Never and former drinkers are pooled for modelling. They differ, and the
    ## "sick quitter" problem is real, but three parameters for alcohol is not
    ## affordable against ~32 design df, and the never/former distinction is not
    ## the contrast this study is about. ALCOHOL_FULL keeps all four for Table 1
    ## and for the sensitivity analysis that separates them.
    ALCOHOL = factor(dplyr::case_when(
      ALCOHOL_FULL %in% c("Never", "Former") ~ "Never or former",
      ALCOHOL_FULL == "Current moderate"     ~ "Current moderate",
      ALCOHOL_FULL == "Current heavy"        ~ "Current heavy"),
      levels = c("Never or former", "Current moderate", "Current heavy")),

    ## --- physical activity (GPAQ items -> MET-min/week) --------------------
    ## Each domain is gated by a yes/no screener; the days and minutes items are
    ## skipped when the answer is no. rowSums(na.rm = TRUE) alone would be wrong
    ## in the opposite direction to the comorbidity bug above: it returns 0 for
    ## someone with no physical-activity data at all, silently labelling every
    ## non-respondent "Inactive". Here a "no" screener contributes a real 0 and
    ## a missing screener contributes NA, so PA_METMIN is NA only when no domain
    ## was observed.
    PA_METMIN = {
      dy  <- function(v) na_codes(v, c(77, 99))
      mn  <- function(v) na_codes(v, c(7777, 9999))
      dom <- function(gate, days, mins, met) {
        g <- na_codes(gate, c(7, 9))
        ifelse(!is.na(g) & g == 2, 0, met * dy(days) * mn(mins))
      }
      m <- cbind(dom(PAQ605, PAQ610, PAD615, 8),   # vigorous work
                 dom(PAQ620, PAQ625, PAD630, 4),   # moderate work
                 dom(PAQ635, PAQ640, PAD645, 4),   # walking / bicycling
                 dom(PAQ650, PAQ655, PAD660, 8),   # vigorous recreation
                 dom(PAQ665, PAQ670, PAD675, 4))   # moderate recreation
      ifelse(rowSums(!is.na(m)) == 0, NA_real_, rowSums(m, na.rm = TRUE))
    },
    PA_CAT = factor(dplyr::case_when(PA_METMIN == 0   ~ "Inactive",
                                     PA_METMIN < 600  ~ "Insufficiently active",
                                     PA_METMIN >= 600 ~ "Active"),
                    levels = c("Inactive", "Insufficiently active", "Active")),

    ## --- clinical ----------------------------------------------------------
    ## NHANES gates the follow-up items: DIQ050/DIQ070 are asked only of people
    ## who answered DIQ010 as diabetic or borderline, and BPQ050A only of people
    ## who reported being told they had high blood pressure. Those items are
    ## therefore NA *by skip pattern* for everyone else. Combining them with `|`
    ## propagates that NA, because FALSE | NA is NA in R -- so every respondent
    ## who did not have the condition came out missing instead of "No". The
    ## helper below treats a non-missing FALSE as informative and returns NA
    ## only when every component is genuinely unobserved.
    DIABETES = {
      a  <- na_codes(DIQ010,  c(7, 9))
      b  <- na_codes(DIQ050,  c(7, 9))
      cc <- na_codes(DIQ070,  c(7, 9))
      hb <- ifelse(is.na(LBXGH), NA, LBXGH >= 6.5)
      any_yes_na(cbind(a == 1, b == 1, cc == 1, hb))
    },
    HTN = {
      b020 <- na_codes(BPQ020,  c(7, 9))
      b050 <- na_codes(BPQ050A, c(7, 9))
      any_yes_na(cbind(b020 == 1, b050 == 1))
    },
    CVD = {
      v <- cbind(na_codes(MCQ160B, c(7, 9)), na_codes(MCQ160C, c(7, 9)),
                 na_codes(MCQ160D, c(7, 9)), na_codes(MCQ160E, c(7, 9))) == 1
      any_yes_na(v)
    },
    STROKE = { z <- na_codes(MCQ160F, c(7, 9))
      factor(ifelse(is.na(z), NA, ifelse(z == 1, "Yes", "No")), levels = c("No", "Yes")) },
    CANCER = { z <- na_codes(MCQ220, c(7, 9))
      factor(ifelse(is.na(z), NA, ifelse(z == 1, "Yes", "No")), levels = c("No", "Yes")) },

    ## Participants absent from RXQ_RX reported no prescription medications.
    ANTIDEP = factor(ifelse(!is.na(ANTIDEP_N) & ANTIDEP_N == 1, "Yes", "No"),
                     levels = c("No", "Yes")),
    N_RX    = ifelse(is.na(N_RX), 0L, N_RX)
  )

## ---- 4b. Revision variables (added after peer review; see SAP v3.0, s.11) ---
## Dentition. Natural teeth are counted as permanent teeth present (code 2)
## across all 32 positions. Implants (3) and root fragments (5) are not natural
## teeth; 4 = absent; 9 = could not assess. The count is missing unless the
## dentition exam was completed (OHDDESTS == 1), so a partial exam cannot
## masquerade as edentulism. Twenty natural teeth is the WHO/FDI definition of a
## functional dentition and the threshold most relevant to chewing hard foods.
tooth_present <- if (all(TOOTH_VARS %in% names(d))) {
  as.matrix(d[, TOOTH_VARS]) == 2
} else NULL

d <- d |>
  dplyr::mutate(
    DENT_EXAM = if (!is.null(tooth_present) && "OHDDESTS" %in% names(d))
                  !is.na(OHDDESTS) & OHDDESTS == 1 else NA,
    N_TEETH   = if (!is.null(tooth_present))
                  ifelse(DENT_EXAM %in% TRUE, rowSums(tooth_present, na.rm = TRUE),
                         NA_real_) else NA_real_,
    DENT_FUNC = factor(dplyr::case_when(is.na(N_TEETH) ~ NA_character_,
                                        N_TEETH >= 20  ~ "Yes",
                                        TRUE           ~ "No"),
                       levels = c("No", "Yes")),
    DENT_CAT  = factor(dplyr::case_when(is.na(N_TEETH) ~ NA_character_,
                                        N_TEETH == 0   ~ "Edentulous",
                                        N_TEETH <  20  ~ "1-19 teeth",
                                        N_TEETH <  28  ~ "20-27 teeth",
                                        TRUE           ~ "28-32 teeth"),
                       levels = c("Edentulous", "1-19 teeth",
                                  "20-27 teeth", "28-32 teeth")),

    ## Days consumed. Two recalls cannot separate habitual abstainers from
    ## episodic consumers, but they can separate people who reported nuts on
    ## neither day, one day, or both. "Both days" is the closest this design
    ## comes to habitual consumption, and is the exposure the reviewer asked for.
    NUTS_D1_ANY = ifelse(is.na(D1_PF_NUTSDS), NA, D1_PF_NUTSDS > 0),
    NUTS_D2_ANY = ifelse(is.na(D2_PF_NUTSDS), NA, D2_PF_NUTSDS > 0),
    NUTS_DAYS   = factor(dplyr::case_when(
                    is.na(NUTS_D1_ANY) | is.na(NUTS_D2_ANY) ~ NA_character_,
                    !NUTS_D1_ANY & !NUTS_D2_ANY ~ "Neither day",
                     NUTS_D1_ANY &  NUTS_D2_ANY ~ "Both days",
                    TRUE                        ~ "One day only"),
                    levels = c("Neither day", "One day only", "Both days")),
    ## 2-day mean among both-day consumers only, for the dose-response check
    NUTS_OZEQ_BOTH = ifelse(NUTS_DAYS %in% "Both days", NUTS_OZEQ, NA_real_)
  )

if (is.null(tooth_present)) {
  message("  !! OHXDEN not available: dentition variables are all NA and the",
          " dentition models in 08_revision.R will be skipped.")
} else {
  message(sprintf("  dentition exam complete: %d of %d aged 60+; edentulous %.1f%%, ",
                  sum(d$DENT_EXAM %in% TRUE & d$RIDAGEYR >= 60, na.rm = TRUE),
                  sum(d$RIDAGEYR >= 60, na.rm = TRUE),
                  100 * mean(d$N_TEETH[d$RIDAGEYR >= 60] == 0, na.rm = TRUE)),
          sprintf("functional dentition %.1f%%",
                  100 * mean(d$DENT_FUNC[d$RIDAGEYR >= 60] == "Yes", na.rm = TRUE)))
}

if ("SLD010H" %in% names(d)) d$SLEEP_HR <- na_codes(d$SLD010H, c(77, 99))

## ---- 5. Eligibility flags ---------------------------------------------------
d <- d |>
  dplyr::mutate(
    ELIG_AGE   = !is.na(AGE) & AGE >= 60,
    ELIG_MEC   = !is.na(RIDSTATR) & RIDSTATR == 2,
    ELIG_DIET  = D1_OK & D2_OK & WT_2DAY > 0 &
                 !is.na(D1_PF_NUTSDS) & !is.na(D2_PF_NUTSDS),
    ELIG_DIET1 = D1_OK & WT_DAY1 > 0 & !is.na(D1_PF_NUTSDS),
    HAS_PHQ    = !is.na(PHQ9),
    HAS_COG    = !is.na(CERAD_IMM) & !is.na(CERAD_DEL) &
                 !is.na(AFT) & !is.na(DSST),

    IN_DEP    = ELIG_AGE & ELIG_MEC & ELIG_DIET  & HAS_PHQ,
    IN_COG    = ELIG_AGE & ELIG_MEC & ELIG_DIET  & HAS_COG,
    IN_DEP_D1 = ELIG_AGE & ELIG_MEC & ELIG_DIET1 & HAS_PHQ,
    IN_COG_D1 = ELIG_AGE & ELIG_MEC & ELIG_DIET1 & HAS_COG,

    KCAL_IMPLAUSIBLE = dplyr::case_when(
      is.na(KCAL) | is.na(SEX) ~ NA,
      SEX == "Male"   ~ KCAL < PARAMS$KCAL_MIN_M | KCAL > PARAMS$KCAL_MAX_M,
      SEX == "Female" ~ KCAL < PARAMS$KCAL_MIN_F | KCAL > PARAMS$KCAL_MAX_F)
  )

## CFALANG is English/Spanish in these cycles; drop the empty "Other" level so
## it does not produce an NA coefficient in every cognitive model.
d$CFALANG_F <- droplevels(d$CFALANG_F)

## ---- 5b. Two-day mean nutrient intakes --------------------------------------
## One column per nutrient, N_<stem>, on the same 2-day-mean basis as the
## exposure so Table 1c compares like with like. Nutrients absent from a cycle
## are reported rather than silently dropped.
missing_nutrients <- character(0)
for (i in seq_len(nrow(NUTRIENTS))) {
  s  <- NUTRIENTS$stem[i]
  v1 <- paste0("DR1T", s); v2 <- paste0("DR2T", s)
  if (!v1 %in% names(d) || !v2 %in% names(d)) {
    missing_nutrients <- c(missing_nutrients, s); next
  }
  d[[paste0("N_", s)]] <- mean2(d[[v1]], d[[v2]])
}
if (length(missing_nutrients)) {
  message("  !! nutrient variables not found, omitted from Table 1c: ",
          paste(missing_nutrients, collapse = ", "))
}
NUTRIENTS <- NUTRIENTS[!NUTRIENTS$stem %in% missing_nutrients, ]
message("  nutrient panel: ", nrow(NUTRIENTS), " nutrients, 2-day means")

## ---- 6. Exposure categories and spline basis --------------------------------
g_lab <- round(PARAMS$NUT_CUTS[-1] * PARAMS$OZEQ_TO_G, 1)
lab   <- c("0 (non-consumer)",
           sprintf(">0-<%.1f oz-eq/d (<%.1f g/d)",
                   PARAMS$NUT_CUTS[2], g_lab[1]),
           sprintf("%.1f-<%.1f oz-eq/d (%.1f-<%.1f g/d)",
                   PARAMS$NUT_CUTS[2], PARAMS$NUT_CUTS[3], g_lab[1], g_lab[2]),
           sprintf(">=%.1f oz-eq/d (>=%.1f g/d)",
                   PARAMS$NUT_CUTS[3], g_lab[2]))

## Built with explicit conditions, not cut(). With breaks starting (-Inf, 0] and
## right = FALSE, cut() puts zero intake in the FIRST CONSUMER bin, silently
## emptying the non-consumer reference category and contaminating every
## comparison. The categories below are stated explicitly so that cannot happen.
d$NUTS_CAT <- factor(dplyr::case_when(
  is.na(d$NUTS_OZEQ)                 ~ NA_character_,
  d$NUTS_OZEQ <= 0                   ~ lab[1],
  d$NUTS_OZEQ <  PARAMS$NUT_CUTS[2]  ~ lab[2],
  d$NUTS_OZEQ <  PARAMS$NUT_CUTS[3]  ~ lab[3],
  TRUE                               ~ lab[4]),
  levels = lab)

stopifnot(sum(d$NUTS_CAT == lab[1], na.rm = TRUE) > 0)   # reference must exist

idx_dep <- which(d$IN_DEP)
cons    <- which(d$IN_DEP & !is.na(d$NUTS_OZEQ) & d$NUTS_OZEQ > 0)

## Weighted consumer tertiles (sensitivity exposure)
ter <- wtd_quantile(d$NUTS_OZEQ[cons], d$WT_2DAY[cons], c(1/3, 2/3))
d$NUTS_TERT <- factor(dplyr::case_when(
  is.na(d$NUTS_OZEQ)    ~ NA_character_,
  d$NUTS_OZEQ == 0      ~ "Non-consumer",
  d$NUTS_OZEQ <= ter[1] ~ "Consumer T1",
  d$NUTS_OZEQ <= ter[2] ~ "Consumer T2",
  TRUE                  ~ "Consumer T3"),
  levels = c("Non-consumer", "Consumer T1", "Consumer T2", "Consumer T3"))

## Weighted median intake within each category, for tests of linear trend
med_by_cat <- vapply(levels(d$NUTS_CAT), function(l) {
  ix <- idx_dep[which(d$NUTS_CAT[idx_dep] == l)]
  if (!length(ix)) return(NA_real_)
  wtd_quantile(d$NUTS_OZEQ[ix], d$WT_2DAY[ix], 0.5)
}, numeric(1))
d$NUTS_TREND <- as.numeric(med_by_cat[as.character(d$NUTS_CAT)])

## Restricted cubic spline basis (Harrell parameterisation), knots at weighted
## percentiles AMONG CONSUMERS. All knots are > 0, so every basis column is
## exactly 0 at zero intake: NUTS_ANY carries the jump at zero and the spline
## describes the gradient among consumers (a two-part model).
rcs_basis <- function(x, knots) {
  kn <- sort(knots); k <- length(kn)
  stopifnot(k >= 3)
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

NUT_KNOTS <- wtd_quantile(d$NUTS_OZEQ[cons], d$WT_2DAY[cons], PARAMS$SPLINE_KNOTS_P)
if (any(is.na(NUT_KNOTS)) || length(unique(NUT_KNOTS)) < 3) {
  warning("Degenerate weighted spline knots; using unweighted consumer quantiles.")
  NUT_KNOTS <- as.numeric(stats::quantile(d$NUTS_OZEQ[cons],
                                          PARAMS$SPLINE_KNOTS_P, na.rm = TRUE))
}
B <- rcs_basis(ifelse(is.na(d$NUTS_OZEQ), 0, d$NUTS_OZEQ), NUT_KNOTS)
d$RCS1 <- ifelse(is.na(d$NUTS_OZEQ), NA_real_, B[, 1])
d$RCS2 <- ifelse(is.na(d$NUTS_OZEQ), NA_real_, B[, 2])

## ---- 7. Cognitive z-scores (design-weighted, in the analytic sample) --------
COG_TESTS <- c("CERAD_IMM", "CERAD_DEL", "AFT", "DSST")
idx_cog <- which(d$IN_COG)
zref <- list()
for (v in COG_TESTS) {
  m <- wtd_mean(d[[v]][idx_cog], d$WT_2DAY[idx_cog])
  s <- wtd_sd(  d[[v]][idx_cog], d$WT_2DAY[idx_cog])
  zref[[v]] <- c(mean = m, sd = s)
  d[[paste0("Z_", v)]] <- (d[[v]] - m) / s
}
zcols <- paste0("Z_", COG_TESTS)
d$Z_GLOBAL_RAW <- rowMeans(as.matrix(d[, zcols]), na.rm = FALSE)
gm <- wtd_mean(d$Z_GLOBAL_RAW[idx_cog], d$WT_2DAY[idx_cog])
gs <- wtd_sd(  d$Z_GLOBAL_RAW[idx_cog], d$WT_2DAY[idx_cog])
d$Z_GLOBAL <- (d$Z_GLOBAL_RAW - gm) / gs
zref[["GLOBAL"]] <- c(mean = gm, sd = gs)

## Binary low performance: below the weighted 25th percentile
for (v in c(zcols, "Z_GLOBAL")) {
  q <- wtd_quantile(d[[v]][idx_cog], d$WT_2DAY[idx_cog], PARAMS$LOWCOG_PCTILE)
  d[[paste0("LOW_", sub("^Z_", "", v))]] <-
    ifelse(is.na(d[[v]]), NA_integer_, as.integer(d[[v]] < q))
}

## ---- 8. Sample flow ---------------------------------------------------------
cc <- function(rows, vars) sum(rows & stats::complete.cases(as.data.frame(d)[, vars]))

flow <- tibble::tibble(
  Step = c("NHANES 2011-2014 participants (interviewed)",
           "  Aged >= 60 years",
           "  MEC examined",
           "  Reliable day-1 AND day-2 recall, WTDR2D > 0",
           "  Non-missing FPED PF_NUTSDS on both days",
           "  + complete PHQ-9  ->  DEPRESSION SAMPLE",
           "  + complete cognitive battery  ->  COGNITION SAMPLE",
           "  Depression sample with complete Model-3 covariates",
           "  Cognition sample with complete Model-3 covariates"),
  n = c(nrow(d),
        sum(d$ELIG_AGE),
        sum(d$ELIG_AGE & d$ELIG_MEC),
        sum(d$ELIG_AGE & d$ELIG_MEC & d$D1_OK & d$D2_OK & d$WT_2DAY > 0),
        sum(d$ELIG_AGE & d$ELIG_MEC & d$ELIG_DIET),
        sum(d$IN_DEP),
        sum(d$IN_COG),
        cc(d$IN_DEP, model_covars("m3", "dep")),
        cc(d$IN_COG, model_covars("m3", "cog"))))
save_table(flow, "TableS1_sample_flow")

## Structured version for the STROBE flow diagram in 06_figures.R. The table
## above holds cumulative counts; a flow chart also needs the number removed at
## each step, so both are stored and the arithmetic is done once, here.
n_all   <- flow$n[1]; n_age  <- flow$n[2]; n_mec  <- flow$n[3]
n_diet  <- flow$n[4]; n_expo <- flow$n[5]
n_dep   <- flow$n[6]; n_cog  <- flow$n[7]
n_dep3  <- flow$n[8]; n_cog3 <- flow$n[9]

FLOW <- list(
  main = tibble::tibble(
    label = c("NHANES 2011-2014 participants",
              "Aged 60 years and older",
              "MEC examined",
              "Two reliable dietary recalls\nwith a non-zero 2-day weight",
              "FPED nuts and seeds available\non both days"),
    n     = c(n_all, n_age, n_mec, n_diet, n_expo)),
  excl = tibble::tibble(
    label = c("Aged under 60 years",
              "Not MEC examined",
              "Recall missing, unreliable,\nor 2-day weight = 0",
              "PF_NUTSDS missing"),
    n     = c(n_all - n_age, n_age - n_mec, n_mec - n_diet, n_diet - n_expo)),
  arms = tibble::tibble(
    label   = c("Complete PHQ-9", "Complete cognitive battery"),
    n       = c(n_dep, n_cog),
    excl_lb = c("Incomplete PHQ-9", "Incomplete battery"),
    excl_n  = c(n_expo - n_dep, n_expo - n_cog),
    final_lb = c("DEPRESSION ANALYTIC SAMPLE\n(Model 3 complete cases)",
                 "COGNITION ANALYTIC SAMPLE\n(Model 3 complete cases)"),
    final_n = c(n_dep3, n_cog3),
    cov_lb  = c("Missing Model 3 covariates", "Missing Model 3 covariates"),
    cov_n   = c(n_dep - n_dep3, n_cog - n_cog3)))
saveRDS(FLOW, file.path(DIR_DERIVED, "flow.rds"))

## ---- 9. Missingness ---------------------------------------------------------
miss_vars <- intersect(unique(c("NUTS_OZEQ", "PHQ9", "Z_GLOBAL", COG_TESTS,
                                model_covars("m4", "dep"),
                                model_covars("m4", "cog"))), names(d))

miss_tab <- purrr::map_dfr(miss_vars, function(v) tibble::tibble(
  Variable        = v,
  n_missing_dep   = sum(is.na(d[[v]][idx_dep])),
  pct_missing_dep = round(100 * mean(is.na(d[[v]][idx_dep])), 1),
  n_missing_cog   = sum(is.na(d[[v]][idx_cog])),
  pct_missing_cog = round(100 * mean(is.na(d[[v]][idx_cog])), 1)))
miss_tab <- dplyr::arrange(miss_tab, dplyr::desc(pct_missing_dep))
save_table(miss_tab, "TableS2_missingness")

## ---- 9b. Covariate audit ----------------------------------------------------
## Two failure modes cost nothing to check here and are very expensive to find
## later: a covariate that deletes most of the sample under complete-case
## analysis, and a factor that ends up with a single observed level (which makes
## svyglm fail with "contrasts can be applied only to factors with 2 or more
## levels"). Both happen when an NHANES skip pattern is mishandled, and neither
## is visible in the marginal missingness table above.
audit <- purrr::map_dfr(c("dep", "cog"), function(ot) {
  base <- which(if (ot == "dep") d$IN_DEP else d$IN_COG)
  vars <- intersect(model_covars("m3", ot), names(d))
  bdf  <- as.data.frame(d)[base, vars, drop = FALSE]
  cc   <- base[stats::complete.cases(bdf)]
  purrr::map_dfr(vars, function(v) {
    x  <- d[[v]][base]
    xc <- d[[v]][cc]
    ## Rows complete on every OTHER covariate but missing this one: the cases
    ## this variable alone is responsible for deleting. A large value here
    ## points straight at the culprit when the sample collapses.
    others <- setdiff(vars, v)
    uniq   <- sum(is.na(x) & stats::complete.cases(bdf[, others, drop = FALSE]))
    tibble::tibble(
      Sample = ot, Variable = v, Class = class(x)[1],
      n_eligible = length(base),
      pct_missing = round(100 * mean(is.na(x)), 1),
      n_lost_uniquely = uniq,
      levels_observed = if (is.factor(x)) length(unique(xc[!is.na(xc)])) else NA_integer_,
      modal_pct = if (is.factor(xc) && sum(!is.na(xc)))
        round(100 * max(table(xc)) / sum(!is.na(xc)), 1) else NA_real_)
  })
})
save_table(audit, "TableS2b_covariate_audit")

## ---- 9c. Prevalence benchmarks ---------------------------------------------
## A derivation can produce two levels and still be wrong. Comparing each binary
## covariate against published NHANES estimates for adults aged >=60 catches the
## milder version of the same skip-pattern bug, where the "No" group is only
## partly lost and the prevalence comes out far too high.
BENCH <- tibble::tribble(
  ~Variable,  ~Level,     ~lo,  ~hi,  ~Source,
  "HTN",      "Yes",      50,   80,   "self-reported hypertension, adults 60+",
  "DIABETES", "Yes",      18,   38,   "diagnosed + HbA1c >=6.5%, adults 60+",
  "CVD",      "Yes",       8,   28,   "CHF/CHD/angina/MI, adults 60+",
  "STROKE",   "Yes",       3,   14,   "self-reported stroke, adults 60+",
  "CANCER",   "Yes",      13,   33,   "ever told cancer, adults 60+",
  "OBESE",    "Yes",      25,   50,   "BMI >=30, adults 60+",
  "DENT_FUNC","Yes",      40,   70,   ">=20 natural teeth, adults 60+ (NHANES 2011-14)",
  "DENT_CAT", "Edentulous", 12, 28,   "edentulous, adults 60+ (NHANES 2011-14)")

bench_tab <- purrr::pmap_dfr(BENCH, function(Variable, Level, lo, hi, Source) {
  if (!Variable %in% names(d)) return(NULL)
  x <- d[[Variable]][idx_dep]; w <- d$WT_2DAY[idx_dep]
  ok <- !is.na(x) & !is.na(w) & w > 0
  if (!any(ok)) return(NULL)
  p <- 100 * sum(w[ok] * (x[ok] == Level)) / sum(w[ok])
  tibble::tibble(Variable = Variable, Level = Level,
                 weighted_pct = round(p, 1),
                 expected_range = sprintf("%g-%g", lo, hi),
                 pct_missing = round(100 * mean(is.na(x)), 1),
                 flag = if (p < lo || p > hi) "OUTSIDE EXPECTED RANGE" else "ok",
                 Benchmark = Source)
})
if (nrow(bench_tab)) {
  save_table(bench_tab, "TableS2c_prevalence_checks")
  for (i in which(bench_tab$flag != "ok")) {
    message("  !! ", bench_tab$Variable[i], " = ", bench_tab$weighted_pct[i],
            "% (expected ", bench_tab$expected_range[i], "%), ",
            bench_tab$pct_missing[i], "% missing -- check the derivation")
  }
}

for (ot in c("dep", "cog")) {
  base <- sum(if (ot == "dep") d$IN_DEP else d$IN_COG, na.rm = TRUE)
  vars <- intersect(model_covars("m3", ot), names(d))
  ix   <- which(if (ot == "dep") d$IN_DEP else d$IN_COG)
  kept <- sum(stats::complete.cases(as.data.frame(d)[ix, vars, drop = FALSE]))
  message(sprintf("  Model 3 complete cases, %s: %d of %d (%.0f%% retained)",
                  ot, kept, base, 100 * kept / base))
  if (kept < 0.6 * base) {
    warning("Model 3 keeps only ", round(100 * kept / base),
            "% of the ", ot, " sample. See TableS2b_covariate_audit.",
            call. = FALSE, immediate. = TRUE)
    worst <- audit |>
      dplyr::filter(Sample == ot) |>
      dplyr::arrange(dplyr::desc(pct_missing)) |>
      head(4)
    for (i in seq_len(nrow(worst)))
      message("    ", worst$Variable[i], ": ", worst$pct_missing[i], "% missing")
  }
}

bad <- dplyr::filter(audit, !is.na(levels_observed), levels_observed < 2)
if (nrow(bad)) {
  for (i in seq_len(nrow(bad))) {
    message("  !! ", bad$Variable[i], " (", bad$Sample[i],
            " sample) has only ", bad$levels_observed[i],
            " observed level among complete cases.")
  }
  stop("A model covariate has fewer than two observed levels, so every model ",
       "containing it will fail with 'contrasts can be applied only to factors ",
       "with 2 or more levels'. This almost always means an NHANES skip pattern ",
       "was mishandled: an item asked only of people WITH a condition was ",
       "combined with `|`, so everyone without it became NA rather than \"No\". ",
       "See TableS2b_covariate_audit.")
}

## ---- 10. Save ---------------------------------------------------------------
DERIV <- list(zref = zref, knots = NUT_KNOTS, tertiles = ter,
              cat_labels = lab, cog_tests = COG_TESTS,
              nutrients = NUTRIENTS)
saveRDS(d,     file.path(DIR_DERIVED, "analytic.rds"))
saveRDS(DERIV, file.path(DIR_DERIVED, "derivation_params.rds"))

message("Saved derived/analytic.rds  (", nrow(d), " rows x ", ncol(d), " cols)")
message("  Depression sample n = ", sum(d$IN_DEP),
        "  |  Cognition sample n = ", sum(d$IN_COG))
message("  Spline knots (oz-eq/d): ", paste(round(NUT_KNOTS, 3), collapse = ", "))
