## =============================================================================
## 99_run_all.R
## Runs the whole analysis end to end and writes the combined workbook.
##
## Put the R/ folder inside the project folder (the one holding the four
## fped_*.sas7bdat files) and source this file from there:
##   source("<project folder>/R/99_run_all.R")
## The project folder is worked out from where the scripts are, so no path
## needs editing. Results go to <project folder>/results/.
##
## 09_propensity.R (an exploratory propensity-score analysis, run once on
## 3 November 2026 and not reported) is not run from here.
## =============================================================================

## Finding 00_setup.R has to work three ways: source("99_run_all.R"),
## Rscript 99_run_all.R, and the script being pasted straight into the console.
## Pasted code has no source() frame, so the working directory is the only
## clue left; that is the case the error message below explains.
.find_here <- function() {
  cands <- character(0)

  ## 1. any frame carrying an ofile, which source() sets. Scan every frame
  ##    rather than assuming frame 1, since source() may be nested.
  n <- sys.nframe()
  if (n > 0) for (i in seq_len(n)) {
    of <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL)
    if (!is.null(of) && is.character(of) && nzchar(of))
      cands <- c(cands, dirname(normalizePath(of, mustWork = FALSE)))
  }

  ## 2. Rscript 99_run_all.R
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(fa))
    cands <- c(cands, dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", fa[1]),
                                                 fixed = TRUE), mustWork = FALSE)))

  ## 3. the working directory, or an R/ folder inside it
  cands <- c(cands, getwd(), file.path(getwd(), "R"))

  hit <- cands[file.exists(file.path(cands, "00_setup.R"))]
  if (length(hit)) return(list(dir = hit[1], tried = cands))
  list(dir = NA_character_, tried = cands)
}

.loc <- .find_here()
if (is.na(.loc$dir)) {
  stop("Cannot locate 00_setup.R. Looked in:\n  ",
       paste(unique(.loc$tried), collapse = "\n  "),
       "\n\nFix by sourcing this file by its full path rather than pasting it:\n",
       "  source(\"<project folder>/R/99_run_all.R\")\n",
       "or by setting the working directory to the project folder first.",
       call. = FALSE)
}
.here <- .loc$dir
message("Scripts: ", .here)

t_start <- Sys.time()

source(file.path(.here, "00_setup.R"))

## PROJ_DIR now exists. The scripts may sit in the project folder itself or in
## an R/ folder inside it; either way their project is the same folder 00_setup.R
## chose. If it is not (PROJ_DIR_OVERRIDE, NUTS_PROJ_DIR), results land somewhere
## other than beside the scripts, which is worth saying out loud.
.scripts_proj <- if (basename(.here) == "R") dirname(.here) else .here
if (!identical(normalizePath(.scripts_proj, winslash = "/", mustWork = FALSE),
               normalizePath(PROJ_DIR,      winslash = "/", mustWork = FALSE))) {
  message("  !! scripts are in   ", .here)
  message("  !! output goes to   ", PROJ_DIR)
  message("  !! these differ. Outputs will NOT appear beside the scripts.")
}

source(file.path(.here, "01_build_data.R"))
source(file.path(.here, "02_descriptives.R"))
source(file.path(.here, "03_primary_models.R"))
source(file.path(.here, "04_splines_interactions.R"))
source(file.path(.here, "05_sensitivity.R"))
source(file.path(.here, "08_revision.R"))
source(file.path(.here, "06_figures.R"))
source(file.path(.here, "07_tables_publication.R"))

## ---- Combined workbook ------------------------------------------------------
tabs <- .RESULT_STORE$tables
if (length(tabs)) {
  ## Excel sheet names are capped at 31 characters and must be unique
  nm <- substr(names(tabs), 1, 31)
  nm <- make.unique(nm, sep = "_")
  nm <- substr(nm, 1, 31)
  names(tabs) <- nm
  writexl::write_xlsx(tabs, file.path(DIR_RES, "All_results.xlsx"))
  message("Wrote results/All_results.xlsx  (", length(tabs), " sheets)")
}

## ---- DAG note referenced by the SAP ----------------------------------------
dag_txt <- c(
  "Assumed causal structure (adjustment sets in the SAP follow from this).",
  "",
  "  Age, sex, race/ethnicity  ->  nuts intake,  depression,  cognition",
  "  Education, income, marital status, living alone",
  "                            ->  nuts intake,  depression,  cognition",
  "  Smoking, alcohol, physical activity, BMI, total energy",
  "                            ->  nuts intake,  depression,  cognition",
  "  Diabetes, hypertension, CVD, stroke, cancer",
  "                            ->  nuts intake,  depression,  cognition",
  "",
  "Treated as NOT confounders and therefore excluded from Model 3:",
  "  Antidepressant use   -- consequence of depression (collider risk)",
  "  PHQ-9 in cognition models -- plausibly mediator, confounder, or consequence",
  "  Diet quality indices containing nuts -- overadjustment / collinearity",
  "  Dentition and chewing ability -- plausible confounder AND consequence of",
  "    cognitive decline; not in the primary model. Reported as one sensitivity",
  "    analysis (Model 3 + functional dentition, NHANES OHXDEN), with Model 3",
  "    in the same participants in the table footnote.",
  "",
  "Unresolvable by this design: reverse causation from depression or cognitive",
  "impairment to food purchasing, preparation, and recall accuracy.")
writeLines(dag_txt, file.path(DIR_FIG, "DAG.txt"))

## ---- Deviations log (created once, appended to by hand) --------------------
dev_path <- file.path(DIR_LOG, "deviations.md")
## The populated log lives outside results/ so that deleting results/ between
## runs does not erase it: in the project folder itself, or in a logs/ folder
## inside it. It is copied in; the template below is written only when no
## populated log exists in either place.
dev_src <- c(file.path(PROJ_DIR, "deviations.md"),
             file.path(PROJ_DIR, "logs", "deviations.md"))
dev_src <- dev_src[file.exists(dev_src)]
if (length(dev_src)) {
  ## the more recently edited one, if both exist
  dev_src <- dev_src[which.max(file.mtime(dev_src))]
  file.copy(dev_src, dev_path, overwrite = TRUE)
  message("Copied ", if (basename(dirname(dev_src)) == "logs") "logs/" else "",
          "deviations.md into results/logs/")
}
if (!file.exists(dev_path)) {
  writeLines(c("# Deviations from the pre-specified analysis plan", "",
               "Record every change made after the primary models were first run:",
               "date, what changed, and why. Analyses added after seeing results",
               "are reported as post hoc.", "",
               "| Date | Change | Reason |",
               "|---|---|---|"), dev_path)
}

## ---- Reproducibility --------------------------------------------------------
si <- utils::capture.output(utils::sessionInfo())
writeLines(c(paste("Run started:", format(t_start)),
             paste("Run finished:", format(Sys.time())),
             paste("Elapsed:", round(difftime(Sys.time(), t_start, units = "mins"), 2),
                   "minutes"),
             paste("Seed: 20240501"), "", si),
           file.path(DIR_LOG, "sessionInfo.txt"))

## ---- Did anything come out empty? -------------------------------------------
if (length(.RESULT_STORE$empty)) {
  message("\n", strrep("!", 70))
  message("THESE TABLES HAVE NO ROWS:")
  for (nm in .RESULT_STORE$empty) message("  - ", nm)
  message("An empty table means an upstream model failed. Diagnose it with:")
  message("  source(\"diagnose.R\")")
  message(strrep("!", 70))
}

message("\nDone in ",
        round(difftime(Sys.time(), t_start, units = "mins"), 2), " minutes.")
message("Tables:  ", DIR_TAB)
message("Figures: ", DIR_FIG)
message("Logs:    ", DIR_LOG)
