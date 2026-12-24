## =============================================================================
## 06_figures.R
## Every figure for the manuscript, in one place, to one standard.
##
## Reads the fitted objects saved by 01-05 and 08 rather than refitting
## anything, so a figure can never disagree with the table it sits next to.
## Run 01-05 and 08 first (99_run_all.R does this in the right order).
##
## The standard (what "publication ready" means here)
##   * Nothing in the image but the data, axes, keys and panel letters. Titles,
##     subtitles and the methods text live in the legend, which is written to
##     results/manuscript/Figure_legends.md (and .docx when officer is present)
##     from the same numbers the figure was drawn from.
##   * Fixed physical sizes: 88 mm (single column), 130 mm (1.5 column) or
##     180 mm (double column) wide, never taller than 225 mm. Text is set at
##     its final size, 8 pt for labels and 7 pt for tick marks and annotations,
##     so nothing has to be rescaled by the typesetter.
##   * One palette: a green for estimates, grey for comparators, orange for the
##     single reference line that needs to stand apart (Dietary Guidelines).
##     Safe under the common colour vision deficiencies and in greyscale.
##   * No grid. Axis lines, ticks and an explicit null line do that work.
##   * Typeset symbols: >= and <= are set as the real glyphs, ranges use an
##     en dash, negative numbers a minus sign, and lambda is lambda.
##   * Forest plots carry their numbers: every interval has the estimate and
##     95% CI printed beside it, and the reference category is drawn as an
##     open circle with no interval so it cannot be mistaken for a null result.
##   * Multi-panel figures are assembled here (patchwork), with panel letters,
##     so the file on disk is the figure that goes to the journal.
##
## Main:          Figure2  dose-response (A depression, B global cognition)
##                Figure3  categorical forest, depression
##                Figure4  categorical forest, cognition
##                Figure5  effect modification (A depression, B cognition)
## Supplementary: FigureS0 participant flow
##                FigureS1 exposure distribution (A zero mass, B consumers)
##                FigureS2 sensitivity analyses (A, B)
##                FigureS3 adjustment ladder, Models 1-4 (A, B)
##                FigureS4 outcome distributions by intake category
##                FigureS5 missing covariate data
##                FigureS6 dose-response, continuous PHQ-9 score
##                FigureS7 nutrient signature of nut consumption
##                FigureS8 dose-response, Digit Symbol
##                FigureS9 substitution, revised estimands (A, B)
## Post hoc:      FigureS10, FigureS11 change-point search (cognition,
##                depression); dentition is a row of Figure S2 since v3.2
##
## Every panel is design-weighted. Nothing here recomputes an estimate.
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

## patchwork assembles the multi-panel figures; it is installed alongside
## ggplot2 on the analysis machine (sessionInfo.txt) and is on CRAN.
if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("patchwork is required to assemble the multi-panel figures. Run:\n",
       "  install.packages('patchwork')")
}
if (utils::packageVersion("ggplot2") < "3.5.0") {
  stop("ggplot2 >= 3.5.0 is required for the figures. Run:\n",
       "  install.packages('ggplot2')")
}

message("\n=== 06_figures.R ===")

## =============================================================================
## 0. The standard: sizes, type, colour, theme
## =============================================================================
FIG <- list(
  W1 = 88, W15 = 130, W2 = 180,   # column widths, mm (single, 1.5, double)
  H_MAX = 225,                    # tallest a figure may be, mm
  BASE = 8, SMALL = 7,            # pt at final size: labels / ticks and notes
  FAMILY = "sans",                # Arial on Windows, Helvetica on a Mac
  ROW = 4.2                       # height of one forest-plot row, mm
)
## Panel letters. Springer titles use lower case, most US nutrition journals
## upper case; set PARAMS$FIG_TAG_CASE <- "lower" in 00_setup.R to switch.
TAGS <- if (identical(PARAMS$FIG_TAG_CASE, "lower")) letters else LETTERS

## Okabe-Ito derived. main = estimates; second = the comparator in paired
## plots; ref = the one reference line that must stand apart.
PAL <- c(main = "#2C6E49", second = "#7A7A7A", ref = "#D55E00",
         light = "#A9C7B5", band = "#2C6E49")
PAL_CAT <- c("#8C8C8C", "#9CC7AC", "#3F8F5F", "#1F4D34")

mm    <- function(x) grid::unit(x, "mm")
pt_mm <- function(pt) pt / ggplot2::.pt            # geom_text size is in mm

theme_pub <- function(base = FIG$BASE) {
  ggplot2::theme_classic(base_size = base, base_family = FIG$FAMILY) +
    ggplot2::theme(
      axis.line         = ggplot2::element_line(colour = "black", linewidth = 0.35),
      axis.ticks        = ggplot2::element_line(colour = "black", linewidth = 0.35),
      axis.ticks.length = ggplot2::unit(1.4, "pt"),
      axis.text         = ggplot2::element_text(colour = "black", size = FIG$SMALL),
      axis.title        = ggplot2::element_text(size = base),
      axis.title.x      = ggplot2::element_text(margin = ggplot2::margin(t = 2)),
      axis.title.y      = ggplot2::element_text(margin = ggplot2::margin(r = 2)),
      strip.background  = ggplot2::element_blank(),
      strip.text        = ggplot2::element_text(face = "bold", hjust = 0,
                                                size = base,
                                                margin = ggplot2::margin(b = 2)),
      legend.position   = "bottom",
      legend.title      = ggplot2::element_blank(),
      legend.text       = ggplot2::element_text(size = FIG$SMALL),
      legend.key.size   = ggplot2::unit(3.2, "mm"),
      legend.key.spacing.x = ggplot2::unit(3, "mm"),
      legend.margin     = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = ggplot2::unit(1.5, "mm"),
      plot.title        = ggplot2::element_blank(),
      plot.subtitle     = ggplot2::element_blank(),
      plot.caption      = ggplot2::element_blank(),
      plot.margin       = ggplot2::margin(2, 2.5, 1.5, 1.5, unit = "mm"),
      plot.tag          = ggplot2::element_text(face = "bold", size = base + 2),
      plot.tag.position = "topleft",
      panel.background  = ggplot2::element_blank(),
      plot.background   = ggplot2::element_blank())
}

## Empty theme for the text columns of a forest plot.
theme_col <- function() {
  ggplot2::theme_void(base_family = FIG$FAMILY) +
    ggplot2::theme(plot.margin = ggplot2::margin(2, 0, 1.5, 0, unit = "mm"),
                   legend.position = "none")
}

## ---- Typography -------------------------------------------------------------
tx <- function(x) {
  x <- gsub(">=", "\u2265", x, fixed = TRUE)
  x <- gsub("<=", "\u2264", x, fixed = TRUE)
  x <- gsub("2011-2014", "2011\u20132014", x, fixed = TRUE)
  x
}
neg  <- function(s) gsub("-", "\u2212", s, fixed = TRUE)
fnum <- function(v, digits = 2) ifelse(is.na(v), "",
                                       neg(formatC(v, format = "f", digits = digits)))
fest <- function(est, lo, hi, digits = 2) {
  ifelse(is.na(est) | is.na(lo), "",
         paste0(fnum(est, digits), " (", fnum(lo, digits), ", ", fnum(hi, digits), ")"))
}
big  <- function(n) format(n, big.mark = ",", trim = TRUE)
axis_num <- function(b) neg(formatC(b, format = "fg", digits = 4))

## Intake-category labels as they come out of 01_build_data.R, e.g.
## ">0-<0.5 oz-eq/d (<7.1 g/d)", re-set for print. The gram equivalents go in
## the legend, not the axis, because they double the width of every label.
cat_lab <- function(x) {
  x <- as.character(x)
  x <- ifelse(grepl("non-consumer", x, fixed = TRUE), "Non-consumers", x)
  x <- gsub(">=", "\u2265 ", x, fixed = TRUE)
  x <- gsub(">0-<", "> 0 to < ", x, fixed = TRUE)
  x <- gsub("([0-9])-<", "\\1 to < ", x)
  x <- gsub("(<", "(< ", x, fixed = TRUE)
  x <- gsub("  ", " ", x, fixed = TRUE)
  x
}
cat_short <- function(x) {
  x <- cat_lab(x)
  x <- sub(" \\(.*\\)$", "", x)               # drop the gram equivalent
  x
}
cat_axis <- function(x) {                     # for a crowded x axis
  x <- cat_short(x)
  x <- ifelse(x == "Non-consumers", "None", sub(" oz-eq/d$", "", x))
  x <- sub("^> 0 to < ", "<", x)
  x <- sub(" to < ", "\u2013<", x, fixed = TRUE)
  x <- sub("\u2265 ", "\u2265", x, fixed = TRUE)
  x
}

## ---- Output -----------------------------------------------------------------
## Sizes are in mm here; save_figure (00_setup.R) takes inches.
save_fig <- function(p, name, w, h) {
  if (h > FIG$H_MAX) {
    message("  . ", name, ": height ", round(h), " mm exceeds ", FIG$H_MAX,
            " mm and was reduced")
    h <- FIG$H_MAX
  }
  save_figure(p, name, width = w / 25.4, height = h / 25.4)
}

## ---- Legends ----------------------------------------------------------------
## Each figure registers its legend as it is drawn, with the numbers the
## figure used interpolated rather than typed, and everything is written once
## at the end. The journal gets the legends as text, not baked into the image.
.LEG <- list()
leg_add <- function(id, title, ...) {
  .LEG[[id]] <<- list(title = title, body = c(...))
  invisible(NULL)
}

LEG_DESIGN <- paste0(
  "Estimates account for the NHANES complex survey design (Taylor series ",
  "linearisation, strata SDMVSTRA, primary sampling units SDMVPSU) and use ",
  "the 2-day dietary weight WTDR2D divided by 2 for the two pooled cycles. ",
  "Confidence intervals use the t distribution on 32 design degrees of ",
  "freedom. These are cross-sectional associations; the design cannot ",
  "distinguish them from reverse causation.")

LEG_MODEL3 <- paste0(
  "Adjusted for age, sex, race and Hispanic origin, survey cycle, education, ",
  "family income-to-poverty ratio, marital status, living alone, total energy ",
  "intake, body mass index, smoking, alcohol, physical activity, diabetes, ",
  "hypertension, cardiovascular disease, stroke and cancer (Model 3); ",
  "cognitive models are additionally adjusted for the language of cognitive ",
  "testing.")

LEG_EXPOSURE <- paste0(
  "Nuts and seeds intake is the mean of two 24-hour dietary recalls, from the ",
  "USDA Food Patterns Equivalents Database component PF_NUTSDS (peanuts, tree ",
  "nuts and seeds; coconut excluded). In the USDA Food Patterns half an ounce ",
  "of nuts counts as one ounce-equivalent (oz-eq), so 1 oz-eq is 14.2 g, ",
  "0.5 oz-eq is 7.1 g, and a 1-ounce (28.35 g) serving equals 2 oz-eq. ",
  "Non-consumers reported no nuts or seeds on either recall day.")

LEG_Z <- paste0(
  "Cognitive z-scores are internal to this sample and design-weighted, so one ",
  "unit is one standard deviation of the score in US adults aged 60 years and ",
  "older.")

## ---- Inputs -----------------------------------------------------------------
read_res <- function(name) {
  if (!is.null(.RESULT_STORE$tables[[name]]))
    return(tibble::as_tibble(.RESULT_STORE$tables[[name]]))
  f <- file.path(DIR_TAB, paste0(name, ".csv"))
  if (!file.exists(f)) return(NULL)
  tibble::as_tibble(utils::read.csv(f, stringsAsFactors = FALSE,
                                    check.names = FALSE))
}
read_rds_safe <- function(fname) {
  f <- file.path(DIR_DERIVED, fname)
  if (!file.exists(f)) return(NULL)
  readRDS(f)
}
skip <- function(what, why) {
  message("  - skipped ", what, ": ", why)
  invisible(NULL)
}

d       <- read_rds_safe("analytic.rds")
DERIV   <- read_rds_safe("derivation_params.rds")
MODELS  <- read_rds_safe("models_primary.rds")
SPL     <- read_rds_safe("spline_curves.rds")
EFFMOD  <- read_rds_safe("effect_modification.rds")
SENS    <- read_rds_safe("sensitivity_numeric.rds")
RES     <- if (!is.null(MODELS)) MODELS$results else NULL

## The Model 3 complete-case flags are derived by each model script from the
## analytic file rather than stored in it, so they are derived here the same
## way (03_primary_models.R): eligible for the outcome and complete on every
## Model 3 covariate. Used only to place the rug of consumers on the
## dose-response curves.
if (!is.null(d)) {
  for (ot in c("dep", "cog")) {
    vars <- intersect(model_covars("m3", ot), names(d))
    d[[paste0("CC_", ot, "_m3")]] <-
      d[[if (ot == "dep") "IN_DEP" else "IN_COG"]] &
      stats::complete.cases(as.data.frame(d)[, vars, drop = FALSE])
  }
}

OZ      <- PARAMS$OZEQ_TO_G
DGA_G   <- PARAMS$DGA_OZEQ_PER_DAY * OZ
null_of <- function(expo) if (isTRUE(expo)) 1 else 0

## =============================================================================
## 1. The forest plot
## =============================================================================
## A forest plot is a table with a picture in one column, and it is built that
## way: a label column, then for each panel an interval column and one or more
## text columns, all sharing the same row positions. patchwork aligns the
## panels exactly, so a row label, its interval and its printed estimate are
## on one line whatever the axis below the interval column needs.
##
## labels : data frame, one row per line, top to bottom:
##            label (chr), kind ("header" or "item")
## panels : list of panels, each a list with
##            pts    data frame: id (row in labels), est, lo, hi,
##                   ref (lgl), and optionally grp (chr) and off (num)
##            cols   list of text columns: list(text = chr[nrow(labels)],
##                   header = chr, mm = num)
##            expo   lgl  xlab  chr  xlim  num[2] or NULL  breaks  num or NULL
##            band   num[2] or NULL   shaded reference interval
## Returns list(plot, h) where h is the figure height in mm.
log_breaks_nice <- function(lim) {
  for (s in list(c(0.0625, 0.125, 0.25, 0.5, 1, 2, 4, 8, 16),
                 c(0.5, 0.7, 1, 1.4, 2),
                 c(0.6, 0.8, 1, 1.25, 1.5),
                 c(0.7, 0.85, 1, 1.2))) {
    b <- s[s >= lim[1] & s <= lim[2]]
    if (length(b) >= 3) return(b)
  }
  scales::breaks_log(n = 4)(lim)
}

forest_plot <- function(labels, panels, label_mm = 40, tag = NULL,
                        colours = NULL, shapes = NULL, legend = FALSE,
                        extra_h = 0) {
  nr <- nrow(labels)
  labels$y    <- rev(seq_len(nr))
  ytop        <- nr + 1.15
  ylim        <- c(0.4, nr + 1.8)
  labels$face <- ifelse(labels$kind == "header", "bold", "plain")
  labels$xind <- ifelse(labels$kind == "header", 0, 0.045)
  ## A narrow interval column (two or more panels across the page) takes
  ## fewer axis breaks, or the tick labels run into each other.
  nb <- if (length(panels) > 1) 4 else 5

  pL <- ggplot2::ggplot(labels) +
    ggplot2::geom_text(ggplot2::aes(x = xind, y = y, label = label, fontface = face),
                       hjust = 0, size = pt_mm(FIG$BASE), family = FIG$FAMILY) +
    ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = ylim, expand = c(0, 0)) +
    ggplot2::coord_cartesian(clip = "off") +
    theme_col()
  if (!is.null(tag)) {
    pL <- pL + ggplot2::annotate("text", x = 0, y = ytop, label = tag, hjust = 0,
                                 vjust = 0.5, fontface = "bold",
                                 size = pt_mm(FIG$BASE + 2), family = FIG$FAMILY)
  }

  mid <- function(pn, show_legend) {
    pts <- pn$pts
    pts$y <- labels$y[pts$id] + (if (!is.null(pts$off)) pts$off else 0)
    null  <- null_of(pn$expo)
    ep <- pts[!pts$ref, , drop = FALSE]
    rp <- pts[ pts$ref, , drop = FALSE]
    xlim <- pn$xlim
    if (is.null(xlim)) {
      rr <- range(c(ep$lo, ep$hi, null), na.rm = TRUE)
      xlim <- if (isTRUE(pn$expo)) rr * c(0.88, 1.12) else rr + c(-1, 1) * 0.05 * diff(rr)
    }
    brk <- pn$breaks
    if (is.null(brk)) {
      ## automatic breaks may sit just outside the padded range; let them in
      brk  <- if (isTRUE(pn$expo)) log_breaks_nice(xlim) else scales::breaks_extended(n = nb)(xlim)
      xlim <- range(c(xlim, brk))
    } else {
      brk <- brk[brk >= xlim[1] & brk <= xlim[2]]
    }
    p <- ggplot2::ggplot()
    if (!is.null(pn$band)) {
      p <- p + ggplot2::annotate("rect", xmin = pn$band[1], xmax = pn$band[2],
                                 ymin = 0.4, ymax = nr + 0.6,
                                 fill = PAL[["band"]], alpha = 0.10)
    }
    p <- p + ggplot2::geom_vline(xintercept = null, linetype = "22",
                                 colour = "grey45", linewidth = 0.35)
    if (!is.null(ep$grp)) {
      p <- p +
        ggplot2::geom_segment(data = ep,
                              ggplot2::aes(x = lo, xend = hi, y = y, yend = y, colour = grp),
                              linewidth = 0.5, lineend = "butt", na.rm = TRUE) +
        ggplot2::geom_point(data = ep,
                            ggplot2::aes(x = est, y = y, colour = grp, shape = grp),
                            size = 1.6, fill = "white", na.rm = TRUE) +
        ggplot2::scale_colour_manual(values = colours, breaks = names(colours)) +
        ggplot2::scale_shape_manual(values = shapes, breaks = names(shapes))
    } else {
      p <- p +
        ggplot2::geom_segment(data = ep,
                              ggplot2::aes(x = lo, xend = hi, y = y, yend = y),
                              colour = PAL[["main"]], linewidth = 0.5,
                              lineend = "butt", na.rm = TRUE) +
        ggplot2::geom_point(data = ep, ggplot2::aes(x = est, y = y),
                            colour = PAL[["main"]], size = 1.6, na.rm = TRUE)
    }
    if (nrow(rp)) {
      rp$est <- null
      p <- p + ggplot2::geom_point(data = rp, ggplot2::aes(x = est, y = y),
                                   shape = 21, colour = PAL[["main"]],
                                   fill = "white", size = 1.6, stroke = 0.5)
    }
    if (isTRUE(pn$expo)) {
      p <- p + ggplot2::scale_x_log10(limits = xlim, breaks = brk,
                                      labels = function(b) format(b, drop0trailing = TRUE),
                                      oob = scales::oob_keep,
                                      expand = ggplot2::expansion(mult = 0.01))
    } else {
      p <- p + ggplot2::scale_x_continuous(limits = xlim, breaks = brk,
                                           labels = axis_num,
                                           oob = scales::oob_keep,
                                           expand = ggplot2::expansion(mult = 0.01))
    }
    if (!is.null(pn$tag)) {
      ## just outside the panel, so it never sits on the null line
      xt <- if (isTRUE(pn$expo)) xlim[1] / 1.12 else xlim[1] - 0.06 * diff(xlim)
      p <- p + ggplot2::annotate("text", x = xt, y = ytop, label = pn$tag,
                                 hjust = 0, vjust = 0.5, fontface = "bold",
                                 size = pt_mm(FIG$BASE + 2), family = FIG$FAMILY)
    }
    p + ggplot2::scale_y_continuous(limits = ylim, expand = c(0, 0)) +
      ggplot2::coord_cartesian(clip = "off") +
      ggplot2::labs(x = pn$xlab, y = NULL) +
      theme_pub() +
      ggplot2::theme(axis.line.y  = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank(),
                     axis.text.y  = ggplot2::element_blank(),
                     plot.margin  = ggplot2::margin(2, 1.5, 1.5, 1.5, unit = "mm"),
                     legend.position = if (show_legend) "bottom" else "none")
  }

  col <- function(cl) {
    df <- data.frame(y = labels$y, text = cl$text,
                     face = ifelse(labels$kind == "header", "italic", "plain"),
                     stringsAsFactors = FALSE)
    ggplot2::ggplot(df) +
      ggplot2::geom_text(ggplot2::aes(x = 0, y = y, label = text, fontface = face),
                         hjust = 0, size = pt_mm(FIG$SMALL), family = FIG$FAMILY,
                         na.rm = TRUE) +
      ggplot2::annotate("text", x = 0, y = ytop, label = cl$header, hjust = 0,
                        vjust = 0.5, fontface = "bold", size = pt_mm(FIG$SMALL),
                        family = FIG$FAMILY) +
      ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = ylim, expand = c(0, 0)) +
      ggplot2::coord_cartesian(clip = "off") +
      theme_col()
  }

  plots  <- list(pL)
  widths <- list(mm(label_mm))
  for (i in seq_along(panels)) {
    pn <- panels[[i]]
    plots  <- c(plots, list(mid(pn, show_legend = legend && i == 1)))
    widths <- c(widths, list(grid::unit(1, "null")))
    for (cl in pn$cols) {
      plots  <- c(plots, list(col(cl)))
      widths <- c(widths, list(mm(cl$mm)))
    }
  }
  w  <- do.call(grid::unit.c, widths)
  pw <- patchwork::wrap_plots(plots, nrow = 1, widths = w,
                              guides = if (legend) "collect" else "keep")
  if (legend) {
    ## one key for the whole figure, centred beneath it
    pw <- pw + patchwork::plot_annotation(
      theme = ggplot2::theme(legend.position = "bottom",
                             legend.text = ggplot2::element_text(size = FIG$SMALL,
                                                                 family = FIG$FAMILY),
                             legend.key.size = ggplot2::unit(3.2, "mm"),
                             legend.key.spacing.x = ggplot2::unit(3, "mm")))
  }
  list(plot = pw,
       h = (nr + 1.8) * FIG$ROW + 13 + (if (legend) 6 else 0) + extra_h)
}

## Rows for a categorical block (one outcome): a header line, then one line
## per intake category with the reference drawn as an open circle.
cat_block <- function(fr, header, expo, digits, labels, pts, text, lev_order) {
  labels[[length(labels) + 1]] <- data.frame(label = header, kind = "header")
  text <- c(text, "")
  for (l in lev_order) {
    hit <- fr[fr$Level == l, ]
    labels[[length(labels) + 1]] <- data.frame(label = cat_short(l), kind = "item")
    id <- length(labels)
    if (grepl("non-consumer", l, fixed = TRUE)) {
      ## the reference is known by name, not by a missing interval, so a
      ## category whose fit failed cannot masquerade as the reference
      pts[[length(pts) + 1]] <- data.frame(id = id, est = null_of(expo), lo = NA, hi = NA, ref = TRUE)
      text <- c(text, if (expo) "1.00 (reference)" else "0 (reference)")
    } else if (!nrow(hit) || is.na(hit$raw_lo[1])) {
      text <- c(text, "not estimated")
    } else {
      r <- hit[1, ]
      pts[[length(pts) + 1]] <- data.frame(id = id, est = r$raw_est, lo = r$raw_lo,
                                           hi = r$raw_hi, ref = FALSE)
      text <- c(text, fest(r$raw_est, r$raw_lo, r$raw_hi, digits))
    }
  }
  list(labels = labels, pts = pts, text = text)
}

## =============================================================================
## Figure S0. Participant flow
## =============================================================================
## Drawn from the counts 01_build_data.R computed so the diagram cannot drift
## from Table S1. Coordinates are millimetres on a 180 mm canvas; the figure is
## saved at exactly that size, so one unit here is one millimetre on the page.
FLOW <- read_rds_safe("flow.rds")

if (is.null(FLOW)) {
  skip("Figure S0", "flow.rds not found; run 01_build_data.R")
} else {
  ## A step that excludes nobody is not a step; drop it and the box after it.
  keep_x  <- FLOW$excl$n > 0
  main    <- FLOW$main[c(TRUE, keep_x), ]
  excl    <- FLOW$excl[keep_x, ]
  cm      <- function(n) format(n, big.mark = ",")
  lab_x   <- function(l) {                      # "Excluded: aged under 60 years"
    l <- gsub("\n", " ", l)
    l <- sub("2-day weight = 0", "zero 2-day weight", l, fixed = TRUE)
    paste0("Excluded: ", tolower(substr(l, 1, 1)), substring(l, 2))
  }
  wrap  <- function(s, width) paste(strwrap(tx(s), width = width), collapse = "\n")
  nline <- function(s) length(strsplit(s, "\n", fixed = TRUE)[[1]])
  LH    <- 3.0                                  # mm per line of 7 pt text
  box_h <- function(label, min_h = 12) max(min_h, LH * nline(label) + 4.5)

  W <- FIG$W2; GAP <- 11; MW <- 64; MX <- 90             # main column
  EW <- 50; EX <- 128 + EW / 2                            # exclusion column
  AW <- 46; AX <- c(4, 92) + AW / 2                       # the two arms
  XW <- 36; XX <- c(53, 141) + XW / 2                     # their exclusions
  JGAP <- 7; SEG <- 19                                    # junction drop; arm segments

  K <- nrow(main)
  main_lab <- vapply(seq_len(K), function(i)
    paste0(wrap(main$label[i], 34), "\nn = ", cm(main$n[i])), character(1))
  main_h   <- vapply(main_lab, box_h, numeric(1))
  excl_lab <- vapply(seq_len(nrow(excl)), function(i)
    paste0(wrap(lab_x(excl$label[i]), 30), "\nn = ", cm(excl$n[i])), character(1))
  arm_lab  <- paste0(FLOW$arms$label, "\nn = ", cm(FLOW$arms$n))
  arm_h    <- max(vapply(arm_lab, box_h, numeric(1)))
  fin_lab  <- vapply(1:2, function(k) {
    fl <- gsub("\n", " ", FLOW$arms$final_lb[k])
    fl <- paste0(toupper(substr(fl, 1, 1)), tolower(substring(fl, 2)))
    fl <- sub("model 3", "Model 3", fl, fixed = TRUE)
    paste0(wrap(fl, 28), "\nn = ", cm(FLOW$arms$final_n[k]))
  }, character(1))
  fin_h    <- max(vapply(fin_lab, box_h, numeric(1)))

  H <- 4 + sum(main_h) + (K - 1) * GAP + JGAP + SEG + arm_h + SEG + fin_h + 4
  ytop <- H - 4

  boxes <- list(); arrows <- list(); lines <- list()
  box <- function(x, y, w, h, label, fill, bold = FALSE) {
    boxes[[length(boxes) + 1]] <<- data.frame(x = x, y = y, w = w, h = h, label = label,
                                              fill = fill, face = if (bold) "bold" else "plain")
  }
  arrow <- function(x1, y1, x2, y2) {
    arrows[[length(arrows) + 1]] <<- data.frame(x = x1, y = y1, xend = x2, yend = y2)
  }
  line <- function(x1, y1, x2, y2) {
    lines[[length(lines) + 1]] <<- data.frame(x = x1, y = y1, xend = x2, yend = y2)
  }

  ## main column, top down
  cur <- ytop; ym <- numeric(K)
  for (i in seq_len(K)) {
    ym[i] <- cur - main_h[i] / 2
    box(MX, ym[i], MW, main_h[i], main_lab[i], "#EEF3EF")
    cur <- cur - main_h[i] - GAP
    if (i < K) {
      y_bot <- ym[i] - main_h[i] / 2; y_top <- y_bot - GAP
      arrow(MX, y_bot, MX, y_top)
      ymid <- (y_bot + y_top) / 2
      box(EX, ymid, EW, box_h(excl_lab[i]), excl_lab[i], "#F7F7F7")
      arrow(MX, ymid, EX - EW / 2, ymid)
    }
  }

  ## split into the two arms with orthogonal connectors
  y_last <- ym[K] - main_h[K] / 2
  yj  <- y_last - JGAP
  ya  <- yj - SEG - arm_h / 2
  yf  <- ya - arm_h / 2 - SEG - fin_h / 2
  line(MX, y_last, MX, yj)
  line(AX[1], yj, AX[2], yj)
  for (k in 1:2) {
    arrow(AX[k], yj, AX[k], ya + arm_h / 2)
    yx <- (yj + ya + arm_h / 2) / 2
    xl <- paste0(wrap(lab_x(FLOW$arms$excl_lb[k]), 22), "\nn = ", cm(FLOW$arms$excl_n[k]))
    box(XX[k], yx, XW, box_h(xl), xl, "#F7F7F7")
    arrow(AX[k], yx, XX[k] - XW / 2, yx)
    box(AX[k], ya, AW, arm_h, arm_lab[k], "#EEF3EF")
    arrow(AX[k], ya - arm_h / 2, AX[k], yf + fin_h / 2)
    yx2 <- (ya - arm_h / 2 + yf + fin_h / 2) / 2
    xl2 <- paste0(wrap(lab_x(FLOW$arms$cov_lb[k]), 22), "\nn = ", cm(FLOW$arms$cov_n[k]))
    box(XX[k], yx2, XW, box_h(xl2), xl2, "#F7F7F7")
    arrow(AX[k], yx2, XX[k] - XW / 2, yx2)
    box(AX[k], yf, AW, fin_h, fin_lab[k], "#D9E7DD", bold = TRUE)
  }

  bx <- do.call(rbind, boxes); ar <- do.call(rbind, arrows); ln <- do.call(rbind, lines)
  bx$xmin <- bx$x - bx$w / 2; bx$xmax <- bx$x + bx$w / 2
  bx$ymin <- bx$y - bx$h / 2; bx$ymax <- bx$y + bx$h / 2

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = ln, ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
                          colour = "grey30", linewidth = 0.35) +
    ggplot2::geom_segment(data = ar, ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
                          colour = "grey30", linewidth = 0.35,
                          arrow = grid::arrow(length = mm(1.6), type = "closed")) +
    ggplot2::geom_rect(data = bx, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin,
                                               ymax = ymax, fill = fill),
                       colour = "grey35", linewidth = 0.3) +
    ggplot2::geom_text(data = bx, ggplot2::aes(x = x, y = y, label = label, fontface = face),
                       size = pt_mm(FIG$SMALL), lineheight = 0.95, family = FIG$FAMILY) +
    ggplot2::scale_fill_identity() +
    ggplot2::coord_cartesian(xlim = c(0, W), ylim = c(0, H), expand = FALSE, clip = "off") +
    ggplot2::theme_void(base_family = FIG$FAMILY) +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))

  save_fig(p, "FigureS0_participant_flow", W, H)

  leg_add("S0", tx(paste0("Participant flow, NHANES 2011-2014, adults aged 60 years ",
                          "and older.")),
          paste0("Counts are unweighted. MEC, mobile examination centre. The two ",
                 "analytic samples overlap: a participant with both a complete PHQ-9 ",
                 "and a complete cognitive battery appears in both. Model 3 ",
                 "covariates are listed in the Methods; family income-to-poverty ",
                 "ratio accounts for most of the final exclusion. If the journal ",
                 "wants the flow diagram in the main text, this is Figure 1."))
}

## =============================================================================
## Figure 2. Spline dose-response (A depression, B global cognition)
## =============================================================================
## The curve starts at the first knot, not at zero, because the model is a
## two-part specification: non-consumers are a separate state, not the bottom
## of a gradient. Everything plotted is a contrast against non-consumers. The
## rug shows where the consumers in the analytic sample actually are, which is
## the first thing a reader needs to judge the right-hand end of the curve.
dose_panel <- function(cur, expo, ylab, rug_x = NULL, tag = NULL, ybreaks = NULL) {
  knots_g <- SPL$knots * OZ
  null <- null_of(expo)
  xmax <- max(cur$x_g)

  p <- ggplot2::ggplot(cur, ggplot2::aes(x = x_g, y = est)) +
    ggplot2::geom_vline(xintercept = knots_g, linetype = "dotted",
                        colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = DGA_G, linetype = "longdash",
                        colour = PAL[["ref"]], linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = null, linetype = "22",
                        colour = "grey40", linewidth = 0.35) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi),
                         fill = PAL[["main"]], alpha = 0.15) +
    ggplot2::geom_line(colour = PAL[["main"]], linewidth = 0.7) +
    ggplot2::annotate("text", x = DGA_G, y = Inf, label = "Dietary\nGuidelines",
                      hjust = -0.08, vjust = 1.15, size = pt_mm(6.5),
                      colour = PAL[["ref"]], lineheight = 0.9, family = FIG$FAMILY) +
    ggplot2::scale_x_continuous(
      name = "Nuts and seeds, g/day",
      limits = c(0, xmax * 1.02), expand = c(0, 0),
      sec.axis = ggplot2::sec_axis(~ . / OZ, name = "Ounce-equivalents/day",
                                   breaks = 0:6)) +
    ggplot2::labs(y = ylab, tag = tag) +
    theme_pub() +
    ggplot2::theme(axis.line.x.top = ggplot2::element_line(colour = "black", linewidth = 0.35),
                   axis.title.x.top = ggplot2::element_text(margin = ggplot2::margin(b = 2)))

  if (!is.null(rug_x) && length(rug_x)) {
    p <- p + ggplot2::geom_rug(data = data.frame(x = rug_x), ggplot2::aes(x = x),
                               inherit.aes = FALSE, sides = "b", alpha = 0.15,
                               length = mm(1.4), colour = PAL[["main"]], linewidth = 0.2)
  }
  if (isTRUE(expo)) {
    if (is.null(ybreaks)) {
      cand <- c(0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5)
      rr <- range(c(cur$lo, cur$hi, 1))
      ybreaks <- cand[cand >= rr[1] & cand <= rr[2]]
    }
    p <- p + ggplot2::scale_y_log10(breaks = ybreaks,
                                    labels = function(b) format(b, drop0trailing = TRUE))
  } else {
    p <- p + ggplot2::scale_y_continuous(labels = axis_num)
  }
  p
}

rug_of <- function(flag) {
  if (is.null(d) || !flag %in% names(d)) return(NULL)
  x <- d$NUTS_OZEQ[which(d[[flag]] & !is.na(d$NUTS_OZEQ) & d$NUTS_OZEQ > 0)] * OZ
  x[x <= max(SPL$curves$x_g, na.rm = TRUE)]
}

if (is.null(SPL) || !nrow(SPL$curves)) {
  skip("Figures 2, S6, S8", "spline_curves.rds not found; run 04_splines_interactions.R")
} else {
  curves <- SPL$curves
  kn <- paste(sprintf("%.1f", SPL$knots * OZ), collapse = ", ")

  dep_c <- dplyr::filter(curves, Outcome == "PHQ-9 >= 10")
  cog_c <- dplyr::filter(curves, Outcome == "Global cognition z-score")

  if (nrow(dep_c) && nrow(cog_c)) {
    pA <- dose_panel(dep_c, TRUE,
                     ylab = tx("Odds ratio for PHQ-9 >= 10\n(vs non-consumers)"),
                     rug_x = rug_of("CC_dep_m3"), tag = TAGS[1])
    pB <- dose_panel(cog_c, FALSE,
                     ylab = "Difference in global cognition z-score\n(SD units, vs non-consumers)",
                     rug_x = rug_of("CC_cog_m3"), tag = TAGS[2])
    save_fig(patchwork::wrap_plots(list(pA, pB), nrow = 1),
             "Figure2_dose_response", FIG$W2, 82)

    leg_add("2", tx(paste0("Dose-response between nuts and seeds intake and (A) ",
                           "depressive symptoms and (B) global cognitive function, ",
                           "US adults aged 60 years and older, NHANES 2011-2014.")),
      tx(paste0("(A) Odds of clinically relevant depressive symptoms (PHQ-9 >= 10), ",
                "logarithmic axis, and (B) difference in the global cognitive composite ",
                "z-score, each relative to non-consumers of nuts and seeds. Curves are ",
                "from two-part models comprising a binary any-consumption term and a ",
                "three-knot restricted cubic spline fitted among consumers, with knots ",
                "(dotted vertical lines) at the 10th, 50th and 90th weighted percentiles ",
                "of intake among consumers (", kn, " g/day). Non-consumers are the ",
                "reference and are modelled as a separate state rather than as the low ",
                "end of a gradient, so each curve begins at the first knot. Shaded bands ",
                "are 95% confidence intervals; the horizontal dashed line marks no ",
                "difference; the orange dashed line marks the Dietary Guidelines ",
                "equivalent of 5 oz-eq per week (", sprintf("%.1f", DGA_G), " g/day). ",
                "Ticks along the lower axis mark the intake of each consumer in the ",
                "analytic sample (unweighted). Curves are drawn to the weighted 95th ",
                "percentile of intake among consumers.")),
      LEG_MODEL3, LEG_Z, LEG_EXPOSURE, LEG_DESIGN)
  } else {
    skip("Figure 2", "spline curves for one of the two primary outcomes are missing")
  }

  dep_c2 <- dplyr::filter(curves, Outcome == "PHQ-9 score")
  if (nrow(dep_c2)) {
    save_fig(dose_panel(dep_c2, FALSE,
                        ylab = "Difference in PHQ-9 score\n(points, vs non-consumers)",
                        rug_x = rug_of("CC_dep_m3")),
             "FigureS6_dose_response_phq_score", FIG$W1, 72)
    leg_add("S6", tx("Dose-response between nuts and seeds intake and the continuous PHQ-9 score, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("Difference in PHQ-9 total score (0-27 points) relative to non-consumers, ",
                "from the same two-part spline model as Figure 2 (knots at ", kn,
                " g/day, dotted lines). Shaded band, 95% confidence interval; horizontal ",
                "dashed line, no difference; orange dashed line, the Dietary Guidelines ",
                "equivalent of 5 oz-eq per week; ticks along the lower axis, consumers in ",
                "the analytic sample (unweighted). This is a secondary outcome.")),
      LEG_MODEL3, LEG_EXPOSURE, LEG_DESIGN)
  }

  dsst_c <- dplyr::filter(curves, Outcome == "Digit Symbol z-score")
  if (nrow(dsst_c)) {
    save_fig(dose_panel(dsst_c, FALSE,
                        ylab = "Difference in Digit Symbol z-score\n(SD units, vs non-consumers)",
                        rug_x = rug_of("CC_cog_m3")),
             "FigureS8_dose_response_digit_symbol", FIG$W1, 72)
    leg_add("S8", tx("Dose-response between nuts and seeds intake and Digit Symbol Substitution Test performance, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("Difference in the Digit Symbol Substitution Test z-score relative to ",
                "non-consumers, from the same two-part spline model as Figure 2 (knots at ",
                kn, " g/day, dotted lines). Shaded band, 95% confidence interval; ",
                "horizontal dashed line, no difference; orange dashed line, the Dietary ",
                "Guidelines equivalent of 5 oz-eq per week; ticks along the lower axis, ",
                "consumers in the analytic sample (unweighted). The test is one of the ",
                "four components of the global composite in Figure 2 and is a ",
                "pre-specified secondary outcome.")),
      LEG_MODEL3, LEG_Z, LEG_EXPOSURE, LEG_DESIGN)
  }
}

## =============================================================================
## Figures 3 and 4. Categorical forest plots
## =============================================================================
if (is.null(RES)) {
  skip("Figures 3-4", "models_primary.rds not found; run 03_primary_models.R")
} else {
  cat_rows <- dplyr::filter(RES, Model == "M3", Spec == "categorical")
  lev_order <- if (!is.null(d) && is.factor(d$NUTS_CAT)) levels(d$NUTS_CAT) else
                 unique(cat_rows$Level)

  ## ---- Figure 3 -------------------------------------------------------------
  f3 <- list(
    list(out = "PHQ-9 >= 10 (OR)", header = tx("PHQ-9 >= 10 (primary outcome)")),
    list(out = "PHQ-9 >= 5 (OR)",  header = tx("PHQ-9 >= 5 (secondary outcome)")))
  f3 <- f3[vapply(f3, function(s) any(cat_rows$Outcome == s$out), logical(1))]

  if (length(f3)) {
    L <- list(); P <- list(); TXT <- character(0)
    for (s in f3) {
      b <- cat_block(dplyr::filter(cat_rows, Outcome == s$out), s$header, TRUE, 2,
                     L, P, TXT, lev_order)
      L <- b$labels; P <- b$pts; TXT <- b$text
    }
    fp <- forest_plot(
      labels = do.call(rbind, L), label_mm = 38,
      panels = list(list(pts = do.call(rbind, P), expo = TRUE,
                         xlab = "Odds ratio (95% CI)",
                         cols = list(list(text = TXT, header = "OR (95% CI)", mm = 30)))))
    save_fig(fp$plot, "Figure3_forest_depression", FIG$W15, fp$h)

    leg_add("3", tx("Depressive symptoms by category of nuts and seeds intake, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("Adjusted odds ratios (OR) with 95% confidence intervals (CI) from ",
                "design-based logistic regression, relative to non-consumers, on a ",
                "logarithmic axis. Intake categories are 2-day mean ounce-equivalents per ",
                "day: > 0 to < 0.5 oz-eq/d is < 7.1 g/day, 0.5 to < 1.0 oz-eq/d is 7.1 to ",
                "< 14.2 g/day, and >= 1.0 oz-eq/d is >= 14.2 g/day. The reference category ",
                "is drawn as an open circle with no interval. The dashed vertical line ",
                "marks an odds ratio of 1. PHQ-9 >= 10 is the pre-specified primary ",
                "depression outcome; PHQ-9 >= 5 is secondary.")),
      LEG_MODEL3, LEG_EXPOSURE, LEG_DESIGN)
  }

  ## ---- Figure 4 -------------------------------------------------------------
  f4 <- list(
    list(out = "Global cognition z-score (SD)",  header = "Global cognition (primary)"),
    list(out = "CERAD immediate recall z (SD)",  header = "CERAD immediate recall"),
    list(out = "CERAD delayed recall z (SD)",    header = "CERAD delayed recall"),
    list(out = "Animal Fluency z (SD)",          header = "Animal Fluency"),
    list(out = "Digit Symbol z (SD)",            header = "Digit Symbol Substitution"))
  f4 <- f4[vapply(f4, function(s) any(cat_rows$Outcome == s$out), logical(1))]

  if (length(f4)) {
    L <- list(); P <- list(); TXT <- character(0)
    for (s in f4) {
      b <- cat_block(dplyr::filter(cat_rows, Outcome == s$out), s$header, FALSE, 2,
                     L, P, TXT, lev_order)
      L <- b$labels; P <- b$pts; TXT <- b$text
    }
    fp <- forest_plot(
      labels = do.call(rbind, L), label_mm = 38,
      panels = list(list(pts = do.call(rbind, P), expo = FALSE,
                         xlab = "Difference in z-score, SD units (95% CI)",
                         breaks = seq(-0.4, 0.8, 0.2),
                         cols = list(list(text = TXT, header = "Difference (95% CI)", mm = 30)))))
    save_fig(fp$plot, "Figure4_forest_cognition", FIG$W15, fp$h)

    leg_add("4", tx("Cognitive test performance by category of nuts and seeds intake, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("Adjusted mean differences in design-weighted z-scores relative to ",
                "non-consumers, with 95% confidence intervals (CI), from design-based ",
                "linear regression. Intake categories are 2-day mean ounce-equivalents ",
                "per day: > 0 to < 0.5 oz-eq/d is < 7.1 g/day, 0.5 to < 1.0 oz-eq/d is ",
                "7.1 to < 14.2 g/day, and >= 1.0 oz-eq/d is >= 14.2 g/day. The reference ",
                "category is drawn as an open circle with no interval; the dashed ",
                "vertical line marks no difference. All blocks share one horizontal ",
                "scale so that differences can be compared across tests.")),
      paste0("The global composite, the mean of the four standardised test scores ",
             "re-standardised, is the pre-specified primary cognitive outcome and is ",
             "reported without adjustment for multiplicity. The four individual ",
             "tests (CERAD Word Learning immediate and delayed recall, Animal ",
             "Fluency, Digit Symbol Substitution Test) are secondary outcomes, ",
             "controlled within family by the Benjamini-Hochberg false discovery rate ",
             "(", tab_num("Table3_cognition_models"), "). They are not independent of ",
             "the composite, which is derived from them."),
      LEG_MODEL3, LEG_Z, LEG_EXPOSURE, LEG_DESIGN)
  }
}

## =============================================================================
## Figure 5. Effect modification (A depression, B cognition)
## =============================================================================
## One label column serves both outcomes, so the eye reads straight across
## from a stratum to its two estimates. The interaction p-value sits on the
## header line of its block, where it cannot collide with an interval.
if (is.null(EFFMOD) || !nrow(EFFMOD)) {
  skip("Figure 5", "effect_modification.rds not found; run 04_splines_interactions.R")
} else {
  MOD_LAB <- c(SEX = "Sex", AGE_CAT = "Age group", RACE = "Race and Hispanic origin",
               EDUC = "Education", OBESE = "Obesity", DIABETES = "Diabetes",
               DEP_MAJOR_F = tx("PHQ-9 >= 10"))
  LVL_LAB <- c("Non-Hispanic White" = "NH White", "Non-Hispanic Black" = "NH Black",
               "Non-Hispanic Asian or other" = "NH Asian or other",
               "60-69" = "60\u201369 y", "70+" = "\u2265 70 y",
               "<High school" = "< High school",
               "College graduate+" = "College graduate or more")
  lvl_lab <- function(x) ifelse(x %in% names(LVL_LAB), LVL_LAB[x], x)

  em_dep <- dplyr::filter(EFFMOD, grepl("PHQ", Outcome))
  em_cog <- dplyr::filter(EFFMOD, grepl("cognition", Outcome))

  ## the union of strata, in the pre-specified order
  mods <- intersect(names(MOD_LAB), unique(EFFMOD$Modifier))
  rows <- list()
  for (m in mods) {
    rows[[length(rows) + 1]] <- data.frame(Modifier = m, Level = NA, kind = "header",
                                           label = MOD_LAB[[m]])
    lv <- unique(EFFMOD$Level[EFFMOD$Modifier == m])
    for (l in lv) rows[[length(rows) + 1]] <-
      data.frame(Modifier = m, Level = l, kind = "item", label = lvl_lab(l))
  }
  rows <- do.call(rbind, rows)
  labels <- rows[, c("label", "kind")]

  em_panel <- function(em, expo, digits, xlab, tag) {
    if (!nrow(em)) return(NULL)
    pcol <- if ("p_interaction_FDR" %in% names(em)) "p_interaction_FDR" else "p_interaction"
    pts <- list(); txt <- character(nrow(rows))
    for (i in seq_len(nrow(rows))) {
      if (rows$kind[i] == "header") {
        pv <- em[[pcol]][em$Modifier == rows$Modifier[i]]
        pv <- pv[!is.na(pv) & nzchar(pv)][1]
        txt[i] <- if (is.na(pv)) "" else
          paste0("P-interaction ", if (grepl("^<", pv)) pv else paste0("= ", pv))
      } else {
        r <- em[em$Modifier == rows$Modifier[i] & em$Level == rows$Level[i], ][1, ]
        if (!is.na(r$raw_est) && !is.na(r$raw_lo)) {
          pts[[length(pts) + 1]] <- data.frame(id = i, est = r$raw_est, lo = r$raw_lo,
                                               hi = r$raw_hi, ref = FALSE)
          txt[i] <- fest(r$raw_est, r$raw_lo, r$raw_hi, digits)
        } else if (!is.na(r$n)) {
          txt[i] <- "not estimable"
        }
      }
    }
    list(pts = do.call(rbind, pts), expo = expo, xlab = xlab, tag = tag,
         cols = list(list(text = txt, header = if (expo) "OR (95% CI)" else "Difference (95% CI)",
                          mm = 30)))
  }

  panels <- list(em_panel(em_dep, TRUE, 2, "Odds ratio per 0.5 oz-eq/day", TAGS[1]),
                 em_panel(em_cog, FALSE, 3, "Difference, SD per 0.5 oz-eq/day", TAGS[2]))
  panels <- panels[!vapply(panels, is.null, logical(1))]
  if (length(panels)) {
    fp <- forest_plot(labels, panels, label_mm = 40)
    save_fig(fp$plot, "Figure5_effect_modification", FIG$W2, fp$h)

    ## the letters go in the legend text rather than on separate figures
    leg_add("5", tx("Association of nuts and seeds intake with (A) depressive symptoms and (B) global cognition within pre-specified subgroups, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("Estimates are per 0.5 oz-eq/day (7.1 g/day) of nuts and seeds within ",
                "each stratum, from Model 3 refitted in the stratum: (A) odds ratios ",
                "(OR) for PHQ-9 >= 10 on a logarithmic axis, and (B) differences in the ",
                "global cognitive composite z-score, each with 95% confidence intervals ",
                "(CI). The dashed vertical line marks no association. P-interaction is ",
                "the design-based Wald test of the product term in the full-sample ",
                "model, adjusted for the false discovery rate across the modifiers ",
                "tested; the unadjusted values and stratum sizes are in ",
                tab_num("Table5_effect_modification"), ". Strata with fewer than 30 ",
                "participants are not shown. NH, non-Hispanic. ",
                "These tests are exploratory; subgroup differences should not be read ",
                "as established without replication.")),
      LEG_MODEL3, LEG_Z, LEG_EXPOSURE, LEG_DESIGN)
  }
}

## =============================================================================
## Figure S1. Exposure distribution (A zero mass, B intake among consumers)
## =============================================================================
if (is.null(d)) {
  skip("Figure S1", "analytic.rds not found; run 01_build_data.R")
} else {
  ix <- which(d$IN_DEP & !is.na(d$NUTS_OZEQ) & !is.na(d$WT_2DAY) & d$WT_2DAY > 0)
  if (!length(ix)) {
    skip("Figure S1", "no weighted observations in the depression sample")
  } else {
    w  <- d$WT_2DAY[ix]; x <- d$NUTS_OZEQ[ix]
    p0 <- sum(w[x <= 0]) / sum(w)

    a_df <- data.frame(grp = factor(c("Non-consumers", "Consumers"),
                                    levels = c("Non-consumers", "Consumers")),
                       pct = c(p0, 1 - p0) * 100)
    pA <- ggplot2::ggplot(a_df, ggplot2::aes(x = grp, y = pct, fill = grp)) +
      ggplot2::geom_col(width = 0.62) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", pct)), vjust = -0.45,
                         size = pt_mm(FIG$SMALL), family = FIG$FAMILY) +
      ggplot2::scale_fill_manual(values = c(PAL[["second"]], PAL[["main"]]), guide = "none") +
      ggplot2::scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
      ggplot2::labs(x = NULL, y = "Weighted % of the population", tag = TAGS[1]) +
      theme_pub()

    cons <- which(x > 0)
    q95  <- wtd_quantile(x[cons], w[cons], 0.95)
    b_df <- data.frame(x_g = x[cons] * OZ, w = w[cons])
    b_df <- b_df[b_df$x_g <= q95 * OZ * 1.02, ]
    cut_df <- data.frame(
      x   = c(PARAMS$NUT_CUTS[-1], PARAMS$DGA_OZEQ_PER_DAY) * OZ,
      typ = c(rep("Analysis cut-points (0.5, 1.0 oz-eq/d)", length(PARAMS$NUT_CUTS) - 1),
              "Dietary Guidelines (5 oz-eq/wk)"))
    pB <- ggplot2::ggplot(b_df, ggplot2::aes(x = x_g, weight = w)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
                              binwidth = 2, boundary = 0, fill = PAL[["light"]],
                              colour = "white", linewidth = 0.2) +
      ggplot2::geom_vline(data = cut_df,
                          ggplot2::aes(xintercept = x, colour = typ, linetype = typ),
                          linewidth = 0.45) +
      ggplot2::scale_colour_manual(values = stats::setNames(c(PAL[["main"]], PAL[["ref"]]),
                                                            unique(cut_df$typ))) +
      ggplot2::scale_linetype_manual(values = stats::setNames(c("dotted", "longdash"),
                                                              unique(cut_df$typ))) +
      ggplot2::scale_x_continuous(
        name = "Nuts and seeds, g/day", expand = c(0, 0),
        sec.axis = ggplot2::sec_axis(~ . / OZ, name = "Ounce-equivalents/day", breaks = 0:6)) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
      ggplot2::coord_cartesian(xlim = c(0, ceiling(q95 * OZ / 2) * 2 + 1)) +
      ggplot2::labs(y = "Weighted density", tag = TAGS[2]) +
      theme_pub() +
      ggplot2::theme(legend.position = "inside",
                     legend.position.inside = c(0.98, 0.95),
                     legend.justification.inside = c(1, 1),
                     legend.key.width = ggplot2::unit(7, "mm"),
                     legend.spacing.y = ggplot2::unit(0.5, "mm"),
                     axis.line.x.top = ggplot2::element_line(colour = "black", linewidth = 0.35))

    save_fig(patchwork::wrap_plots(list(pA, pB), nrow = 1, widths = c(1, 2.4)),
             "FigureS1_exposure_distribution", FIG$W2, 70)

    leg_add("S1", tx("Distribution of nuts and seeds intake, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("(A) Weighted proportion reporting any nuts or seeds on the two recall ",
                "days. (B) Weighted density of 2-day mean intake among consumers, ",
                "truncated at the weighted 95th percentile (",
                sprintf("%.1f", q95 * OZ), " g/day); dotted lines mark the analysis ",
                "cut-points of 0.5 and 1.0 oz-eq/day and the orange dashed line the ",
                "Dietary Guidelines equivalent of 5 oz-eq per week. ",
                sprintf("%.0f%%", p0 * 100), " of the weighted population reported no ",
                "nuts or seeds on either day. That zero mass is why non-consumers are ",
                "modelled as a separate state rather than the low end of a continuous ",
                "gradient, and why the dose-response model is two-part.")),
      LEG_EXPOSURE, LEG_DESIGN)
  }
}

## =============================================================================
## Figure S2. Sensitivity analyses (A depression, B cognition)
## =============================================================================
## The main analysis is drawn as a shaded band so the reader compares each
## scenario against it rather than against the null alone.
if (is.null(SENS) || !nrow(SENS)) {
  skip("Figure S2", "sensitivity_numeric.rds not found; run 05_sensitivity.R")
} else {
  LAB_DEP <- "PHQ-9 >= 10 (OR per 0.5 oz-eq/d)"
  LAB_COG <- "Global cognition z (SD per 0.5 oz-eq/d)"
  scen_lab <- function(x) {
    lam <- regmatches(x, regexpr("lambda = [0-9.]+", x))
    has <- grepl("lambda = [0-9.]+", x)
    if (any(has)) {
      x[has] <- paste0("Regression calibration (\u03bb = ",
                       sprintf("%.2f", as.numeric(sub("lambda = ", "", lam))), ")")
    }
    x <- sub(" (WTDRD1/2)", "", x, fixed = TRUE)
    x <- sub("Main analysis (Model 3, 2-day mean)", "Main analysis (Model 3)", x, fixed = TRUE)
    x
  }
  sens_forest <- function(df, expo, digits, xlab, tag) {
    df <- df[!is.na(df$raw_est), ]
    if (!nrow(df)) return(NULL)
    labels <- data.frame(label = scen_lab(df$Scenario), kind = "item")
    pts <- data.frame(id = seq_len(nrow(df)), est = df$raw_est, lo = df$raw_lo,
                      hi = df$raw_hi, ref = FALSE)
    main <- df[grepl("^Main analysis", df$Scenario), ][1, ]
    forest_plot(labels, label_mm = 62, tag = tag,
                panels = list(list(
                  pts = pts, expo = expo, xlab = xlab,
                  band = if (!is.na(main$raw_lo)) c(main$raw_lo, main$raw_hi) else NULL,
                  cols = list(list(text = fest(df$raw_est, df$raw_lo, df$raw_hi, digits),
                                   header = if (expo) "OR (95% CI)" else "Difference (95% CI)",
                                   mm = 32),
                              list(text = ifelse(is.na(df$n), "", big(df$n)),
                                   header = "n", mm = 12)))))
  }
  fA <- sens_forest(dplyr::filter(SENS, Outcome == LAB_DEP), TRUE, 2,
                    "Odds ratio per 0.5 oz-eq/day (95% CI)", TAGS[1])
  fB <- sens_forest(dplyr::filter(SENS, Outcome == LAB_COG), FALSE, 3,
                    "Difference in SD units per 0.5 oz-eq/day (95% CI)", TAGS[2])
  fs <- list(fA, fB); fs <- fs[!vapply(fs, is.null, logical(1))]
  if (length(fs)) {
    hs <- vapply(fs, function(f) f$h, numeric(1))
    save_fig(patchwork::wrap_plots(lapply(fs, function(f) f$plot), ncol = 1, heights = hs),
             "FigureS2_sensitivity", FIG$W2, sum(hs))
    leg_add("S2", tx("Sensitivity analyses for the association of nuts and seeds intake with (A) depressive symptoms and (B) global cognition, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("Estimates are per 0.5 oz-eq/day (7.1 g/day) of nuts and seeds: (A) ",
                "odds ratios (OR) for PHQ-9 >= 10 on a logarithmic axis and (B) ",
                "differences in the global cognitive composite z-score, with 95% ",
                "confidence intervals (CI). The shaded band is the 95% CI of the main ",
                "analysis (Model 3). Each scenario is a complete refit, not a ",
                "reweighting of the main estimate, so n changes between rows. The ",
                "regression calibration row is an approximation that scales the ",
                "estimate by the within-person reliability of the 2-day mean (lambda); ",
                "the NCI two-part usual-intake method remains the reference standard ",
                "and was not applied.",
                if (any(grepl("dentition", SENS$Scenario)))
                  paste0(" The functional-dentition row adds 20 or more natural teeth ",
                         "(NHANES oral health examination) to Model 3 and is restricted ",
                         "to participants with a complete examination; Model 3 in the ",
                         "same participants is given in the footnote to ",
                         tab_num("Table6_sensitivity_analyses"), ".")
                else "")),
      LEG_MODEL3, LEG_EXPOSURE, LEG_DESIGN)
  }
}

## =============================================================================
## Figure S3. Adjustment ladder, Models 1-4 (A depression, B cognition)
## =============================================================================
if (is.null(RES)) {
  skip("Figure S3", "models_primary.rds not found")
} else {
  MODEL_LAB <- c(M1 = "Model 1: age, sex, race, cycle",
                 M2 = "Model 2: + socioeconomic",
                 M3 = "Model 3: + lifestyle, comorbidity (primary)",
                 M4 = "Model 4: + diet pattern, PHQ-9 or antidepressant")
  lad <- dplyr::filter(RES, Spec == "continuous",
                       Outcome %in% c("PHQ-9 >= 10 (OR)", "Global cognition z-score (SD)"),
                       !is.na(raw_lo), Model %in% names(MODEL_LAB))
  if (nrow(lad)) {
    labels <- data.frame(label = unname(MODEL_LAB), kind = "item")
    lad_panel <- function(out, expo, digits, xlab, tag) {
      df <- lad[lad$Outcome == out, ]
      if (!nrow(df)) return(NULL)
      id <- match(df$Model, names(MODEL_LAB))
      txt <- character(nrow(labels)); txt[id] <- fest(df$raw_est, df$raw_lo, df$raw_hi, digits)
      list(pts = data.frame(id = id, est = df$raw_est, lo = df$raw_lo, hi = df$raw_hi, ref = FALSE),
           expo = expo, xlab = xlab, tag = tag,
           cols = list(list(text = txt, header = if (expo) "OR (95% CI)" else "Difference (95% CI)",
                            mm = 30)))
    }
    panels <- list(lad_panel("PHQ-9 >= 10 (OR)", TRUE, 2, "OR per 0.5 oz-eq/day", TAGS[1]),
                   lad_panel("Global cognition z-score (SD)", FALSE, 3,
                             "Difference, SD per 0.5 oz-eq/day", TAGS[2]))
    panels <- panels[!vapply(panels, is.null, logical(1))]
    fp <- forest_plot(labels, panels, label_mm = 60)
    save_fig(fp$plot, "FigureS3_adjustment_ladder", FIG$W2, fp$h)

    leg_add("S3", tx("Association of nuts and seeds intake with (A) depressive symptoms and (B) global cognition across nested adjustment sets, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("Estimates are per 0.5 oz-eq/day (7.1 g/day): (A) odds ratios (OR) ",
                "for PHQ-9 >= 10 on a logarithmic axis and (B) differences in the ",
                "global cognitive composite z-score, with 95% confidence intervals ",
                "(CI). Model 1 adjusts for age, sex, race and Hispanic origin and ",
                "survey cycle (plus language of testing for cognition); Model 2 adds ",
                "education, family income-to-poverty ratio, marital status and living ",
                "alone; Model 3, the primary model, adds total energy, body mass index, ",
                "smoking, alcohol, physical activity, diabetes, hypertension, ",
                "cardiovascular disease, stroke and cancer; Model 4 adds FPED ",
                "diet-pattern terms (fruit, vegetables, whole grains, added sugars) ",
                "and antidepressant use (depression) or the PHQ-9 score (cognition). ",
                "Antidepressant use is downstream of depression and PHQ-9 may lie on ",
                "the pathway to cognition, so Model 4 is shown for comparison only.")),
      LEG_EXPOSURE, LEG_DESIGN)
  }
}

## =============================================================================
## Figure S4. Outcome distributions by intake category
## =============================================================================
## Design-weighted quantiles drawn as box summaries. Boxes are computed from
## weighted quantiles rather than passed to stat_boxplot, which would ignore
## the survey weights and give the wrong picture.
if (is.null(d)) {
  skip("Figure S4", "analytic.rds not found")
} else {
  wbox <- function(var, sample_flag, lab) {
    ix <- which(d[[sample_flag]] & !is.na(d[[var]]) & !is.na(d$NUTS_CAT) &
                !is.na(d$WT_2DAY) & d$WT_2DAY > 0)
    if (!length(ix)) return(NULL)
    do.call(rbind, lapply(levels(d$NUTS_CAT), function(l) {
      jx <- ix[which(d$NUTS_CAT[ix] == l)]
      if (length(jx) < 30) return(NULL)
      q <- vapply(c(0.10, 0.25, 0.50, 0.75, 0.90),
                  function(p) wtd_quantile(d[[var]][jx], d$WT_2DAY[jx], p), numeric(1))
      data.frame(Outcome = lab, Level = l, n = length(jx),
                 p10 = q[1], p25 = q[2], p50 = q[3], p75 = q[4], p90 = q[5])
    }))
  }
  box_specs <- list(
    list("Z_GLOBAL",    "IN_COG", "Global cognition z-score"),
    list("Z_CERAD_IMM", "IN_COG", "CERAD immediate recall z-score"),
    list("Z_CERAD_DEL", "IN_COG", "CERAD delayed recall z-score"),
    list("Z_AFT",       "IN_COG", "Animal Fluency z-score"),
    list("Z_DSST",      "IN_COG", "Digit Symbol z-score"),
    list("PHQ9",        "IN_DEP", "PHQ-9 score"))
  bx <- do.call(rbind, lapply(box_specs, function(s)
    if (s[[1]] %in% names(d)) wbox(s[[1]], s[[2]], s[[3]]) else NULL))

  if (!is.null(bx) && nrow(bx)) {
    bx$Outcome <- factor(bx$Outcome, levels = vapply(box_specs, `[[`, character(1), 3))
    bx$Level   <- factor(bx$Level, levels = levels(d$NUTS_CAT))
    p <- ggplot2::ggplot(bx, ggplot2::aes(x = Level, fill = Level)) +
      ggplot2::geom_linerange(ggplot2::aes(ymin = p10, ymax = p90),
                              colour = "grey35", linewidth = 0.35) +
      ggplot2::geom_crossbar(ggplot2::aes(y = p50, ymin = p25, ymax = p75),
                             width = 0.6, linewidth = 0.3, colour = "grey20") +
      ggplot2::geom_text(ggplot2::aes(y = p90, label = paste0("n = ", big(n))),
                         vjust = -0.7, size = pt_mm(6), colour = "grey30", family = FIG$FAMILY) +
      ggplot2::scale_fill_manual(values = PAL_CAT, guide = "none") +
      ggplot2::scale_x_discrete(labels = cat_axis) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.16)),
                                  labels = axis_num) +
      ggplot2::facet_wrap(~ Outcome, scales = "free_y", ncol = 3) +
      ggplot2::labs(x = "Nuts and seeds, oz-eq/day", y = NULL) +
      theme_pub() +
      ggplot2::theme(panel.spacing.x = ggplot2::unit(4, "mm"),
                     panel.spacing.y = ggplot2::unit(3, "mm"))
    save_fig(p, "FigureS4_outcomes_by_category", FIG$W2, 105)

    leg_add("S4", tx("Unadjusted distributions of the outcomes by category of nuts and seeds intake, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("Design-weighted median (bar), interquartile range (box) and 10th to ",
                "90th percentiles (whiskers), with the unweighted number of ",
                "participants above each box. Intake categories are 2-day mean ",
                "ounce-equivalents per day (None, non-consumers; > 0 to < 0.5; 0.5 to ",
                "< 1.0; >= 1.0 oz-eq/d, where 1 oz-eq is 14.2 g). These are crude ",
                "distributions with no covariate adjustment: older adults who eat nuts ",
                "differ from those who do not on education, income, smoking and ",
                "comorbidity, and the figure reflects all of that. Categories with ",
                "fewer than 30 participants are not drawn.")),
      LEG_Z, LEG_EXPOSURE, LEG_DESIGN)
  }
}

## =============================================================================
## Figure S5. Missing covariate data
## =============================================================================
if (is.null(read_res("TableS2_missingness"))) {
  skip("Figure S5", "TableS2_missingness not found; run 01_build_data.R")
} else {
  ms <- read_res("TableS2_missingness")
  need <- c("Variable", "pct_missing_dep", "pct_missing_cog")
  if (!all(need %in% names(ms))) {
    skip("Figure S5", paste0("expected columns not found: ",
                             paste(setdiff(need, names(ms)), collapse = ", ")))
  } else {
    VAR_LAB <- c(
      PIR = "Family income-to-poverty ratio", BMI = "Body mass index",
      EDUC = "Education", MARITAL = "Marital status", LIVE_ALONE = "Living alone",
      SMOKE = "Smoking", ALCOHOL = "Alcohol use", PA_CAT = "Physical activity",
      KCAL = "Total energy intake", DIABETES = "Diabetes", HTN = "Hypertension",
      CVD = "Cardiovascular disease", STROKE = "Stroke", CANCER = "Cancer",
      AGE = "Age", SEX = "Sex", RACE = "Race and Hispanic origin", CYCLE = "Survey cycle",
      CFALANG_F = "Language of cognitive testing",
      F_TOTAL = "Fruit (FPED)", V_TOTAL = "Vegetables (FPED)",
      G_WHOLE = "Whole grains (FPED)", ADD_SUGARS = "Added sugars (FPED)",
      ANTIDEP = "Antidepressant use", PHQ9 = "PHQ-9 score")
    ## each sample is judged against the covariates its own models use
    use_dep <- model_covars("m4", "dep"); use_cog <- model_covars("m4", "cog")
    long <- rbind(
      data.frame(Variable = ms$Variable, Sample = "Depression sample", Pct = ms$pct_missing_dep,
                 keep = ms$Variable %in% use_dep),
      data.frame(Variable = ms$Variable, Sample = "Cognition sample",  Pct = ms$pct_missing_cog,
                 keep = ms$Variable %in% use_cog))
    long <- long[long$keep & !is.na(long$Pct) & long$Pct > 0, ]
    complete <- setdiff(union(use_dep, use_cog), long$Variable)

    if (!nrow(long)) {
      skip("Figure S5", "no covariate has missing values")
    } else {
      long$Sample <- factor(long$Sample, levels = c("Depression sample", "Cognition sample"))
      ord <- names(sort(tapply(long$Pct, long$Variable, max)))
      lab_of <- function(v) ifelse(v %in% names(VAR_LAB), VAR_LAB[v], v)
      long$Label <- factor(lab_of(long$Variable), levels = lab_of(ord))
      p <- ggplot2::ggplot(long, ggplot2::aes(x = Pct, y = Label, fill = Sample)) +
        ggplot2::geom_col(width = 0.72,
                          position = ggplot2::position_dodge2(width = 0.75, reverse = TRUE,
                                                              preserve = "single")) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", Pct)),
                           position = ggplot2::position_dodge2(width = 0.75, reverse = TRUE,
                                                               preserve = "single"),
                           hjust = -0.2, size = pt_mm(6), family = FIG$FAMILY, colour = "grey25") +
        ggplot2::scale_fill_manual(values = c(PAL[["main"]], PAL[["light"]]),
                                   breaks = levels(long$Sample)) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.12))) +
        ggplot2::labs(x = "Missing, % of eligible participants", y = NULL) +
        theme_pub() +
        ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                       axis.ticks.y = ggplot2::element_blank(),
                       axis.text.y = ggplot2::element_text(size = FIG$BASE),
                       legend.position = "inside",
                       legend.position.inside = c(0.98, 0.04),
                       legend.justification.inside = c(1, 0),
                       legend.direction = "vertical")
      h <- 5.2 * dplyr::n_distinct(long$Variable) + 22
      save_fig(p, "FigureS5_missingness", FIG$W1, h)

      leg_add("S5", tx("Missing covariate data before complete-case analysis and multiple imputation, US adults aged 60 years and older, NHANES 2011-2014."),
        paste0("Percentage of eligible participants with a missing value for each ",
               "Model 3 or Model 4 covariate, in the depression-eligible sample ",
               "(complete PHQ-9, dark bars) and the cognition-eligible sample ",
               "(complete cognitive battery, light bars). Covariates with no missing ",
               "values in either sample are not drawn (",
               paste(ifelse(complete %in% names(VAR_LAB), VAR_LAB[complete], complete),
                     collapse = ", "), "). The exposure and the outcomes define ",
               "eligibility and are complete by construction. Primary analyses are ",
               "complete-case; multiple imputation of covariates (m = ", PARAMS$MI_M,
               ") is reported as a sensitivity analysis (Figure S2)."))
    }
  }
}

## =============================================================================
## Figure S7. Nutrient signature of nut consumption
## =============================================================================
## Percentage difference in energy-adjusted intake between the highest and
## lowest exposure categories. Energy-adjusted because the absolute version
## mostly reproduces the fact that people who eat more food eat more of
## everything; the interesting question is what the diet is made of.
NUT_TAB <- read_res("Table1c_nutrient_intakes")
if (is.null(NUT_TAB) || !nrow(NUT_TAB)) {
  skip("Figure S7", "Table1c_nutrient_intakes not found; run 02_descriptives.R")
} else if (is.null(d) || !"NUTS_CAT" %in% names(d) || is.null(DERIV$nutrients)) {
  skip("Figure S7", "analytic.rds or the nutrient list not found")
} else {
  NUTR <- DERIV$nutrients
  lv   <- levels(d$NUTS_CAT)
  sig <- do.call(rbind, lapply(seq_len(nrow(NUTR)), function(i) {
    stem <- NUTR$stem[i]; v <- paste0("N_", stem)
    if (stem == "KCAL" || !v %in% names(d)) return(NULL)
    ix <- which(d$IN_DEP & !is.na(d[[v]]) & !is.na(d$N_KCAL) & d$N_KCAL > 0 &
                !is.na(d$NUTS_CAT) & !is.na(d$WT_2DAY) & d$WT_2DAY > 0)
    if (length(ix) < 100) return(NULL)
    dens <- d[[v]][ix] / d$N_KCAL[ix] * 1000
    w <- d$WT_2DAY[ix]; g <- d$NUTS_CAT[ix]
    lo <- wtd_mean(dens[g == lv[1]], w[g == lv[1]])
    hi <- wtd_mean(dens[g == lv[length(lv)]], w[g == lv[length(lv)]])
    if (is.na(lo) || is.na(hi) || lo <= 0) return(NULL)
    data.frame(Nutrient = NUTR$label[i], pct = 100 * (hi - lo) / lo)
  }))
  if (is.null(sig) || !nrow(sig)) {
    skip("Figure S7", "could not compute energy-adjusted nutrient differences")
  } else {
    sig$Nutrient <- gsub("alpha-", "\u03b1-", sig$Nutrient, ignore.case = TRUE)
    sig$Nutrient <- sub("^\u03b1-([a-z])", "\u03b1-\\U\\1", sig$Nutrient, perl = TRUE)
    sig <- sig[order(sig$pct), ]
    sig$Nutrient <- factor(sig$Nutrient, levels = sig$Nutrient)
    sig$dir <- ifelse(sig$pct >= 0, "Higher", "Lower")
    rng <- max(abs(sig$pct))
    p <- ggplot2::ggplot(sig, ggplot2::aes(x = pct, y = Nutrient, fill = dir)) +
      ggplot2::geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.35) +
      ggplot2::geom_col(width = 0.72) +
      ggplot2::geom_text(ggplot2::aes(label = neg(sprintf("%+.0f%%", pct)),
                                      hjust = ifelse(pct >= 0, -0.15, 1.15)),
                         size = pt_mm(6), colour = "grey25", family = FIG$FAMILY) +
      ggplot2::scale_fill_manual(values = c(Higher = PAL[["main"]], Lower = PAL[["ref"]]),
                                 guide = "none") +
      ggplot2::scale_x_continuous(limits = c(-rng * 1.25, rng * 1.25), labels = axis_num) +
      ggplot2::labs(x = tx("Difference in intake per 1,000 kcal (%)\n>= 1.0 oz-eq/d vs non-consumers"),
                    y = NULL) +
      theme_pub() +
      ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank(),
                     axis.text.y = ggplot2::element_text(size = FIG$BASE))
    save_fig(p, "FigureS7_nutrient_signature", FIG$W1, 4.3 * nrow(sig) + 20)

    leg_add("S7", tx("Nutrient signature of nuts and seeds consumption, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("Percentage difference in design-weighted mean nutrient intake per ",
                "1,000 kcal between participants consuming >= 1.0 oz-eq/day (>= 14.2 ",
                "g/day) of nuts and seeds and non-consumers, in the depression-eligible ",
                "sample. Green bars, higher in nut consumers; orange bars, lower. ",
                "These are crude weighted differences with no covariate adjustment, ",
                "shown to characterise the diet of nut consumers rather than to ",
                "estimate an effect. Because intakes are energy-adjusted, the ",
                "differences are in dietary composition, not in how much food is ",
                "eaten. Nut eaters differ from non-eaters on education, income and ",
                "smoking, and the figure reflects all of that.")),
      LEG_EXPOSURE, LEG_DESIGN)
  }
}

## =============================================================================
## Figure S9. Substitution, revised estimands (A depression, B cognition)
## =============================================================================
## Uses the revised analysis from 08_revision.R, in which cured meat is
## separated from the rest of meat, poultry and seafood (FPED's PF_MPS_TOTAL
## contains PF_CUREDMEAT) and the equal-amount and energy-matched estimands are
## both reported.
SUBST <- read_rds_safe("revision_substitution.rds")
if (is.null(SUBST) || !nrow(SUBST)) {
  skip("Figure S9", "revision_substitution.rds not found; run 08_revision.R")
} else {
  FOOD_LAB <- c(MPS_NONCURED = "Meat, poultry and seafood (non-cured)",
                CUREDMEAT    = "Cured meat")
  foods <- intersect(names(FOOD_LAB), unique(SUBST$Food))
  rows <- list()
  for (f in foods) {
    rows[[length(rows) + 1]] <- data.frame(Food = f, Kind = NA, kind = "header", label = FOOD_LAB[[f]])
    for (k in c("equal", "iso")) {
      r <- SUBST[SUBST$Food == f & SUBST$Kind_short == k, ][1, ]
      if (is.na(r$Food)) next
      amt <- sub("0+$", "", sprintf("%.2f", 0.5 * r$Ratio))
      lab <- if (k == "equal") "Equal amounts, 0.5 for 0.5 oz-eq/d" else
               paste0("Energy-matched, 0.5 for ", amt, " oz-eq/d")
      rows[[length(rows) + 1]] <- data.frame(Food = f, Kind = k, kind = "item", label = lab)
    }
  }
  rows <- do.call(rbind, rows)
  labels <- rows[, c("label", "kind")]
  sub_panel <- function(out, expo, digits, xlab, tag) {
    s <- SUBST[SUBST$Outcome == out, ]
    if (!nrow(s)) return(NULL)
    pts <- list(); txt <- character(nrow(rows))
    for (i in which(rows$kind == "item")) {
      r <- s[s$Food == rows$Food[i] & s$Kind_short == rows$Kind[i], ][1, ]
      if (is.na(r$raw_est)) next
      pts[[length(pts) + 1]] <- data.frame(id = i, est = r$raw_est, lo = r$raw_lo, hi = r$raw_hi, ref = FALSE)
      txt[i] <- fest(r$raw_est, r$raw_lo, r$raw_hi, digits)
    }
    list(pts = do.call(rbind, pts), expo = expo, xlab = xlab, tag = tag,
         cols = list(list(text = txt, header = if (expo) "OR (95% CI)" else "Difference (95% CI)", mm = 30)))
  }
  panels <- list(sub_panel("PHQ-9 >= 10 (OR)", TRUE, 2, "Odds ratio (95% CI)", TAGS[1]),
                 sub_panel("Global cognition z-score (SD)", FALSE, 3, "Difference, SD (95% CI)", TAGS[2]))
  panels <- panels[!vapply(panels, is.null, logical(1))]
  if (length(panels)) {
    fp <- forest_plot(labels, panels, label_mm = 54)
    save_fig(fp$plot, "FigureS9_substitution", FIG$W2, fp$h)

    kc <- PARAMS$KCAL_PER_OZEQ
    leg_add("S9", tx("Modelled substitution of nuts and seeds for other protein foods and (A) depressive symptoms and (B) global cognition, US adults aged 60 years and older, NHANES 2011-2014."),
      tx(paste0("(A) Odds ratios (OR) for PHQ-9 >= 10 on a logarithmic axis and (B) ",
                "differences in the global cognitive composite z-score, with 95% ",
                "confidence intervals (CI), for replacing the food named in the row ",
                "header with nuts and seeds. Each estimate comes from one model ",
                "containing nuts and seeds, the two comparison foods and total energy ",
                "intake simultaneously (Model 3 covariates); the substitution is a ",
                "contrast between food coefficients. Equal amounts: 0.5 oz-eq/day of ",
                "nuts and seeds for 0.5 oz-eq/day of the comparison food with total ",
                "energy held constant, which implies an unmodelled compensating change ",
                "elsewhere in the diet because a unit of nuts carries more energy than a ",
                "unit of meat. Energy-matched: 0.5 oz-eq/day of nuts and seeds for the ",
                "amount of the comparison food carrying the same energy, using ",
                kc[["NUTS"]], ", ", kc[["MPS_NONCURED"]], " and ", kc[["CUREDMEAT"]],
                " kcal per oz-eq for nuts and seeds, non-cured meat, poultry and ",
                "seafood, and cured meat (", tab_num("TableR5a_kcal_per_ozeq"), "). ",
                "Cured meat is the FPED ",
                "PF_CUREDMEAT component and is removed from PF_MPS_TOTAL for the other ",
                "comparison. The dashed vertical line marks no difference. These are ",
                "statistical substitutions within observational data: they describe how ",
                "the outcome differs between people whose diets differ in this way, not ",
                "what would happen if someone changed what they ate.")),
      LEG_MODEL3, LEG_EXPOSURE, LEG_DESIGN)
  }
}

## =============================================================================
## Figure R3. Where is the threshold? Profile deviance and bootstrap distribution
## =============================================================================
## For each model form, the deviance profile across candidate change-points and
## the distribution of the selected change-point across design-based bootstrap
## replicates. A located threshold gives a sharp minimum and a tight histogram;
## the absence of one gives a flat profile and a histogram spread across the
## searched range.
R3 <- read_rds_safe("revision_changepoint.rds")
if (is.null(R3) || !nrow(R3)) {
  skip("Figure R3", "revision_changepoint.rds not found; run 08_revision.R")
} else {
  cp_panels <- function(r, tags) {
    grid_g <- r$grid[[1]] * OZ
    ## 08 fits with the survey weights scaled to mean 1, so the deviance is
    ## already on the scale of an unweighted deviance: no rescaling here. A
    ## candidate whose fit did not converge (Inf) is left out of the line.
    dv <- r$dev[[1]]; dv[!is.finite(dv)] <- NA
    prof <- data.frame(x_g = grid_g, dev = dv - min(dv, na.rm = TRUE))
    reps <- data.frame(x_g = r$reps[[1]] * OZ)
    ci <- as.numeric(strsplit(r$boot_CI_g, ", ")[[1]])
    h  <- diff(grid_g)[1]
    brks <- c(grid_g - h / 2, max(grid_g) + h / 2)
    note <- paste0(if (r$Form == "step") "Step model" else "Hinge model",
                   "\n\u03c8 = ", sprintf("%.1f", r$psi_g), " g/day\n95% interval ",
                   sprintf("%.1f", ci[1]), "\u2013", sprintf("%.1f", ci[2]), " g/day")
    pA <- ggplot2::ggplot(prof, ggplot2::aes(x = x_g, y = dev)) +
      ggplot2::annotate("rect", xmin = ci[1], xmax = ci[2], ymin = -Inf, ymax = Inf,
                        fill = PAL[["band"]], alpha = 0.10) +
      ggplot2::geom_vline(xintercept = r$psi_g, colour = PAL[["ref"]],
                          linetype = "longdash", linewidth = 0.4) +
      ggplot2::geom_line(colour = PAL[["main"]], linewidth = 0.6, na.rm = TRUE) +
      ggplot2::geom_point(data = prof[!is.na(prof$dev), ], colour = PAL[["main"]], size = 0.7) +
      ggplot2::annotate("text", x = Inf, y = Inf, label = note, hjust = 1.05, vjust = 1.3,
                        size = pt_mm(FIG$SMALL), family = FIG$FAMILY, lineheight = 0.95) +
      ggplot2::scale_x_continuous(limits = range(brks), expand = c(0, 0)) +
      ## headroom for the three-line note, so it never sits on the profile
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.42))) +
      ggplot2::labs(x = "Candidate change-point, g/day",
                    y = "Deviance above minimum", tag = tags[1]) +
      theme_pub()
    pB <- ggplot2::ggplot(reps, ggplot2::aes(x = x_g)) +
      ggplot2::annotate("rect", xmin = ci[1], xmax = ci[2], ymin = -Inf, ymax = Inf,
                        fill = PAL[["band"]], alpha = 0.10) +
      ggplot2::geom_histogram(breaks = brks, fill = PAL[["light"]], colour = "white",
                              linewidth = 0.2) +
      ggplot2::geom_vline(xintercept = r$psi_g, colour = PAL[["ref"]],
                          linetype = "longdash", linewidth = 0.4) +
      ## oob_keep: stat_bin widens the outer bin edges by a tiny fuzz, so with
      ## the default (censor) the first or last bar falls outside the limits
      ## and is silently dropped, together with the replicates in it.
      ggplot2::scale_x_continuous(limits = range(brks), expand = c(0, 0),
                                  oob = scales::oob_keep) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08)),
                                  breaks = function(l) { b <- pretty(l); b[b == floor(b)] }) +
      ggplot2::labs(x = "Selected change-point in bootstrap replicate, g/day",
                    y = paste0("Replicates (of ", r$B, ")"), tag = tags[2]) +
      theme_pub()
    list(pA, pB)
  }

  for (out in unique(R3$Outcome)) {
    rr <- R3[R3$Outcome == out, ]
    rr <- rr[order(match(rr$Form, c("step", "hinge"))), ]
    plots <- list(); desc <- character(0)
    for (i in seq_len(nrow(rr))) {
      tg <- TAGS[(2 * i - 1):(2 * i)]
      plots <- c(plots, cp_panels(rr[i, ], tg))
      ci <- as.numeric(strsplit(rr$boot_CI_g[i], ", ")[[1]])
      desc <- c(desc, sprintf(paste0("(%s, %s) %s model: best fit at %.1f g/day, 95%% ",
                                     "bootstrap interval %.1f to %.1f g/day, %d%% of ",
                                     "replicates below 1 oz-eq/day and %d%% below 2 oz-eq/day."),
                              tg[1], tg[2], rr$Form[i], rr$psi_g[i], ci[1], ci[2],
                              as.integer(rr$pct_reps_below_1ozeq[i]),
                              as.integer(rr$pct_reps_below_2ozeq[i])))
    }
    stem <- if (grepl("cognition", out)) "cognition" else "depression"
    nrows <- nrow(rr)
    ## numbered as supplementary figures: S10 cognition, S11 depression
    save_fig(patchwork::wrap_plots(plots, ncol = 2),
             paste0(if (stem == "cognition") "FigureS10" else "FigureS11", "_changepoint_", stem),
             FIG$W2, 62 * nrows + 6)

    leg_add(paste0("R3_", stem),
      tx(paste0("Change-point search for the association of nuts and seeds intake with ",
                if (stem == "cognition") "global cognition" else "depressive symptoms (PHQ-9 >= 10)",
                " among consumers, US adults aged 60 years and older, NHANES 2011-2014.")),
      paste0("Left panels: profile of the weighted deviance, relative to its minimum, ",
             "across ", length(rr$grid[[1]]), " candidate change-points between the 5th ",
             "and 95th weighted percentiles of intake among consumers, with Model 3 ",
             "covariates (survey weights scaled to mean 1, so one unit is on the scale ",
             "of an unweighted deviance; a candidate whose fit did not converge is ",
             "omitted from the profile). Right panels: the change-point ",
             "selected in each of ", rr$B[1], " Rao-Wu subbootstrap replicates of the ",
             "whole search, one bar per candidate. The orange dashed line marks the ",
             "selected change-point (psi) and the shaded band its 95% percentile ",
             "bootstrap interval. The step model lets the outcome shift once at the ",
             "change-point; the hinge model lets the slope change there. ",
             paste(desc, collapse = " "), " A p-value at a selected change-point is ",
             "optimistic and is not reported here. Analysis specified after the primary results had been seen ",
             "and reported as post hoc."),
      LEG_EXPOSURE, LEG_DESIGN)
  }
}

## =============================================================================
## Legends
## =============================================================================
## The journal receives the legends as text in the manuscript, so they are
## written as a document rather than drawn into the images.
if (length(.LEG)) {
  dir.create(file.path(PROJ_DIR, "results", "manuscript"), showWarnings = FALSE,
             recursive = TRUE)
  ORDER <- c("2", "3", "4", "5", "S0", "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9",
             "R3_cognition", "R3_depression")
  NUMBER <- c("2" = "Figure 2", "3" = "Figure 3", "4" = "Figure 4", "5" = "Figure 5",
              S0 = "Figure S0", S1 = "Figure S1", S2 = "Figure S2", S3 = "Figure S3",
              S4 = "Figure S4", S5 = "Figure S5", S6 = "Figure S6", S7 = "Figure S7",
              S8 = "Figure S8", S9 = "Figure S9",
              R3_cognition = "Figure S10", R3_depression = "Figure S11")
  FILE <- c("2" = "Figure2_dose_response", "3" = "Figure3_forest_depression",
            "4" = "Figure4_forest_cognition", "5" = "Figure5_effect_modification",
            S0 = "FigureS0_participant_flow", S1 = "FigureS1_exposure_distribution",
            S2 = "FigureS2_sensitivity", S3 = "FigureS3_adjustment_ladder",
            S4 = "FigureS4_outcomes_by_category", S5 = "FigureS5_missingness",
            S6 = "FigureS6_dose_response_phq_score", S7 = "FigureS7_nutrient_signature",
            S8 = "FigureS8_dose_response_digit_symbol", S9 = "FigureS9_substitution",
            R3_cognition = "FigureS10_changepoint_cognition",
            R3_depression = "FigureS11_changepoint_depression")
  ids <- c(intersect(ORDER, names(.LEG)), setdiff(names(.LEG), ORDER))

  md <- c("# Figure legends", "",
          paste0("Generated by 06_figures.R on ", format(Sys.Date()), ". Figures S10 and ",
                 "S11 are post hoc analyses. ",
                 "Each figure is supplied as a 600 dpi PNG and a vector PDF of the same ",
                 "name in results/figures/."), "")
  for (id in ids) {
    L <- .LEG[[id]]
    md <- c(md, paste0("**", NUMBER[[id]], ".** **", L$title, "** (file: ", FILE[[id]], ")"),
            "", paste(L$body, collapse = "\n\n"), "")
  }
  f_md <- file.path(PROJ_DIR, "results", "manuscript", "Figure_legends.md")
  writeLines(enc2utf8(md), f_md, useBytes = TRUE)
  message("  wrote  manuscript/Figure_legends.md  (", length(ids), " legends)")

  if (requireNamespace("officer", quietly = TRUE)) {
    ok <- tryCatch({
      doc <- officer::read_docx()
      doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(
        "Figure legends", officer::fp_text(bold = TRUE, font.size = 12))))
      for (id in ids) {
        L <- .LEG[[id]]
        doc <- officer::body_add_fpar(doc, officer::fpar(
          officer::ftext(paste0(NUMBER[[id]], ". "), officer::fp_text(bold = TRUE, font.size = 11)),
          officer::ftext(L$title, officer::fp_text(bold = TRUE, font.size = 11))))
        for (b in L$body) doc <- officer::body_add_fpar(doc, officer::fpar(
          officer::ftext(b, officer::fp_text(font.size = 11))))
        doc <- officer::body_add_par(doc, "")
      }
      print(doc, target = file.path(PROJ_DIR, "results", "manuscript", "Figure_legends.docx"))
      TRUE
    }, error = function(e) { message("  . Figure_legends.docx not written: ", conditionMessage(e)); FALSE })
    if (ok) message("  wrote  manuscript/Figure_legends.docx")
  }
}

## Stale files from earlier figure versions (panels that are now assembled
## into one figure) are removed so the folder holds exactly the current set.
old <- c("Figure2a_dose_response_depression", "Figure2b_dose_response_cognition",
         "Figure5a_effect_modification_depression", "Figure5b_effect_modification_cognition",
         "FigureS1a_consumer_prevalence", "FigureS1b_intake_among_consumers",
         "FigureS2a_sensitivity_depression", "FigureS2b_sensitivity_cognition",
         "FigureS3a_adjustment_ladder_depression", "FigureS3b_adjustment_ladder_cognition",
         "FigureS9a_substitution_depression", "FigureS9b_substitution_cognition",
         "FigureR1_dentition_cognition", "FigureR1b_dentition_depression",
         "FigureR1_dentition",
         "FigureR3_changepoint_cognition", "FigureR3_changepoint_depression")
old <- c(file.path(DIR_FIG, paste0(old, ".png")), file.path(DIR_FIG, paste0(old, ".pdf")),
         list.files(DIR_FIG, pattern = "^FigureR3[a-z]_changepoint_.*_(profile|bootstrap)\\.(png|pdf)$",
                    full.names = TRUE))
old <- old[file.exists(old)]
if (length(old)) { unlink(old); message("  removed ", length(old), " superseded figure files") }

message("06_figures.R complete. Figures in: ", DIR_FIG)
