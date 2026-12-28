# ============================================================================
#  00_theme_twinkle.R  —  shared look, palette and fitting helpers
#  Twinkle unwinding / hydrolysis paper.  Source this first from every figure
#  script:  source("00_theme_twinkle.R")
#
#  WHY THIS FILE EXISTS
#  Every figure in the paper uses one palette and one set of drawing rules, so
#  a reader can carry the meaning of a colour from one figure to the next.
#  Keeping them here means a change to the look happens in one place.
#
#  THE RULES THE FIGURES FOLLOW
#   * One colour per nucleotide and one per construct (see PAL below). A colour
#     never changes meaning between figures.
#   * Ribonucleotides are drawn filled; their deoxy partners are drawn open
#     (white fill, coloured edge) in the same colour, so a pair reads as a pair.
#   * Every replicate is shown. Small dots are individual measurements, drawn
#     in lighter shades of the series colour; the large symbol is the mean and
#     the bar is its standard error (SE), not a confidence interval, unless a
#     panel says otherwise.
#   * Concentration axes are linear and start at zero. Fitted curves are drawn
#     only over the measured range (62.5 µM to 8 mM); the stretch from zero to
#     the first measured dose is a dotted leader, because no data constrain it.
#   * Text is black. Colour lives in the marks.
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(patchwork)
})

## ---------------------------------------------------------------- paths ----
## The scripts read the published tables under deliverables/data/ and write
## into deliverables/R/output/.  Both are resolved relative to this file, so
## the folder can be moved anywhere as long as it keeps its contents together.
this_file <- function() {
  ## works when the script is run with Rscript (--file=...) and when sourced
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(normalizePath(f[1]))
  for (i in rev(seq_len(sys.nframe()))) {
    o <- sys.frame(i)$ofile
    if (!is.null(o)) return(normalizePath(o))
  }
  file.path(getwd(), "00_theme_twinkle.R")
}
R_DIR    <- dirname(this_file())
DATA_DIR <- Sys.getenv("TWINKLE_DATA", unset = file.path(R_DIR, "..", "data"))
OUT_DIR  <- file.path(R_DIR, "output")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
meas <- function(f) read_csv(file.path(DATA_DIR, "measurements", f), show_col_types = FALSE)
fits <- function(f) read_csv(file.path(DATA_DIR, "fits",         f), show_col_types = FALSE)
strc <- function(f) read_csv(file.path(DATA_DIR, "structure",    f), show_col_types = FALSE)

## ------------------------------------------------- names with a delta ------
## Construct names carry a Greek capital delta. Written as the escape \u0394
## they are the same on every machine; a literal Δ in the source depends on the
## encoding R was started with, and on a machine whose locale is not UTF-8 it
## silently fails to match the same name read from the data files.
DL   <- "\u0394"
TAIL <- paste0(DL, "tail");  ZBD <- paste0(DL, "ZBD");  CAP  <- paste0(DL, "cap")
CTT  <- paste0(DL, "CTT");   PRIM <- paste0(DL, "Primase"); PP <- paste0(DL, "PP")
## Ask the session for a UTF-8 character type if it has one, so that the delta
## reaches the plotting device intact.
if (!grepl("UTF-8", Sys.getlocale("LC_CTYPE"), fixed = TRUE))
  try(Sys.setlocale("LC_CTYPE", "C.UTF-8"), silent = TRUE)

## -------------------------------------------------------------- palette ----
## Nucleotides: ATP blue, GTP teal-green, UTP burnt orange, CTP purple, each
## deoxy partner in the same hue. Constructs: WT near-black, the deletions in
## their own hues. These are the hex values used by the published figures.
PAL <- c(
  ATP = "#1266AF", dATP = "#7DABD3", GTP = "#008569", dGTP = "#73BCAC",
  UTP = "#BC4507", dTTP = "#DA9977", CTP = "#855597", dCTP = "#BCA2C6",
  WT = "#25394B", PPGG = "#A9BF3F", K623A = "#7A7A7A"
)
## the construct colours, added under names built from the escape above
PAL[c(TAIL, PP, CAP, CTT, ZBD, PRIM)] <-
  c("#D9705B", "#C9B037", "#6E8710", "#A3304F", "#5AA9D6", "#0F6F9A")
INK  <- "#192D3C"   # text and axis ink
RULE <- "#D7DEE3"   # a deliberate separator or reference band; never a grid
WTREF<- "#A3AEB7"   # the grey line that marks the wild-type reference

NT    <- c("ATP", "dATP", "GTP", "dGTP", "UTP", "dTTP", "CTP", "dCTP")
PAIRS <- list(c("ATP", "dATP"), c("GTP", "dGTP"), c("UTP", "dTTP"),
              c("CTP", "dCTP"))
## is this series a deoxynucleotide? deoxy series are drawn as open symbols
is_deoxy <- function(x) grepl("^d", x)

## shade(colour, i, n) — the lighter tints used for individual replicates.
## i = 1..n walks from the full colour towards white but never reaches it, so
## every replicate stays visible against the page.
shade <- function(col, i, n) {
  f <- if (n <= 1) 0.35 else 0.18 + 0.42 * (i - 1) / (n - 1)
  grDevices::rgb(t(grDevices::col2rgb(col) * (1 - f) + 255 * f), maxColorValue = 255)
}

## dark_shade(colour): the same hue, darker. Used where a replicate dot sits on
## a pale bar of its own colour and needs to stay visible without turning black.
dark_shade <- function(col, f = 0.35) {
  grDevices::rgb(t(grDevices::col2rgb(col) * (1 - f)), maxColorValue = 255)
}

## ---------------------------------------------------------------- theme ----
## A plain theme: thin axes, recessive grid, black text, no boxes, no legend
## frame. Sizes are in points and match the 178 mm column width of the paper.
theme_twinkle <- function(base_size = 8) {
  theme_minimal(base_size = base_size, base_family = "sans") +
    theme(
      text             = element_text(colour = "black"),
      axis.text        = element_text(colour = "black", size = base_size - 0.5),
      axis.title       = element_text(colour = "black", size = base_size),
      axis.line        = element_line(colour = INK, linewidth = 0.3),
      axis.ticks       = element_line(colour = INK, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      panel.background = element_blank(),
      plot.background  = element_rect(fill = "white", colour = NA),
      plot.title       = element_text(size = base_size, face = "bold", colour = "black"),
      plot.subtitle    = element_text(size = base_size - 0.5, colour = "black"),
      plot.tag         = element_text(size = base_size + 1.5, face = "bold", colour = "black"),
      legend.key       = element_blank(),
      legend.text      = element_text(size = base_size - 0.5, colour = "black"),
      legend.title     = element_blank(),
      strip.text       = element_text(size = base_size, face = "bold", colour = "black")
    )
}

## ------------------------------------------------------------ statistics ---
## se(x): standard error of the mean, NA-safe. A single measurement has no SE,
## so it returns 0 and the point is drawn without a bar.
se <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(0)
  stats::sd(x) / sqrt(length(x))
}

## hill(x, base, top, K, h): the four-parameter Hill equation used throughout.
##   base  response at zero dose (a floor, not forced to zero)
##   top   response at saturation
##   K     dose giving the half-maximal response (K1/2), same units as x
##   h     Hill coefficient; h = 1 is a hyperbola
## The published fits were obtained by least squares on the INDIVIDUAL
## replicate measurements (not on the means), with bounded parameters and
## several deterministic starting points, and models were ranked by AICc.
## R² is reported, never optimised: see the README in this folder.
hill <- function(x, base, top, K, h) base + (top - base) * x^h / (K^h + x^h)

## fit_hill0(x, y, cap): the Hill equation THROUGH THE ORIGIN, fitted here in R
## with minpack.lm (bounded Levenberg-Marquardt), on the individual replicate
## measurements, exactly as the published fits were obtained in Python:
##      y = top * x^h / (K^h + x^h)
## `cap` bounds the plateau; 100 means "not more than the whole fork". It
## returns the parameters, their SE, and R². Nothing here is tuned by eye: the
## several starting points are a guard against a local minimum, not a way to
## pick a prettier answer, and R² is reported, not optimised.
fit_hill0 <- function(x, y, cap = 100) {
  stopifnot(requireNamespace("minpack.lm", quietly = TRUE))
  best <- NULL
  for (K0 in c(0.3, 1, 2)) for (h0 in c(0.7, 1, 2.5)) {
    f <- try(minpack.lm::nlsLM(y ~ top * x^h / (K^h + x^h),
                               start = c(top = min(max(y), cap) * 0.9, K = K0, h = h0),
                               lower = c(top = 0,   K = 1e-4, h = 0.2),
                               upper = c(top = cap, K = 100,  h = 12),
                               control = minpack.lm::nls.lm.control(maxiter = 200)),
             silent = TRUE)
    if (!inherits(f, "try-error") &&
        (is.null(best) || sum(residuals(f)^2) < sum(residuals(best)^2))) best <- f
  }
  if (is.null(best)) stop("fit_hill0: no fit converged")
  co <- summary(best)$coefficients
  list(top = co["top", 1], K = co["K", 1], h = co["h", 1],
       se  = co[, 2],
       r2  = 1 - sum(residuals(best)^2) / sum((y - mean(y))^2),
       fit = best)
}

## curve_df(): the fitted curve as a data frame over the measured range only.
## `lo` is the lowest measured dose. Nothing is drawn to the left of it except
## the dotted leader that curve_lead() returns.
curve_df <- function(base, top, K, h, lo = 0.0625, hi = 8, n = 400) {
  x <- seq(lo, hi, length.out = n)
  tibble::tibble(x = x, y = hill(x, base, top, K, h))
}
curve_lead <- function(base, top, K, h, lo = 0.0625) {
  tibble::tibble(x = c(0, lo), y = c(0, hill(lo, base, top, K, h)))
}

## -------------------------------------------------------------- saving -----
## Every figure is written twice: a vector PDF for the manuscript and a 300-dpi
## PNG for slides. Sizes are given in millimetres, as in the paper.
save_figure <- function(plot, name, width_mm, height_mm) {
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), plot,
         width = width_mm, height = height_mm, units = "mm", device = cairo_pdf)
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), plot,
         width = width_mm, height = height_mm, units = "mm", dpi = 300)
  message("wrote ", file.path(OUT_DIR, name), ".pdf and .png")
  invisible(plot)
}
