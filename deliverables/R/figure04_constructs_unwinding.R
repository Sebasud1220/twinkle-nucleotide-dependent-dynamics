# ============================================================================
#  Figure 4 — UTP titrations of every construct
#
#  WHAT THE FIGURE SAYS
#  One panel per construct: wild type, Δtail, PPGG, ΔZBD, Δcap, ΔCTT and
#  ΔPrimase, each titrated with UTP against the same fork. The wild-type fit is
#  repeated in grey behind every panel so each construct is read against it.
#  Panels H and I compare all seven at the lowest (62.5 µM) and a saturating
#  (2 mM) dose.
#
#  DATA
#   measurements/Nucleotides.csv  wild type (the UTP series of Figure 2)
#   measurements/variants.csv     constructs: utp_um, construct, replicate,
#                                 fraction_unwound (a FRACTION; ×100 for %)
#   measurements/Primase_wells.csv  ΔPrimase, one row per well: dose (mM),
#                                 endpoint (%), rate (% per min)
#   fits/refits.csv               our own fits on individual replicates:
#                                 base, top, K, h with bootstrap bounds
#   fits/refit_comparison.csv     all five models per titration with ΔAICc, R²
#   measurements/ConstructFits.csv  the archive's substrate-inhibition fit for
#                                 ΔPrimase: A, K_mM, q_per_mM_or_Hill_n
#
#  WHICH CURVE IS DRAWN WHERE, AND WHY
#   WT, Δtail, PPGG : four-parameter Hill from refits.csv. AICc prefers it over
#                     a hyperbola and over a constant for these three.
#   ΔZBD            : Hill through the origin (refit_comparison.csv, model
#                     "hill"). Its midpoint is below the lowest dose measured,
#                     so K1/2 is reported as unresolved, not as a number.
#   ΔPrimase        : substrate inhibition, y = A·x / (K + x·(1 + q·x)), the
#                     archive's own model, because the response falls at high
#                     UTP.
#   Δcap, ΔCTT      : a flat line at the mean of all doses. AICc ranks a
#                     constant best for both; drawing a Hill curve through them
#                     would invent a midpoint the data do not contain.
#  No curve is extrapolated below 62.5 µM: the dotted leader to the origin
#  marks the region where nothing was measured, in any construct.
#
#  USAGE   Rscript figure04_constructs_unwinding.R
#  OUTPUT  output/Figure04_constructs_unwinding.{pdf,png}
# ============================================================================

source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])), "00_theme_twinkle.R"))

KS <- c("WT", TAIL, "PPGG", ZBD, CAP, CTT, PRIM)

## ------------------------------------- curves anchored at the origin --------
## Asked for on 26 December 2026: the Δtail curve is to start at (0, 0). The
## script therefore refits Δtail here, in R, with the floor fixed at zero and
## the plateau capped at 100% (more than the whole fork cannot be unwound).
## This is not a cosmetic change, and the two fits say different things:
##   floor free (what the manuscript reports, best by AICc)
##        floor 17.4 ± 2.2%, plateau 72.3 ± 3.7%, K1/2 1.45 ± 0.17 mM,
##        nH 2.6 ± 0.7, R² 0.94
##   through the origin (drawn here)
##        plateau at the 100% cap (110 ± 41% when uncapped),
##        K1/2 about 1.9 ± 1.8 mM, nH 0.71 ± 0.20, R² 0.86, AICc worse by 15
## Forcing the curve through the origin costs the cooperativity (nH falls from
## 2.6 to 0.7) and leaves the plateau undetermined, because the lowest dose
## measured, 62.5 µM, already unwinds 16-21% of the fork and nothing below it
## was measured. Add or remove names here to change which constructs are
## anchored. Decided on 26 December 2026: the manuscript keeps the AICc-best
## fit and this script keeps the origin-anchored curve, so the panel says which
## of the two it is drawing.
THROUGH_ORIGIN <- c(TAIL)

## ------------------------------------------------------- measurements ------
wt   <- meas("Nucleotides.csv") |> filter(name == "UTP") |>
  transmute(construct = "WT", mM = ifelse(uM == 62, 62.5, uM) / 1000, pct = endpoint)
vr   <- meas("variants.csv") |> filter(!is.na(fraction_unwound)) |>
  transmute(construct, mM = utp_um / 1000, pct = fraction_unwound * 100)
pw   <- meas("Primase_wells.csv") |> transmute(construct = PRIM, mM = dose, pct = endpoint)
pts  <- bind_rows(wt, vr |> filter(construct != "WT"), pw) |> filter(construct %in% KS)

rf   <- fits("refits.csv")            # base/top/K/h + bootstrap bounds
rc   <- fits("refit_comparison.csv") |> filter(response == "endpoint")
cf   <- meas("ConstructFits.csv")

## ---------------------------------------------- the curve for a construct --
## Returns a function of UTP (mM). Each branch is the model named in the header.
curve_for <- function(k) {
  if (k %in% THROUGH_ORIGIN) {
    d <- pts |> filter(construct == k)
    f <- fit_hill0(d$mM, d$pct, cap = 100)
    message(sprintf("%s through the origin: plateau %.1f, K1/2 %.2f mM, nH %.2f, R2 %.2f",
                    k, f$top, f$K, f$h, f$r2))
    return(function(x) hill(x, 0, f$top, f$K, f$h))
  }
  if (k %in% c("WT", TAIL, "PPGG")) {
    nm <- if (k == "WT") "UTP" else k
    f <- rf |> filter(name == nm, response == "endpoint")
    return(function(x) hill(x, f$base, f$top, f$K, f$h))
  }
  if (k == ZBD) {
    g <- rc |> filter(name == k, model == "hill")
    return(function(x) hill(x, 0, g$top, g$K, g$h))
  }
  if (k == PRIM) {
    f <- cf |> filter(construct == k, response == "endpoint", subset == "all") |> slice(1)
    return(function(x) f$A * x / (f$K_mM + x * (1 + x * f$q_per_mM_or_Hill_n)))
  }
  m <- mean(pts$pct[pts$construct == k], na.rm = TRUE)   # Dcap, DCTT: constant
  function(x) rep(m, length(x))
}

LO <- 0.0625; HI <- 8
grid_x <- seq(LO, HI, length.out = 400)
wt_curve <- tibble::tibble(x = grid_x, y = curve_for("WT")(grid_x))

panel <- function(k) {
  d  <- pts |> filter(construct == k)
  s  <- d |> group_by(mM) |> summarise(m = mean(pct), s = se(pct), .groups = "drop")
  cv <- tibble::tibble(x = grid_x, y = curve_for(k)(grid_x))
  p <- ggplot()
  ## the wild-type fit, in grey, behind every construct
  if (k != "WT") p <- p + geom_line(data = wt_curve, aes(x, y), colour = WTREF, linewidth = 0.4)
  p <- p +
    geom_line(data = cv, aes(x, y), colour = PAL[[k]], linewidth = 0.5)
  ## the dotted leader to the origin — only where a curve rises from zero;
  ## a flat mean (Δcap, ΔCTT) has nothing to lead to
  if (!k %in% c(CAP, CTT))
    p <- p + geom_line(data = tibble::tibble(x = c(0, LO), y = c(0, curve_for(k)(LO))),
                       aes(x, y), colour = PAL[[k]], linewidth = 0.3, linetype = "dotted")
  p +
    geom_point(data = d, aes(mM, pct), size = 0.45,
               colour = shade(PAL[[k]], 3, 4)) +
    geom_errorbar(data = s, aes(mM, ymin = m - s, ymax = m + s),
                  width = 0.12, linewidth = 0.3, colour = PAL[[k]]) +
    geom_point(data = s, aes(mM, m), size = 1.2, colour = PAL[[k]]) +
    scale_x_continuous(limits = c(-0.3, 8.3), breaks = c(0, 2, 4, 6, 8)) +
    scale_y_continuous(limits = c(-4, 100), breaks = c(0, 25, 50, 75, 100)) +
    labs(x = "UTP (mM)", y = "Fork unwound (%)", title = k,
         ## say it on the panel: this curve is not the one in the paper
         subtitle = if (k %in% THROUGH_ORIGIN) "anchored at (0, 0), not the paper fit" else NULL) +
    theme_twinkle() + theme(plot.subtitle = element_text(size = 4.6, colour = "black"))
}
panels <- lapply(KS, panel)

## ------------------------------------- panels H and I: one dose at a time ---
## 62.5 µM is the lowest dose measured and 2 mM is saturating for the wild type.
dose_strip <- function(dose, lab) {
  d <- pts |> filter(abs(mM - dose) < 1e-9)
  s <- d |> group_by(construct) |> summarise(m = mean(pct), s = se(pct), .groups = "drop")
  ggplot(s, aes(m, construct)) +
    geom_col(aes(fill = construct), width = 0.62, show.legend = FALSE) +
    scale_fill_manual(values = sapply(KS, function(k) shade(PAL[[k]], 1, 3))) +
    geom_errorbarh(aes(xmin = pmax(m - s, 0), xmax = m + s, colour = construct),
                   height = 0.22, linewidth = 0.3, show.legend = FALSE) +
    ## the wells, in a darker shade of the construct colour: never black
    geom_point(data = d, aes(pct, construct, colour = construct), size = 0.6,
               show.legend = FALSE) +
    scale_colour_manual(values = sapply(KS, function(k) dark_shade(PAL[[k]]))) +
    scale_y_discrete(limits = rev(KS)) +
    scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
    labs(x = "Fork unwound (%)", y = NULL, title = lab) +
    theme_twinkle() + theme(panel.grid.major.y = element_blank())
}
H <- dose_strip(0.0625, "62.5 µM UTP")
I <- dose_strip(2,      "2 mM UTP")

## ------------------------------ panel K: the low end, where four doses sit --
## Four of the eight doses are below 500 µM. On a linear axis to 8 mM they pile
## up at the left, so the same fits and points are redrawn over 0–0.5 mM.
lows <- c("WT", TAIL, ZBD, PRIM)
low_x <- seq(LO, 0.5, length.out = 200)
K <- ggplot() +
  lapply(lows, function(k) geom_line(data = tibble::tibble(x = low_x, y = curve_for(k)(low_x), k = k),
                                     aes(x, y, colour = k), linewidth = 0.5)) +
  lapply(lows, function(k) {
    d <- pts |> filter(construct == k, mM <= 0.5) |> group_by(mM) |>
      summarise(m = mean(pct), s = se(pct), .groups = "drop") |> mutate(k = k)
    list(geom_errorbar(data = d, aes(mM, ymin = m - s, ymax = m + s, colour = k),
                       width = 0.008, linewidth = 0.3, show.legend = FALSE),
         geom_point(data = d, aes(mM, m, colour = k), size = 1.1, show.legend = FALSE))
  }) +
  scale_colour_manual(values = PAL[lows], breaks = lows) +
  scale_x_continuous(limits = c(-0.02, 0.52)) +
  scale_y_continuous(limits = c(-4, 100), breaks = c(0, 25, 50, 75, 100)) +
  labs(x = "UTP (mM)", y = "Fork unwound (%)",
       title = "The same titrations below 500 µM UTP") +
  theme_twinkle() + theme(legend.position = "right")

fig <- (panels[[1]] | panels[[2]] | panels[[3]] | panels[[4]]) /
       (panels[[5]] | panels[[6]] | panels[[7]] | plot_spacer()) /
       (H | I | K) +
  plot_annotation(tag_levels = "A") & theme(plot.tag.position = c(0, 1))
save_figure(fig, "Figure04_constructs_unwinding", 178, 180)
