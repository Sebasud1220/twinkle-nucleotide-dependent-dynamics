# ============================================================================
#  Figure 2 — Nucleotide identity sets both the extent and the speed of
#             DNA unwinding by wild-type Twinkle
#
#  WHAT THE FIGURE SAYS
#  Eight nucleotides were titrated from 62.5 µM to 8 mM against the same fork
#  substrate and the same enzyme preparation. Panels A–D show how much of the
#  fork is unwound at the end of the run (the extent); panels E–H show how fast
#  unwinding starts (the initial rate). Each panel holds one ribonucleotide and
#  its deoxy partner, so the pair can be read against each other. Panel I
#  compares the extent of all eight at 2 mM, panel J their speed at 2 mM, and
#  panel K plots extent against speed: the two do not rank the nucleotides the
#  same way, which is the point of the figure.
#
#  DATA
#   measurements/Nucleotides.csv    one row per replicate well
#       name      nucleotide, e.g. "ATP"
#       uM        nominal nucleotide concentration (62 means 62.5)
#       rep       replicate label (R1, R2, …)
#       endpoint  fraction of the fork unwound at the end, in per cent
#       rate      initial unwinding rate, per cent of the fork per minute
#   measurements/NucleotideFits.csv  the published fit for each nucleotide
#       bottom, top   asymptotes as FRACTIONS (multiply by 100 for per cent)
#       K_mM          half-maximal concentration, mM
#       h             Hill coefficient
#
#  FITTING — read this before you change anything
#  The curves here are NOT fitted by this script. They are the parameters in
#  NucleotideFits.csv, drawn with the Hill equation
#       y = bottom + (top - bottom) * x^h / (K^h + x^h)
#  Those parameters came from least-squares fits to the individual replicate
#  measurements. Nothing is tuned for appearance: no point is dropped, the
#  curve is never extrapolated below the lowest measured dose (the dotted
#  leader to zero marks the part that no measurement constrains), and R² is
#  reported but never used to choose a model. See README.md.
#
#  USAGE   Rscript figure02_nucleotide_extent_and_speed.R
#  OUTPUT  output/Figure02_nucleotide_extent_and_speed.{pdf,png}
# ============================================================================

source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])), "00_theme_twinkle.R"))

## ------------------------------------------------------------- the data ----
nuc <- meas("Nucleotides.csv") |>
  mutate(
    mM   = ifelse(uM == 62, 62.5, uM) / 1000,   # 62 in the table means 62.5 µM
    name = factor(name, levels = NT)
  )

nf <- meas("NucleotideFits.csv")   # bottom/top are fractions, not per cent

## Replicate index within each nucleotide and dose, so that the first, second
## and third well of a dose always get the same shade.
nuc <- nuc |> group_by(name, mM) |> mutate(rep_i = row_number(), rep_n = n()) |> ungroup()

## Mean ± SE per nucleotide and dose: the large symbols in panels A–H.
summ <- nuc |>
  group_by(name, mM) |>
  summarise(endpoint_m = mean(endpoint), endpoint_se = se(endpoint),
            rate_m     = mean(rate),     rate_se     = se(rate),
            .groups = "drop")

## ---------------------------------------------------- one dose–response -----
## Builds one panel: replicates as faint dots, mean ± SE on top, and the
## published Hill curve over the measured range with a dotted leader to zero.
## `resp` is "endpoint" or "rate"; `pair` is a ribo/deoxy pair.
dose_panel <- function(pair, resp, ylab, ylim, show_x) {
  d  <- nuc  |> filter(name %in% pair)
  s  <- summ |> filter(name %in% pair)
  ycol  <- if (resp == "endpoint") "endpoint" else "rate"
  ym    <- if (resp == "endpoint") "endpoint_m" else "rate_m"
  yse   <- if (resp == "endpoint") "endpoint_se" else "rate_se"
  key   <- if (resp == "endpoint") "endpoint" else "rate"

  p <- ggplot() +
    ## individual wells, one shade per replicate index
    geom_point(data = d,
               aes(mM, .data[[ycol]], colour = interaction(name, rep_i)),
               size = 0.55, show.legend = FALSE) +
    scale_colour_manual(values = setNames(
      unlist(lapply(pair, function(n) sapply(1:max(d$rep_n), function(i) shade(PAL[[n]], i, max(d$rep_n))))),
      unlist(lapply(pair, function(n) paste0(n, ".", 1:max(d$rep_n))))))

  ## the fitted curves, one per nucleotide of the pair
  for (n in pair) {
    f <- nf |> filter(nucleotide == n, response == key)
    if (nrow(f) == 1) {
      sc <- if (resp == "endpoint") 100 else 100   # fits are fractions; both panels are per cent
      cv <- curve_df(f$bottom, f$top, f$K_mM, f$h) |> mutate(y = y * sc)
      ld <- curve_lead(f$bottom, f$top, f$K_mM, f$h) |> mutate(y = y * sc)
      p <- p +
        geom_line(data = cv, aes(x, y), colour = PAL[[n]], linewidth = 0.45) +
        geom_line(data = ld, aes(x, y), colour = PAL[[n]], linewidth = 0.3,
                  linetype = "dotted")
    } else {
      ## no fit for this nucleotide: draw the mean of all doses as a flat line,
      ## which is what the paper does when a titration does not define a curve
      m <- mean(d[[ycol]][d$name == n], na.rm = TRUE)
      p <- p + geom_hline(yintercept = m, colour = PAL[[n]], linewidth = 0.45)
    }
  }

  ## mean ± SE: filled for the ribonucleotide, open for its deoxy partner
  p <- p +
    ggnewscale_safe() +
    geom_errorbar(data = s, aes(mM, ymin = .data[[ym]] - .data[[yse]],
                                ymax = .data[[ym]] + .data[[yse]], group = name),
                  width = 0.12, linewidth = 0.3,
                  colour = PAL[as.character(s$name)]) +
    geom_point(data = s, aes(mM, .data[[ym]], group = name),
               shape = ifelse(is_deoxy(as.character(s$name)), 21, 19),
               fill = "white", colour = PAL[as.character(s$name)],
               size = 1.1, stroke = 0.4) +
    scale_x_continuous(limits = c(-0.3, 8.3), breaks = c(0, 2, 4, 6, 8)) +
    scale_y_continuous(limits = ylim) +
    labs(x = if (show_x) "Nucleotide (mM)" else NULL, y = ylab,
         title = paste(pair, collapse = " / ")) +
    theme_twinkle()
  if (!show_x) p <- p + theme(axis.text.x = element_blank())
  p
}

## ggnewscale is not a dependency; this keeps the call above readable when the
## package is absent. It simply returns NULL, which adds nothing to the plot.
ggnewscale_safe <- function() NULL

## ------------------------------------------------- panels A–D and E–H -------
tops <- list(endpoint = c(0, 68), rate = c(0, 2))
A_D <- lapply(PAIRS, dose_panel, resp = "endpoint",
              ylab = "Fork unwound (%)", ylim = tops$endpoint, show_x = FALSE)
E_H <- lapply(PAIRS, dose_panel, resp = "rate",
              ylab = "Initial rate (% fork per min)", ylim = tops$rate, show_x = TRUE)

## ------------------------------------------- panels I and J: 2 mM only ------
## The paper compares all eight nucleotides at one dose, 2 mM, where every
## nucleotide was measured. Bars are means, whiskers are SE, dots are wells.
at2 <- nuc |> filter(mM == 2)
bar_panel <- function(ycol, xlab, xmax) {
  s <- at2 |> group_by(name) |>
    summarise(m = mean(.data[[ycol]]), s = se(.data[[ycol]]), .groups = "drop")
  ggplot(s, aes(m, name)) +
    geom_col(aes(fill = name), width = 0.62, show.legend = FALSE) +
    scale_fill_manual(values = sapply(levels(at2$name), function(n) shade(PAL[[n]], 1, 3))) +
    geom_errorbarh(aes(xmin = m - s, xmax = m + s, y = name, colour = name), height = 0.22,
                   linewidth = 0.3, show.legend = FALSE) +
    ## the wells, in a darker shade of the same colour: never black
    geom_point(data = at2, aes(.data[[ycol]], name, colour = name), size = 0.6,
               show.legend = FALSE) +
    scale_colour_manual(values = sapply(levels(at2$name), function(n) dark_shade(PAL[[n]]))) +
    scale_y_discrete(limits = rev(NT)) +
    scale_x_continuous(limits = c(0, xmax), expand = expansion(mult = c(0, 0.02))) +
    labs(x = xlab, y = NULL) + theme_twinkle() +
    theme(panel.grid.major.y = element_blank())
}
I <- bar_panel("endpoint", "Fork unwound (%)", 60)
J <- bar_panel("rate",     "Initial rate (% fork per min)", 1.75)

## ------------------------------------- panel K: extent against speed --------
## One point per nucleotide at 2 mM, with SE in both directions. If extent and
## speed carried the same information the points would lie on a line; they do
## not, and CTP/dCTP sit apart from the rest.
k <- at2 |> group_by(name) |>
  summarise(x = mean(endpoint), xse = se(endpoint),
            y = mean(rate),     yse = se(rate), .groups = "drop")
K <- ggplot(k, aes(x, y)) +
  geom_errorbar(aes(ymin = y - yse, ymax = y + yse, colour = name),
                width = 0, linewidth = 0.3, show.legend = FALSE) +
  geom_errorbarh(aes(xmin = x - xse, xmax = x + xse, colour = name),
                 height = 0, linewidth = 0.3, show.legend = FALSE) +
  geom_point(aes(colour = name, fill = name),
             shape = ifelse(is_deoxy(as.character(k$name)), 21, 19),
             size = 1.6, stroke = 0.45, show.legend = FALSE) +
  geom_text(aes(label = name), nudge_y = 0.07, size = 2.2, colour = "black") +
  scale_colour_manual(values = PAL[NT]) +
  scale_fill_manual(values = rep("white", length(NT))) +
  labs(x = "Fork unwound (%)", y = "Initial rate (% fork per min)") +
  theme_twinkle()

## ------------------------------------------------------------- assemble -----
fig <- (A_D[[1]] | A_D[[2]] | A_D[[3]] | A_D[[4]]) /
       (E_H[[1]] | E_H[[2]] | E_H[[3]] | E_H[[4]]) /
       (I | J | K) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag.position = c(0, 1))

save_figure(fig, "Figure02_nucleotide_extent_and_speed", 178, 165)
