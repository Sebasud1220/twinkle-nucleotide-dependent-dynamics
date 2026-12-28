# ============================================================================
#  Figure 5 — ATP hydrolysis by every construct, and how it relates to
#             unwinding
#
#  WHAT THE FIGURE SAYS
#  Panel A: ATP hydrolysed in 15 min by each construct, without DNA (pale) and
#  with the fork (full colour). Two runs per bar, both shown as dots; the
#  whisker is their SE, which with n = 2 is half their difference.
#  Panel B: hydrolysis with fork DNA on the x axis against the UTP unwinding
#  plateau on the y axis. The two axes come from DIFFERENT assays on different
#  preparations — the panel compares rankings and nothing is divided by
#  anything else. No coupling efficiency is computed anywhere in this paper.
#
#  DATA
#   measurements/ATPase.csv
#       Variant        construct name
#       Fork DNA       "-" (no DNA) or "+" (fork present)
#       V1 pmol, V2 pmol   the two runs, in pmol of ATP hydrolysed
#   fits/refits.csv, fits/refit_comparison.csv   the UTP unwinding plateau
#   measurements/variants.csv   used where no plateau is resolved
#
#  THE OPEN SYMBOLS IN PANEL B
#  Δcap and ΔCTT have no resolved plateau: a constant is the best model for
#  their titration, so there is no "top" to report. They are drawn open, at the
#  mean of all their doses ± SE, and the panel says so.
#
#  USAGE   Rscript figure05_constructs_hydrolysis.R
#  OUTPUT  output/Figure05_constructs_hydrolysis.{pdf,png}
# ============================================================================

source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])), "00_theme_twinkle.R"))

KS <- c("WT", TAIL, "PPGG", PP, CAP, CTT, ZBD, PRIM)

at <- meas("ATPase.csv")
names(at)[1] <- "Variant"            # the export carries a byte-order mark
at <- at |>
  select(Variant, fork = `Fork DNA`, V1 = `V1 pmol`, V2 = `V2 pmol`) |>
  tidyr::pivot_longer(c(V1, V2), names_to = "run", values_to = "pmol") |>
  filter(Variant %in% KS) |>
  mutate(Variant = factor(Variant, levels = KS),
         fork    = factor(fork, levels = c("-", "+"),
                          labels = c("no DNA", "+ fork DNA")))

bars <- at |> group_by(Variant, fork) |>
  summarise(m = mean(pmol, na.rm = TRUE), s = se(pmol), n = sum(is.finite(pmol)),
            .groups = "drop")

## Pale fill for "no DNA", full colour for "+ fork DNA": one colour per
## construct, two intensities, so the pair reads as one construct.
fill_for <- function(v, f) ifelse(f == "no DNA", shade(PAL[[v]], 3, 3), PAL[[v]])
bars$fill <- mapply(fill_for, as.character(bars$Variant), as.character(bars$fork))

A <- ggplot(bars, aes(Variant, m, group = fork)) +
  geom_col(aes(fill = fill), position = position_dodge(width = 0.75),
           width = 0.72, show.legend = FALSE) +
  scale_fill_identity() +
  geom_errorbar(aes(ymin = m - s, ymax = m + s, colour = Variant),
                position = position_dodge(width = 0.75), width = 0.2,
                linewidth = 0.3, show.legend = FALSE) +
  ## the two runs, in a darker shade of the construct colour: never black
  geom_point(data = at, aes(Variant, pmol, group = fork, colour = Variant),
             position = position_dodge(width = 0.75), size = 0.6, show.legend = FALSE) +
  scale_colour_manual(values = sapply(KS, function(k) dark_shade(PAL[[k]]))) +
  ## bars with no measurement at all are marked, not left blank and unexplained
  geom_text(data = bars |> filter(n == 0), aes(Variant, 20, label = "n.d."),
            position = position_dodge(width = 0.75), size = 1.9, colour = "black") +
  scale_y_continuous(limits = c(0, 1350), breaks = seq(0, 1250, 250),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "ATP hydrolyzed (pmol)",
       title = "ATP hydrolyzed in 15 min (pale: no DNA, full: + fork DNA)") +
  theme_twinkle() + theme(panel.grid.major.x = element_blank())

## ------------------------------- panel B: hydrolysis against unwinding ------
## The plateau is the fitted "top" where a Hill fit is justified, and the mean
## of the titration where it is not. `resolved` records which, and the symbol
## shows it: filled for a fitted plateau, open for a mean.
rf <- fits("refits.csv");  rc <- fits("refit_comparison.csv") |> filter(response == "endpoint")
vr <- meas("variants.csv") |> filter(!is.na(fraction_unwound)) |>
  mutate(pct = fraction_unwound * 100)

plateau <- function(k) {
  nm <- if (k == "WT") "UTP" else k
  f  <- rf |> filter(name == nm, response == "endpoint")
  g  <- rc |> filter(name == nm, model == "baseline+hill")
  if (k %in% c("WT", TAIL, "PPGG") && nrow(f) == 1)
    return(tibble::tibble(y = f$top, ylo = f$top - g$top_se, yhi = f$top + g$top_se,
                          resolved = TRUE))
  h <- rc |> filter(name == nm, model == "hill")
  if (k == ZBD && nrow(h) == 1)
    return(tibble::tibble(y = h$top, ylo = h$top - h$top_se, yhi = h$top + h$top_se,
                          resolved = TRUE))
  v <- vr$pct[vr$construct == k]
  tibble::tibble(y = mean(v), ylo = mean(v) - se(v), yhi = mean(v) + se(v),
                 resolved = FALSE)
}
pl <- bind_rows(lapply(c("WT", TAIL, "PPGG", ZBD, CAP, CTT),
                       function(k) plateau(k) |> mutate(Variant = k)))
hx <- bars |> filter(fork == "+ fork DNA") |> transmute(Variant = as.character(Variant), x = m, xse = s)
cmp <- inner_join(pl, hx, by = "Variant")

B <- ggplot(cmp, aes(x, y)) +
  geom_errorbarh(aes(xmin = x - xse, xmax = x + xse, colour = Variant),
                 height = 0, linewidth = 0.3, show.legend = FALSE) +
  geom_errorbar(aes(ymin = ylo, ymax = yhi, colour = Variant),
                width = 0, linewidth = 0.3, show.legend = FALSE) +
  geom_point(aes(colour = Variant, fill = ifelse(resolved, Variant, "white")),
             shape = 21, size = 1.8, stroke = 0.5, show.legend = FALSE) +
  geom_text(aes(label = Variant), nudge_y = 4.5, size = 2.2, colour = "black") +
  scale_colour_manual(values = PAL[unique(cmp$Variant)]) +
  scale_fill_manual(values = c(PAL[unique(cmp$Variant)], white = "white")) +
  scale_x_continuous(limits = c(0, 1300)) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "ATP hydrolyzed with fork DNA (pmol)",
       y = "UTP unwinding plateau (%)",
       title = "Same constructs, both activities",
       caption = "open symbol: no resolved plateau, mean of the titration shown") +
  theme_twinkle() + theme(plot.caption = element_text(size = 5.5, colour = "black", hjust = 0))

fig <- (A | B) + plot_layout(widths = c(1.3, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag.position = c(0, 1))
save_figure(fig, "Figure05_constructs_hydrolysis", 178, 72)
