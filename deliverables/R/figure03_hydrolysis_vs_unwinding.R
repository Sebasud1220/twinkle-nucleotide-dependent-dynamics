# ============================================================================
#  Figure 3 — Phosphate release does not predict how fast the fork opens
#
#  WHAT THE FIGURE SAYS
#  The same eight nucleotides were given to the enzyme in a malachite-green
#  phosphate assay. Panels A–D are the titrations, one ribo/deoxy pair each.
#  Panel E pools the three highest doses (0.5, 1 and 2 mM), where the signal is
#  well above background, and shows the mean with a 95% confidence interval.
#  Panel F puts that pooled hydrolysis rate against the initial unwinding rate
#  from Figure 2: CTP is hydrolysed and does not unwind, dGTP unwinds quickly
#  on modest hydrolysis. Hydrolysis and unwinding are measured in different
#  assays on different preparations, so the panel is a comparison of rankings,
#  NOT a coupling efficiency, and no ratio of the two axes is computed.
#
#  DATA
#   measurements/Pi.csv
#       replicate            R1, R2, …
#       ntp                  nucleotide
#       conc_um              nucleotide concentration, µM
#       pi_rate_um_per_min   phosphate release rate, µM per minute, already
#                            corrected for the no-enzyme control
#   measurements/Nucleotides.csv   (for panel F: the 2 mM unwinding rates)
#
#  WHY A CONFIDENCE INTERVAL HERE AND A STANDARD ERROR ELSEWHERE
#  Panel E answers "is this nucleotide hydrolysed at all", so it shows the
#  interval in which the mean lies: Student's t, 95%, on the pooled replicates.
#  Panels A–D and the y axis of panel F show SE, the spread of the mean, which
#  is what the other figures use.
#
#  USAGE   Rscript figure03_hydrolysis_vs_unwinding.R
#  OUTPUT  output/Figure03_hydrolysis_vs_unwinding.{pdf,png}
# ============================================================================

source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])), "00_theme_twinkle.R"))

pi_dat <- meas("Pi.csv") |>
  mutate(mM = conc_um / 1000, ntp = factor(ntp, levels = NT))

## ------------------------------------------------- panels A–D: titrations --
pi_sum <- pi_dat |> group_by(ntp, mM) |>
  summarise(m = mean(pi_rate_um_per_min), s = se(pi_rate_um_per_min), .groups = "drop")

titration <- function(pair) {
  d <- pi_dat |> filter(ntp %in% pair)
  s <- pi_sum |> filter(ntp %in% pair)
  ggplot() +
    ## zero line: the no-enzyme control sits here after correction
    geom_hline(yintercept = 0, colour = WTREF, linewidth = 0.3) +
    geom_point(data = d, aes(mM, pi_rate_um_per_min, colour = ntp),
               size = 0.5, alpha = 0.45, show.legend = FALSE) +
    geom_line(data = s, aes(mM, m, colour = ntp), linewidth = 0.4, show.legend = FALSE) +
    geom_errorbar(data = s, aes(mM, ymin = m - s, ymax = m + s, colour = ntp),
                  width = 0.08, linewidth = 0.3, show.legend = FALSE) +
    geom_point(data = s, aes(mM, m, colour = ntp, shape = ntp),
               size = 1.2, fill = "white", stroke = 0.4, show.legend = FALSE) +
    scale_colour_manual(values = PAL[NT]) +
    ## ribonucleotide filled (19), deoxy open (21) — the convention of Figure 2
    scale_shape_manual(values = setNames(ifelse(is_deoxy(NT), 21, 19), NT)) +
    scale_x_continuous(limits = c(-0.06, 2.1), breaks = c(0, 1, 2)) +
    scale_y_continuous(limits = c(-0.32, 1.42), breaks = c(0, 0.5, 1)) +
    labs(x = "Nucleotide (mM)", y = expression("Phosphate release (µM min"^-1*")"),
         title = paste(pair, collapse = " / ")) +
    theme_twinkle()
}
A_D <- lapply(PAIRS, titration)

## --------------------------------------- panel E: the three highest doses ---
## Pooling 0.5, 1 and 2 mM gives n = 9 per nucleotide (3 doses × 3 replicates),
## enough for an interval. Lower doses are left out because the signal there is
## within the noise of the assay, not because they disagree.
pooled <- pi_dat |>
  filter(conc_um %in% c(500, 1000, 2000)) |>
  group_by(ntp) |>
  summarise(m  = mean(pi_rate_um_per_min),
            ci = stats::qt(0.975, dplyr::n() - 1) * se(pi_rate_um_per_min),
            .groups = "drop")

E <- ggplot(pooled, aes(m, ntp)) +
  geom_vline(xintercept = 0, colour = WTREF, linewidth = 0.3) +
  geom_point(data = pi_dat |> filter(conc_um %in% c(500, 1000, 2000)),
             aes(pi_rate_um_per_min, ntp, colour = ntp),
             size = 0.5, alpha = 0.4, show.legend = FALSE,
             position = position_jitter(height = 0.18, width = 0)) +
  geom_errorbarh(aes(xmin = m - ci, xmax = m + ci, colour = ntp),
                 height = 0.25, linewidth = 0.35, show.legend = FALSE) +
  geom_point(aes(colour = ntp, shape = ntp), size = 1.5, fill = "white",
             stroke = 0.45, show.legend = FALSE) +
  scale_colour_manual(values = PAL[NT]) +
  scale_shape_manual(values = setNames(ifelse(is_deoxy(NT), 21, 19), NT)) +
  scale_y_discrete(limits = rev(NT)) +
  labs(x = expression("Phosphate release (µM min"^-1*"), mean and 95% CI"), y = NULL) +
  theme_twinkle() + theme(panel.grid.major.y = element_blank())

## ------------------------- panel F: hydrolysis against unwinding speed ------
nuc2 <- meas("Nucleotides.csv") |>
  mutate(mM = ifelse(uM == 62, 62.5, uM) / 1000) |>
  filter(mM == 2) |>
  group_by(name) |>
  summarise(rate = mean(rate), rate_se = se(rate), .groups = "drop") |>
  rename(ntp = name)

cmp <- left_join(pooled, nuc2, by = "ntp")
Fp <- ggplot(cmp, aes(m, rate)) +
  geom_vline(xintercept = 0, colour = WTREF, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = m - ci, xmax = m + ci, colour = ntp),
                 height = 0, linewidth = 0.3, show.legend = FALSE) +
  geom_errorbar(aes(ymin = rate - rate_se, ymax = rate + rate_se, colour = ntp),
                width = 0, linewidth = 0.3, show.legend = FALSE) +
  geom_point(aes(colour = ntp, shape = ntp), size = 1.6, fill = "white",
             stroke = 0.45, show.legend = FALSE) +
  geom_text(aes(label = ntp), nudge_y = 0.08, size = 2.2, colour = "black") +
  scale_colour_manual(values = PAL[NT]) +
  scale_shape_manual(values = setNames(ifelse(is_deoxy(NT), 21, 19), NT)) +
  labs(x = expression("Phosphate release (µM min"^-1*"), 95% CI"),
       y = "Initial unwinding rate\n(% fork per min), ±SE") +
  theme_twinkle()

fig <- (A_D[[1]] | A_D[[2]] | A_D[[3]] | A_D[[4]]) / (E | Fp) +
  plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag.position = c(0, 1))
save_figure(fig, "Figure03_hydrolysis_vs_unwinding", 178, 115)
