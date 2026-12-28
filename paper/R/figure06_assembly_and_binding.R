# ============================================================================
#  Figure 6 — What the constructs assemble into, and what they bind
#
#  WHAT THE FIGURE SAYS
#  Panel A: mass photometry at 50 nM hexamer equivalents. Each trace is the
#  distribution of particle masses, converted to apparent subunits per
#  particle, with the six-subunit window shaded. Panels B and C: how the
#  fraction of particles in the six-subunit window, and in the larger class,
#  changes with protein concentration. Panels D–F: binding to a fork, to
#  single-stranded DNA and to a blunt duplex.
#
#  DATA
#   measurements/legacy.csv      the mass photometry runs: sample, dose (nM),
#                                file (one per recording), subunits, density
#   measurements/profiles.csv    the raw mass axis (kDa) and one column per
#                                recording for the newer runs
#   measurements/recordings.csv  which column belongs to which sample, and the
#                                monomer mass used to convert kDa to subunits
#   measurements/Peaks.csv       fitted peak positions, in subunits
#   measurements/observations.csv  sample, window ("six" or "higher"), dose,
#                                per cent of particles, SE
#   fits/binding_points.csv, fits/binding_curves.csv   binding measurements and
#                                the curves fitted to them
#
#  WHY TWO SOURCES FOR PANEL A
#  Most constructs were recorded in the earlier series (legacy.csv, several
#  recordings per sample, so a mean ± SE can be drawn). Δcap and K623A were
#  recorded later, as single runs held in profiles.csv, and ΔPrimase is the
#  same recording rescaled to its own 31.6 kDa monomer. Single runs are drawn
#  without a band, because one recording has no spread to show.
#
#  USAGE   Rscript figure06_assembly_and_binding.R
#  OUTPUT  output/Figure06_assembly_and_binding.{pdf,png}
# ============================================================================

source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])), "00_theme_twinkle.R"))

KS <- c("WT", TAIL, "PPGG", CAP, "K623A", CTT, ZBD, PRIM)

## ------------------------------------------ panel A: mass distributions ----
lg  <- meas("legacy.csv")     |> filter(dose == 50)
pro <- meas("profiles.csv")
rec <- meas("recordings.csv") |> mutate(run = as.character(run))

## the earlier series: mean density across recordings, with SE
prof_legacy <- lg |> group_by(sample, subunits) |>
  summarise(y = mean(density), s = se(density), .groups = "drop")

## the later single recordings: kDa converted to subunits with that sample's
## own monomer mass, density scaled the same way as the earlier series
prof_single <- bind_rows(lapply(c(CAP, "K623A"), function(g) {
  t <- rec |> filter(sample == g, hexamer_nM == 50, run != "prior") |> slice(1)
  tibble::tibble(sample = g, subunits = pro$kDa / t$monomer_kDa,
                 y = pro[[t$run]] * t$monomer_kDa / 5, s = 0)
}))
## ΔPrimase: the same recording read against a 31.6 kDa monomer
prim <- tibble::tibble(sample = PRIM, subunits = pro$kDa / 31.6,
                       y = rowMeans(cbind(pro[["014"]], pro[["prior"]])) * 31.6 / 5,
                       s = apply(cbind(pro[["014"]], pro[["prior"]]) * 31.6 / 5, 1, se))

prof <- bind_rows(prof_legacy, prof_single, prim) |>
  filter(sample %in% KS, subunits <= 15.5) |>
  mutate(sample = factor(sample, levels = KS))

A <- ggplot(prof, aes(subunits, y)) +
  ## the six-subunit window, the species the paper is about
  annotate("rect", xmin = 5.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "#EAF1F4", colour = NA) +
  geom_ribbon(aes(ymin = pmax(y - s, 0), ymax = y + s, fill = sample),
              alpha = 0.25, show.legend = FALSE) +
  geom_line(aes(colour = sample), linewidth = 0.4, show.legend = FALSE) +
  facet_wrap(~ sample, ncol = 1, strip.position = "left", scales = "free_y") +
  scale_colour_manual(values = PAL[KS]) + scale_fill_manual(values = PAL[KS]) +
  scale_x_continuous(breaks = c(1, 2, 4, 6, 8, 10, 12, 14)) +
  labs(x = "Apparent subunits per particle", y = NULL,
       title = "Apo mass distributions, 50 nM") +
  theme_twinkle() +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(),
        strip.text.y.left = element_text(angle = 0, hjust = 1))

## ------------------------------- panels B and C: the concentration series ---
ob <- meas("observations.csv")
window_panel <- function(win, ks, title, ymax) {
  d <- ob |> filter(window == win, sample %in% ks) |>
    mutate(sample = factor(sample, levels = ks), se = tidyr::replace_na(se, 0))
  ggplot(d, aes(dose, pct, colour = sample, shape = sample)) +
    geom_line(linewidth = 0.4) +
    geom_errorbar(aes(ymin = pct - se, ymax = pct + se), width = 4, linewidth = 0.3) +
    geom_point(size = 1.1) +
    scale_colour_manual(values = PAL[ks]) +
    scale_shape_manual(values = seq_along(ks)) +
    scale_x_continuous(limits = c(0, 215), breaks = seq(0, 200, 50)) +
    scale_y_continuous(limits = c(0, ymax)) +
    labs(x = "Twinkle (nM hexamer equivalents)", y = "Particles (%)", title = title) +
    theme_twinkle() + theme(legend.position = "right", legend.key.size = unit(3, "mm"))
}
B <- window_panel("six",    c("WT", TAIL, "PPGG", CAP, CTT, ZBD, PRIM),
                  "Six-subunit window", 65)
C <- window_panel("higher", c(CTT, ZBD), "Larger size class", 70)

## ------------------------------------------------ panels D–F: DNA binding --
bp <- fits("binding_points.csv") |> filter(row == "full")
bc <- fits("binding_curves.csv")
bind_panel <- function(sub, title) {
  ks <- c("PPGG", CAP, CTT, ZBD, "WT")
  d <- bp |> filter(substrate == sub, construct %in% ks) |> mutate(se = tidyr::replace_na(se, 0))
  q <- bc |> filter(substrate == sub, construct %in% ks)
  ggplot() +
    geom_hline(yintercept = 0, colour = WTREF, linewidth = 0.3) +
    geom_line(data = q, aes(nM, bound, colour = construct), linewidth = 0.45) +
    geom_errorbar(data = d, aes(nM, ymin = bound - se, ymax = bound + se,
                                colour = construct), width = 6, linewidth = 0.3) +
    geom_point(data = d, aes(nM, bound, colour = construct, shape = construct), size = 1) +
    scale_colour_manual(values = PAL[ks]) + scale_shape_manual(values = seq_along(ks)) +
    scale_x_continuous(limits = c(-8, 405), breaks = seq(0, 400, 100)) +
    scale_y_continuous(limits = c(-0.3, 1.05), breaks = c(0, 0.5, 1)) +
    labs(x = "Twinkle (nM monomer)", y = "Fraction bound", title = title) +
    theme_twinkle() + theme(legend.position = "none")
}
D <- bind_panel("fork",   "Fork DNA")
E <- bind_panel("ssDNA",  "Single-stranded DNA")
Fp<- bind_panel("dsDNA",  "Blunt duplex DNA")

fig <- (A | (B / C)) / (D | E | Fp) +
  plot_layout(heights = c(2.1, 1), widths = c(1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag.position = c(0, 1))
save_figure(fig, "Figure06_assembly_and_binding", 178, 175)
