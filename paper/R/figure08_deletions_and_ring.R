# ============================================================================
#  Figure 8 — What the deletions take away from the ring
#  (the quantitative panels; the structure renders in the published figure are
#   PyMOL images and are not reproduced here — see README.md)
#
#  WHAT THE FIGURE SAYS
#  Panel A: the subunit–subunit interface, broken down by the region each
#  buried surface belongs to, so one can see what a deletion removes from it.
#  Panel B: in mass photometry, the extra species sits at about twice the ring.
#  Panel C: the radius of each residue from the ring axis, which shows where
#  the central channel is and what lines it. Panel D: where the cap and tail
#  residues sit in the predictions, as radius and as distance to the
#  DNA-binding residues — they take no settled position.
#
#  DATA (all computed from structures, not measured in the laboratory)
#   structure/interface_by_region.csv  interface, chain, role (cis/trans),
#                                      region, buried_A2, contact_atoms
#   structure/mass_peak_ratios.csv     construct, lower_peak, upper_peak,
#                                      ratio, ratio_to_main (in subunits)
#   structure/channel_radius.csv       structure, chain, human_resSeq, region,
#                                      radius_A, axial_A
#   structure/tail_position.csv        model, chain, human_resSeq, radius_A,
#                                      min_dist_to_DNA_binding_residues_A
#
#  WHAT THESE NUMBERS ARE AND ARE NOT
#  They are measured on AlphaFold3 predictions and on the deposited 8E2L
#  structure. A prediction is a hypothesis about a conformation, not an
#  experimentally established one, and nothing here is presented as a measured
#  structure of these constructs.
#
#  USAGE   Rscript figure08_deletions_and_ring.R
#  OUTPUT  output/Figure08_deletions_and_ring.{pdf,png}
# ============================================================================

source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])), "00_theme_twinkle.R"))

## region colours: the domain scheme used by the construct maps in Figure 1
DOM <- c(ZBD = "#77B6C8", RPD = "#45778D", linker = "#CAD4E0",
         helicase = "#F5DF92", cap = "#96B218", tail = "#E48A7A")
REG <- names(DOM)

## -------------------------------- panel A: what the interface is made of ---
## Each of the six interfaces buries surface from both subunits. Summing by
## region and averaging over the six gives the composition of one interface.
ia <- strc("interface_by_region.csv") |>
  filter(region %in% REG) |>
  group_by(interface, region, role) |>
  summarise(buried = sum(buried_A2), .groups = "drop") |>
  group_by(region, role) |>
  summarise(buried = mean(buried), .groups = "drop") |>
  mutate(region = factor(region, levels = REG))

A <- ggplot(ia, aes(buried, region, fill = region, alpha = role)) +
  geom_col(width = 0.68, position = position_dodge(width = 0.72)) +
  scale_fill_manual(values = DOM, guide = "none") +
  ## cis is the subunit's own face, trans the face it presents to its neighbour
  scale_alpha_manual(values = c(cis = 1, trans = 0.55)) +
  scale_y_discrete(limits = rev(REG)) +
  labs(x = expression("Buried surface per interface ("*ring(A)^2*")"), y = NULL,
       title = "What the subunit–subunit interface is made of") +
  theme_twinkle() + theme(panel.grid.major.y = element_blank(),
                          legend.position = "bottom", legend.key.size = unit(3, "mm"))

## ------------------------------ panel B: the extra species is twice a ring --
## mass_peak_ratios.csv holds one row per pair of peaks. `ratio` is the upper
## peak divided by the lower one, in subunits; `ratio_to_main` is a NOTE, not a
## number — it marks the rows that compare the largest species with the ring.
## Those are the rows this panel is about: in ΔCTT and ΔZBD the extra species
## sits at about twice the ring, which is what a dimer of rings would give.
mr <- strc("mass_peak_ratios.csv") |>
  filter(!is.na(ratio_to_main)) |>
  mutate(label = paste0(construct, ": ", lower_peak, " \u2192 ", upper_peak, " subunits"))

B <- ggplot(mr, aes(ratio, label)) +
  ## a dimer of rings would fall on this line
  geom_vline(xintercept = 2, colour = WTREF, linewidth = 0.4, linetype = "dashed") +
  geom_segment(aes(x = 0, xend = ratio, y = label, yend = label, colour = construct),
               linewidth = 0.4, show.legend = FALSE) +
  geom_point(aes(colour = construct), size = 1.8, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.2f", ratio)), nudge_x = 0.1, size = 2.1,
            colour = "black", hjust = 0) +
  scale_colour_manual(values = PAL[unique(mr$construct)]) +
  scale_x_continuous(limits = c(0, 2.8)) +
  labs(x = "Largest species ÷ ring species (subunits)", y = NULL,
       title = "The extra species is twice the ring") +
  theme_twinkle() + theme(panel.grid.major.y = element_blank())

## ------------------------------------ panel C: the radius of every residue --
cr <- strc("channel_radius.csv") |>
  filter(grepl("^AF3", structure), region %in% REG) |>
  group_by(human_resSeq, region) |>
  summarise(radius = mean(radius_A), lo = min(radius_A), hi = max(radius_A),
            .groups = "drop")
C <- ggplot(cr, aes(human_resSeq, radius)) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = region), alpha = 0.3, show.legend = FALSE) +
  geom_line(aes(colour = region, group = 1), linewidth = 0.4, show.legend = FALSE) +
  scale_colour_manual(values = DOM) + scale_fill_manual(values = DOM) +
  labs(x = "Residue (human numbering)", y = expression("Radius from the ring axis ("*ring(A)*")"),
       title = "Where the channel is") +
  theme_twinkle()

## ---------------------------------- panel D: the cap and tail have no seat --
tp <- strc("tail_position.csv") |>
  mutate(sample = sub("^.*?/", "", model), sample = sub("/.*$", "", model))
D <- ggplot(tp, aes(radius_A, min_dist_to_DNA_binding_residues_A)) +
  geom_point(aes(colour = human_resSeq), size = 0.7, alpha = 0.8) +
  scale_colour_gradient(low = DOM[["cap"]], high = DOM[["tail"]],
                        name = "residue") +
  labs(x = expression("Radius from the ring axis ("*ring(A)*")"),
       y = expression("Distance to DNA-binding residues ("*ring(A)*")"),
       title = "The tail has no settled position") +
  theme_twinkle() + theme(legend.position = "right",
                          legend.key.height = unit(6, "mm"),
                          legend.title = element_text(size = 6, colour = "black"))

fig <- (A | B) / (C | D) + plot_annotation(tag_levels = "A") &
  theme(plot.tag.position = c(0, 1))
save_figure(fig, "Figure08_deletions_and_ring", 178, 120)
