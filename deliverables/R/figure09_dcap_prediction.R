# ============================================================================
#  Figure 9 — The Δcap prediction, panel by panel
#  (the two structure renders of the published figure are PyMOL images and are
#   not reproduced here — see README.md)
#
#  WHAT THE FIGURE SAYS
#  AlphaFold3 was asked for the Δcap hexamer with six UTP and six Mg, and with
#  six GTP and six Mg, and the result is compared with matched wild-type
#  predictions run the same way. Panel C: every interface is a flat 60° step,
#  so the ring stays closed and six-fold. Panel D: how far the motor core moves
#  from the matched wild type, against the spread among wild-type predictions
#  themselves, which is the only baseline that makes the number readable.
#  Panel E: what each interface is made of, by region. Panel F: which residues
#  touch the nucleotide across all sites. Panel G: the distances inside the
#  site, per nucleotide.
#
#  DATA (every number comes from predictions)
#   structure/dcap_geometry.csv        job, model, pair, rotation_deg, rise_A,
#                                      ring_size_if_closed, ring_cycle
#   structure/ring_geometry.csv        the same measures for 8E2L, as reference
#   structure/dcap_rmsd.csv            motor_core_rmsd_A against each reference
#   structure/dcap_interface.csv       buried_A2 by job, interface, role, region
#   structure/dcap_pocket_contacts.csv job, role, residue, region, pct_of_sites
#   structure/dcap_sites.csv           one row per site: the distances in Å
#
#  THE CAVEAT THAT TRAVELS WITH THIS FIGURE
#  These are predictions, not experimental structures, and the confidence in
#  the regions that matter most (the flexible C-terminal residues) is modest.
#  The figure is a hypothesis about what losing the cap does to the site, and
#  the text says so wherever it uses these numbers.
#
#  USAGE   Rscript figure09_dcap_prediction.R
#  OUTPUT  output/Figure09_dcap_prediction.{pdf,png}
# ============================================================================

source(file.path(dirname(sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])), "00_theme_twinkle.R"))

## Jobs are named "Δcap UTP", "WT GTP" and so on. The hue carries the
## nucleotide, as everywhere else in the paper; the wild-type job of a pair is
## drawn in a lighter tint of the same hue, so that a Δcap job and its matched
## wild type can be told apart in panels that have no second encoding.
job_colour <- function(j) {
  n <- sub("^.*?([A-Za-z]+TP).*$", "\\1", j)
  base <- if (n %in% names(PAL)) PAL[[n]] else INK
  if (grepl("^WT", j)) shade(base, 3, 3) else base
}

g  <- strc("dcap_geometry.csv")
rg <- strc("ring_geometry.csv") |> filter(grepl("^8E2L", structure))

## ------------------------------- panel C: every interface is a 60° step -----
C <- ggplot(g, aes(rotation_deg, rise_A)) +
  ## the ideal closed six-fold ring: 60° per step, no rise
  annotate("rect", xmin = 59, xmax = 61, ymin = -0.5, ymax = 0.5,
           fill = "#EAF1F4", colour = NA) +
  geom_point(aes(colour = job, shape = grepl("^WT", job)), size = 1.4, alpha = 0.9) +
  scale_colour_manual(values = setNames(sapply(unique(g$job), job_colour), unique(g$job))) +
  scale_shape_manual(values = c(`TRUE` = 1, `FALSE` = 19),
                     labels = c(`TRUE` = "WT", `FALSE` = "Δcap"), name = NULL) +
  labs(x = "Rotation between neighbours (°)", y = expression("Rise ("*ring(A)*")"),
       title = "Every predicted interface is a flat 60° step") +
  theme_twinkle() + theme(legend.position = "right")

## ------------------------- panel D: movement against the WT-to-WT spread ----
## A difference is only meaningful next to the spread among wild-type
## predictions themselves, so both are drawn on the same axis.
r  <- strc("dcap_rmsd.csv")
rD <- r |> mutate(kind = ifelse(grepl("^WT", job), "WT vs WT", "Δcap vs WT"))
D <- ggplot(rD, aes(motor_core_rmsd_A, kind)) +
  geom_point(aes(colour = job), size = 1.5, alpha = 0.9,
             position = position_jitter(height = 0.12, width = 0)) +
  scale_colour_manual(values = setNames(sapply(unique(rD$job), job_colour), unique(rD$job))) +
  labs(x = expression("Motor-core RMSD to the matched wild type ("*ring(A)*")"), y = NULL,
       title = "Deviation, against the wild-type-to-wild-type baseline") +
  theme_twinkle() + theme(panel.grid.major.y = element_blank(),
                          legend.position = "right")

## ----------------------------------------- panel E: interface by region -----
DOM <- c(ZBD = "#77B6C8", RPD = "#45778D", linker = "#CAD4E0",
         helicase = "#F5DF92", cap = "#96B218", tail = "#E48A7A")
i <- strc("dcap_interface.csv") |>
  group_by(job, region) |>
  ## six interfaces per model, averaged over the models of that job
  summarise(buried = sum(buried_A2) / (6 * length(unique(model))), .groups = "drop") |>
  filter(region %in% names(DOM)) |>
  mutate(region = factor(region, levels = names(DOM)))
E <- ggplot(i, aes(buried, job, fill = region)) +
  geom_col(width = 0.68) +
  scale_fill_manual(values = DOM) +
  labs(x = expression("Buried surface per interface ("*ring(A)^2*")"), y = NULL,
       title = "Interface by region") +
  theme_twinkle() + theme(panel.grid.major.y = element_blank(),
                          legend.position = "right")

## ---------------------------- panel F: who touches the nucleotide, and how --
## Only residues that reach a third of the sites are labelled; below that the
## contact is occasional and the figure would read as noise.
p <- strc("dcap_pocket_contacts.csv") |> filter(pct_of_sites >= 33)
F_ <- ggplot(p, aes(pct_of_sites, factor(residue), colour = job, shape = role)) +
  geom_point(size = 1.4, alpha = 0.9) +
  scale_colour_manual(values = setNames(sapply(unique(p$job), job_colour), unique(p$job))) +
  scale_shape_manual(values = c(cis = 19, trans = 1)) +
  labs(x = "Share of sites in contact (%)", y = "Residue",
       title = "Residues that touch the nucleotide") +
  theme_twinkle() + theme(panel.grid.major.y = element_blank(),
                          legend.position = "right", legend.box = "vertical")

## -------------------------------- panel G: the distances inside the site ----
s <- strc("dcap_sites.csv") |>
  select(job, ligand, `K421-phosphate` = `K421_NZ-phosphate`, `E445-PG`,
         `D516-Mg`, `H558-gamma`, `R601-base`, `F621-base`, `R609t-gamma`) |>
  tidyr::pivot_longer(-c(job, ligand), names_to = "contact", values_to = "d") |>
  filter(is.finite(d))
G <- ggplot(s, aes(d, contact, colour = job)) +
  geom_point(size = 1.2, alpha = 0.85,
             position = position_jitter(height = 0.14, width = 0)) +
  scale_colour_manual(values = setNames(sapply(unique(s$job), job_colour), unique(s$job))) +
  labs(x = expression("Distance ("*ring(A)*")"), y = NULL,
       title = "Distances in the site, per nucleotide") +
  theme_twinkle() + theme(panel.grid.major.y = element_blank(),
                          legend.position = "right")

fig <- (C | D) / (E | F_) / G +
  plot_annotation(tag_levels = list(c("C", "D", "E", "F", "G"))) &
  theme(plot.tag.position = c(0, 1))
save_figure(fig, "Figure09_dcap_prediction", 178, 175)
