# R scripts for the figures

One script per figure of the manuscript, each reading the published data tables
and writing a vector PDF and a 300-dpi PNG into `output/`. They are independent
of the Python pipeline that produced the figures in the paper: same data, same
palette, same conventions, written so that a reader can follow every step.

## Running them

```
Rscript figure02_nucleotide_extent_and_speed.R
```

from inside this folder. Each script sources `00_theme_twinkle.R` first, which
holds the palette, the theme and the statistics helpers. Data are read from
`../data/` (the `measurements/`, `fits/` and `structure/` folders of this
delivery); set `TWINKLE_DATA` to point somewhere else.

Packages: **ggplot2, dplyr, tidyr, readr, patchwork, scales, minpack.lm**.

```
install.packages(c("ggplot2","dplyr","tidyr","readr","patchwork","scales","minpack.lm"))
```

Tested with R 4.6.2 on Linux; every script in this folder was run and its
output inspected.

## Which script makes which figure

| Figure | Script | Reads | Covers |
|---|---|---|---|
| 1 | — | — | Construct map and assay schematic: drawn, not plotted. No data to read. |
| 2 | `figure02_nucleotide_extent_and_speed.R` | `measurements/Nucleotides.csv`, `measurements/NucleotideFits.csv` | A–H dose–response (extent and rate), I–J the eight nucleotides at 2 mM, K extent against speed |
| 3 | `figure03_hydrolysis_vs_unwinding.R` | `measurements/Pi.csv`, `measurements/Nucleotides.csv` | A–D phosphate release titrations, E pooled 0.5–2 mM with 95% CI, F hydrolysis against unwinding speed |
| 4 | `figure04_constructs_unwinding.R` | `measurements/variants.csv`, `Nucleotides.csv`, `Primase_wells.csv`, `ConstructFits.csv`, `fits/refits.csv`, `fits/refit_comparison.csv` | A–G one construct per panel, H–I one dose at a time, J the low-UTP end |
| 5 | `figure05_constructs_hydrolysis.R` | `measurements/ATPase.csv`, `fits/refits.csv`, `fits/refit_comparison.csv`, `measurements/variants.csv` | A ATP hydrolysed ± fork DNA, B hydrolysis against the unwinding plateau |
| 6 | `figure06_assembly_and_binding.R` | `measurements/legacy.csv`, `profiles.csv`, `recordings.csv`, `observations.csv`, `fits/binding_points.csv`, `fits/binding_curves.csv` | A mass distributions, B–C the concentration series, D–F binding to fork, ssDNA and duplex |
| 7 | — | — | Catalytic pocket: PyMOL renders with labels. Not a plot. |
| 8 | `figure08_deletions_and_ring.R` | `structure/interface_by_region.csv`, `mass_peak_ratios.csv`, `channel_radius.csv`, `tail_position.csv` | The four quantitative panels. The ring renders in the published figure are PyMOL images. |
| 9 | `figure09_dcap_prediction.R` | `structure/dcap_geometry.csv`, `ring_geometry.csv`, `dcap_rmsd.csv`, `dcap_interface.csv`, `dcap_pocket_contacts.csv`, `dcap_sites.csv` | C–G. Panels A and B of the published figure are PyMOL renders of the predicted ring and site. |
| 10 | — | — | Final model: a drawing. |

Figures 1, 7 and 10, and the render panels of 8 and 9, are images rather than
plots: there is no table behind them to re-plot, so no R script claims to
reproduce them.

## How the fits were obtained

Short answer to a fair question: **nothing is optimised for appearance, and R²
is reported rather than targeted.**

* Every fit minimises the **sum of squared residuals** (equivalently, maximises
  R²) over the **individual replicate measurements** — not over the means, so a
  dose with three wells carries three times the weight of a dose with one.
* The optimiser is bounded least squares (`scipy.optimize.least_squares` for
  the published fits, `minpack.lm::nlsLM` where a script refits here). Several
  deterministic starting points are tried and the lowest residual sum is kept.
  That guards against a local minimum; it is not a way to pick a prettier
  answer.
* Parameters are bounded to what the assay can mean: floor −10 to 120%,
  plateau 0 to 300% (or 100% where a script says so), K1/2 0.0001 to 100 mM,
  Hill coefficient 0.2 to 12. When an estimate lands on a bound it is reported
  as unresolved, not as a number — ΔZBD is the case in point.
* **Which model to draw is decided by AICc, not by R².** Five models are fitted
  to every titration: a constant, a hyperbola through zero, a hyperbola with a
  floor, a Hill equation through zero, and a Hill equation with a floor. The
  one with the lowest AICc is the one shown. All five, with their ΔAICc and R²,
  are in `fits/refit_comparison.csv` and in Supplementary Table S13.
* Uncertainties are the **fit standard errors** from the Jacobian,
  (JᵀJ)⁻¹·RSS/(n − p). Endpoint fits also carry **600 bootstrap resamples drawn
  within each dose**, and those percentile intervals are the ones quoted as
  95% intervals.
* Nothing is excluded: no outlier rejection, no trimmed replicates, no dropped
  doses. Every well appears in the figures as a faint dot.
* Curves are drawn only over the measured range, 62.5 µM to 8 mM. The dotted
  leader from the origin to the first measured point marks a region where
  nothing was measured.
* Where a constant ranks first (Δcap, ΔCTT), a flat mean is drawn instead of a
  curve, because fitting a Hill equation there would invent a midpoint the data
  do not contain.

## One difference from the manuscript figures

`figure04_constructs_unwinding.R` draws **Δtail anchored at the origin**, as
asked on 26 December 2026: the script refits it in R with the floor fixed at
zero and the plateau capped at 100%. The manuscript still shows the AICc-best
fit, which has a free floor. The two differ, and not only in looks:

| | floor free (manuscript) | through the origin (this script) |
|---|---|---|
| floor | 17.4 ± 2.2 % | 0, fixed |
| plateau | 72.3 ± 3.7 % | 100 % at the cap (110 ± 41 % uncapped) |
| K1/2 | 1.45 ± 0.17 mM | 1.87 ± 1.79 mM |
| Hill coefficient | 2.6 ± 0.7 | 0.71 ± 0.20 |
| R² | 0.94 | 0.86 |
| ΔAICc | 0 (best of five) | +15 |

`figure05_constructs_hydrolysis.R` is **not** changed to match: its panel B
still places Δtail at the plateau the manuscript reports (72.3 ± 3.7%), because
the origin fit has no determined plateau to place. If the origin fit is adopted
for the paper, that panel, Table 2 and the Results text all change with it.

The cost of passing through the origin is the cooperativity and the plateau:
the lowest dose measured, 62.5 µM, already unwinds 16–21% of the fork, and
nothing below it was measured. The constant `THROUGH_ORIGIN` at the top of that
script lists which constructs are anchored, so the choice is one line to change.
