# Twinkle manuscript package

Five folders. One paper, one supplement: there is no split version. Everything here is generated from
`paper/scripts/`; nothing in `inputs/` was modified.

| folder | what is in it |
|---|---|
| `main/` | the manuscript (tracked `.docx`, clean PDF, NAR-style mock PDF) and main Figures 1–10 |
| `supp/` | the matched supplement (Figures S1–S29, Tables S1–S14) and its figures |
| `data/` | `measurements/` the assay CSVs the plots read, `fits/` the fitted parameters, `structure/` the values behind Figure 8 |
| `plots/` | the scripts that draw every figure and build the documents; `structure/` holds the deletion analysis |

Figure numbering follows the reorganized manuscript: **Figure 8** is the deletion and ring geometry figure,
**Figure 9** the Δcap prediction and **Figure 10** the model.

Each figure is here four times: `.pdf` (vector, for the journal), `.svg` (vector, for any editor), `.png` (raster preview)
and `.ai`. The `.ai` file is the same PDF bytes under the extension Illustrator opens by default — Illustrator reads and
edits it normally, but it is not native Illustrator format, so send the `.pdf` to a journal. The 3D renders inside
Figures 7, 9 and 10 stay high-resolution raster inside the vector page; their labels are editable text.

`R/` holds one annotated R script per plotted figure, with the figures they produce in `R/output/`. They read the
tables in `data/` and need ggplot2, dplyr, tidyr, readr, patchwork, scales and minpack.lm; `R/README.md` says which
script makes which figure, how the fits were obtained, and where the Δtail curve differs from the manuscript.

Rebuild everything: `/opt/mamba/envs/twinkle-md/bin/python paper/scripts/95_package.py --force`

`R/` is the fifth folder: one annotated script per plotted figure (see below).

The simulation section of the manuscript is still a marked placeholder: no production MD has been run.
