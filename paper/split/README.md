# The one paper, split in two

Built by `paper/scripts/build_split.py` from the accepted (clean) manuscript and supplement.
`paper/scripts/split.py` holds the allocation and the prose the split needs. The one-paper
documents in `paper/manuscript/` are untouched and remain the source.

## Paper 1 — coupling
*Nucleotide hydrolysis does not predict DNA unwinding: the C-terminal cap and distal tail set the output of human Twinkle*
31 pages, 7 figures, 4 tables, 28 references; supplement 28 pages, S1–S16, Tables S1–S9.

| new | was | content |
|---|---|---|
| Figure 1 | Figure 1 | constructs and assays |
| Figure 2 | Figure 2 | nucleotide series, extent and speed |
| Figure 3 | Figure 3 | phosphate release against unwinding |
| Figure 4 | Figure 4 | constructs in UTP |
| Figure 5 | Figure 5 | construct ATP hydrolysis |
| Figure 6 | Figure 7 | the nucleotide pocket |
| Figure 7 | Figure 9 | the cap-less prediction |
| Tables 1–4 | Tables 1–4 | unchanged |
| S1–S5 | S1–S5 | gels, trap, time courses, phosphate standard, two readouts |
| S6, S7, S8 | S8, S9, S10 | protein titration rates and endpoints, rates against UTP |
| S9–S16 | S22–S29 | alanine panel, conservation, usage indices, model comparison, pocket geometry |
| Tables S1–S9 | S1, S2, S5, S8, S10–S14 | |

## Paper 2 — assembly and gating
*Ring assembly and fork capture gate the activation of human Twinkle*
18 pages, 5 figures, no tables, 25 references; supplement 22 pages, S1–S12, Tables S1–S8.

| new | was | content |
|---|---|---|
| Figure 1 | Figure 6 | oligomers and DNA binding |
| Figure 2 | Supplementary Figure S17 | what DNA and UTP do to the distributions |
| Figure 3 | Supplementary Figure S7 | both fork binding series |
| Figure 4 | Figure 8 | what each deletion removes from the ring |
| Figure 5 | Figure 10 | the loading and activation model |
| S1–S2 | S1, S6 | gels, the binding assay |
| S3–S12 | S11–S16, S18–S21 | the mass photometry series |
| Tables S1–S8 | S1, S2, S3, S4, S6, S7, S9, S14 | |

Two supplementary figures were promoted into the main text, images and all; they are cut from the
supplement, and every reference to them in both documents now reads as a main figure (in the
supplement, "Figure 3 of the main text"). They are numbered in the order the Results discuss them,
so the methods cite Figure 3 before Figure 2.

## What the split required
- Each paper cites the other as a companion manuscript; the entry is a placeholder until the
  second paper has a journal, a volume and pages.
- Paper 2 carries a new title, abstract, keywords, introduction, a Results opening, a discussion
  opening and a conclusion. Everything else is the one paper's own text, renumbered.
- Paper 1 keeps its title and loses the assembly and binding material; three sentences now point
  to the companion for a number that lives there.
- Figure files are not re-exported per paper: `deliverables/main/figures` and
  `deliverables/supp/figures` still hold every vector under the one-paper numbering, and the
  tables above are the mapping.

## Read-through, 27 December 2026
Both drafts were read end to end. Nine sentences were repaired, all of them in `split.py`
(`SUB` and `REPLACE`), so a rebuild reproduces them:

Paper 1
- "fork DNA moved the two distributions in opposite directions (see below)" pointed at the mass
  photometry section, now in paper 2; it cites the companion instead.
- Limitations said "neither filter binding nor mass photometry establishes that Twinkle encircled a
  particular strand"; paper 1 runs neither assay, so it now reads "no assay reported here or in the
  companion manuscript".

Paper 2
- Methods opened "For the unwinding and hydrolysis assays, we used a fork"; paper 2 runs neither, so
  the fork is introduced as the companion's substrate, and the Cy5/BHQ2 sentence is gone.
- Three methods passages that belong to paper 1 were cut: the aromatic-ring distances, the Δcap
  AlphaFold3 prediction, and the nucleotide-usage worksheet.
- "Because loss of unwinding could equally follow from a failure to form rings" leaned on a
  paragraph paper 2 does not carry; it now reads "Because a construct that cannot unwind may have
  failed to form rings in the first place".
- "more fork DNA than WT" now cites the companion.
- The heading "Hydrolysis, assembly and binding sort the constructs into three groups" became
  "Assembly, binding and the reported hydrolysis sort the constructs into three groups", since the
  hydrolysis is the companion's.

Both papers, and the one-paper version as well
- The model figure's steps read "(3) One route … (2) Nucleotide site … (1) The distal tail": the
  citation-renumbering pass had treated the step markers as citations. They are now "Step 1.",
  "Step 2." and "Step 3." in `build_manuscript.py`, which the pass cannot match. This was a bug in
  the single manuscript too, and it is fixed there.

## The promoted figures, 28 December 2026
Paper 2's Figures 2 and 3 are no longer the supplement's renderings. `paper/scripts/figs_promoted.py`
re-exports them at main-figure size from the colour versions, so they carry the paper's ink rather
than the supplement's black labels, and scales the type up by exactly what the document scales the
canvas down, so the labels land at 7 pt like every other main figure:

| Paper 2 | Was | Width | Labels |
|---|---|---|---|
| Figure 2 | Supplementary Figure S17 (`FigS11`) | 123 → 155 mm | 4.9 → 7.0 pt |
| Figure 3 | Supplementary Figure S7 (`FigS07`) | 170 → 178 mm | 6.4 → 7.0 pt |

Scaling type in a converted vector moves text that was placed by hand: these files split a legend
row such as "UTP + ssDNA (1)" into three text elements at fixed x, and right-align the y-axis
numbers by their x. The script works out each element's alignment from the file itself and keeps it,
so rows reflow from their left edge and columns of numbers keep their right edge. Both figures were
rendered and checked by eye afterwards. `build_split.py` embeds them at the widths in
`paper/figures/promoted/sizes.json`; the supplement of the one paper still uses the black-label
versions, as its own rule asks.

## Not done
- The two drafts have not been read again after these repairs.
- Figure 2 is a full-page figure, so its legend falls on the following page.
- Figure 2 keeps the vertical reference lines at 1, 2, 4, 6 and 12 apparent subunits that the
  archive figure draws. They mark subunit positions rather than ruling the panel, but they are the
  only lines of that kind in either paper's main figures.
