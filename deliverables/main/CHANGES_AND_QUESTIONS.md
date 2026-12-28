# What changed in the paper, and what only you can answer

Files in this folder
- `TWINKLE_manuscript_reorganized.docx`: your text with my edits as tracked changes (author "Claude"). Your comments are still in place.
- `TWINKLE_supplement_matched.docx`: same S numbers, matched figures, new S32–S35 and Table S12.
- `*_clean.pdf`: both files with all changes accepted, for reading.

Your originals in `inputs/paper_archive/` are untouched.

## Numbers that changed (refit)

| Construct | Before | Now | Why |
|---|---|---|---|
| Δtail plateau | 82.4 ± 6.7% | **72.3 ± 3.7%** | the old hyperbola was forced through zero and missed the sigmoid rise |
| Δtail K1/2 | 1.08 mM | **1.45 ± 0.17 mM** | same |
| Δtail Hill coefficient | fixed at 1 | **2.6 ± 0.7** | cooperative, as you suspected |
| Δtail low-UTP floor | fixed at 0 | **17.4 ± 2.2%** | WT is about 3% |
| Δtail / WT plateau | 1.9-fold | **1.7-fold** | |
| PPGG plateau | 22.8 ± 2.5% | **19.2 ± 0.9%** | also cooperative, nH 4.3 ± 1.3 |
| PPGG K1/2 | 1.13 mM | **1.35 ± 0.15 mM** | |
| ΔZBD | plateau 29.1%, K1/2 0.029 mM | **mean 28.4 ± 0.9%, no K1/2** | it is a step between the two lowest doses |
| Δcap, ΔCTT | not resolved | mean 8.3% and 2.2% | a constant is the best model |

WT did not change. Its Hill coefficient (2.6 ± 1.1) is loosely constrained because one replicate is consistently higher (bootstrap range 0.6–8.3). So the data show **no detectable difference** in cooperativity between Δtail and WT; they do not show that the two are equal.

## New order

| New figure | Was | Content |
|---|---|---|
| 1 | 1 | constructs, cap sequence, assays (redrawn as vectors) |
| 2 | 2 + 3 | extent and speed for the eight nucleotides |
| 3 | 5 | hydrolysis, plus hydrolysis against unwinding |
| 4 | 4 | construct unwinding, refitted |
| 5 | 10 | construct hydrolysis, plus hydrolysis against unwinding |
| 6 | 7 + 6 | assembly, then DNA binding |
| 7 | 8 | pocket with both phenylalanines and both prolines |
| 8 | 9 | model (redrawn) |

Moves (these are not tracked): the 2′-OH section now follows the unwinding data; construct hydrolysis follows construct unwinding; assembly comes before binding; the three-group summary closes the construct section; one discussion paragraph moved up from "Implications".

Left out of the main figures: the bars at 62.5 µM for the eight nucleotides (now in S23), the highest observed rate per nucleotide (old 3E), the run-normalized hydrolysis (old 10B) and the zoomed binding panels (old 6, lower row).

## Questions only you can answer
1. **ΔPrimase boundaries** and **what ΔPP is**. Both are marked in Figure 1.
2. **Δcap mass photometry.** Your text called it a placeholder, but the archive has four exports from 16 December (runs 006, 009, 012, 015). Figure 6 uses them. Are they final?
3. **WT and construct series UTP assay.** The concentration difference in your notebook is still unresolved, and it affects every Δtail / WT comparison.
4. **R601.** In the AlphaFold3 pockets R601 overlaps the base (2.2–2.6 Å for GTP), so I wrote that its predicted contacts should not be interpreted. Do you agree?
5. **Proline clades.** I removed the unfinished sentence. It needs `prolines_by_clade.csv` from Arturo.
6. **Second Δtail series**: is it the same construct?
7. Gel in S1 lacks Δcap. Funding, data availability and acknowledgements are empty.

## Experiment that would help most
A Δtail and WT titration on the same plate that includes 0 µM UTP. It would show whether the 17% floor needs nucleotide and would settle the plateau comparison.

## Figures
All are in `paper/figures/` and `paper/figures/supp/` as SVG, PDF and PNG. Plots, drawings and labels are vectors. The 3D protein renders inside Figure 7 and S33 are 600-dpi images with vector labels. S12–S18 existed only as pictures, so I traced them: shapes are vectors, but their text is outlines and cannot be retyped. The S1 gel is your original photo.

---

## Second pass, 25 December 2026: the deletion constructs, measured on the structures

**New Figure 8** (`figures/variants/Fig_variants.*`), with the model figure returning to its original number, Figure 9.
Nothing else was renumbered. Panels: what the subunit interface is made of; the mass photometry peaks with the
larger-to-ring ratio; where each region sits on the ring; how far the distal tail moves between AlphaFold3 models.

**New Results section** before the simulation placeholder, "The deletions remove little of the subunit interface and
lie on opposite faces of the ring", four paragraphs. The numbers in it:

| statement | value | source |
|---|---|---|
| surface buried between neighboring subunits | 5,627 Å² | Shrake–Rupley on the relaxed model |
| share contributed by each deleted region | ZBD 3.0 %, tail 3.3 %, cap 1.3 %, ΔCTT 4.6 % | same |
| rotation between adjacent subunits | 59.8–60.5° (model, flat), 58.3–58.9° with 4.9 Å rise (8E2L) | Cα superposition |
| rotation a ring of 11 or 13 would need | 32.4°, 26.8° | 360/n |
| position along the ring axis | ZBD +28 Å, cap −30 Å, tail −61 Å | median Cα |
| surface Δcap uncovers | +247 Å² per subunit | SASA difference, neighbours fixed |
| nearest cap atom to the ssDNA of 8E2L | 23.9 Å | 8E2L |
| cap residues within 4.5 Å of the nucleotide | K623, L626, F628 | prepared models |
| tail distance from the axis, model to model | medians 17–75 Å | 15 AlphaFold3 models |

**New Methods paragraph** after the structural methods, describing how those were measured.

**Two sentences added to the Discussion**: the rotation argument under the stacked-ring paragraph, and the opposite-face
point where ΔZBD and ΔCTT pairing is discussed.

Three things to decide:

1. **Where the analysis scripts and tables will be deposited.** Data availability is still blank, so the Methods
   paragraph stops short of naming a repository. Tell me where and I will add the sentence.
2. **Whether this belongs in the main text at all.** It is structure analysis, not new experiment. If a reviewer would
   rather have it as supplementary, the same figure and text move to the supplement in one pass.
3. **Δcap has no model.** Its deletion is internal and leaves an 18.5 Å gap; a prediction of the Δcap sequence would
   complete the set.

The tracked-change check reports that the document no longer matches the original once changes are removed. That is
the section and figure reordering, which Word cannot record as a tracked edit; it was true of the first pass as well.
Every text change is tracked and attributed, and every figure is swapped in place.

### Reference pass, 25 December 2026

Checked all 33 entries against PubMed: first author, author count, year, journal, volume, pages or article number and DOI
match the record in every case. Three things changed in the file:

1. **Numbering now follows first citation.** 17 of the 33 were out of order; the original file was numbered the same way,
   so this is not an artefact of the reorganization. 34 in-text citation groups were rewritten, each as a tracked change,
   and the reference paragraphs were moved into the new order. The equation numbers in Methods were left alone.
2. **Author lists cut to the first three plus et al. from four authors on**, which is the journal's rule; the file had been
   listing up to seven. Twelve entries changed.
3. **Two DOIs** had lowercase JBC prefixes and now read `M110` and `M111`.

Two things I did not change: reference 26 (Spinks 2026, *Nat. Commun.* 17) carries article number 5358, which the PubMed
record does not list, and reference 3 (Spelbrink 2001) has a published correction, *Nat. Genet.* 29, 100, which you may or
may not want to cite.

The renumbering is recomputed from the document on every build, with an assertion that the final order is 1…33, so moving
a section again cannot silently break it.

### Δcap predictions, 26 December 2026

You sent two AlphaFold3 jobs for Δcap, with six UTP or six GTP and six Mg. They are now a Results section of their own
("The predicted ring survives the loss of the cap, and the chain beyond it covers the site"), a new **Figure 9**, a
Methods sentence, and five analysis tables in `analysis/variants/dcap_*.csv`. The model figure moved from 9 to 10, and
the two in-text references to it were renumbered; one of them pointed at the model where it meant the construct series,
and now reads Figure 4. Full account in `reports/DCAP_AF3.md`.

**The construct boundary, settled from your annotation.** Δcap and ΔCTT both keep N622 and cut from K623, so the text
stays at 623–632 and 623–684 and the ten-residue cap stays a ten-residue cap. I had briefly changed those three places
to 622 and have put them back; the figures and the surface number (247 Å² per subunit) are back to the 623 boundary too.

What does differ is the prediction: both AlphaFold3 jobs delete **622–632**, one residue more than the protein, so the
models join F621 to N633 while the construct joins N622 to N633. The Results and the Figure 9 legend now say this.
Nothing measured here sits on N622 — it is at the edge of the deletion, not in the nucleotide site. You chose on
26 December to keep these models rather than predict the exact sequence, so the difference is stated in the text and in
the legend and no new job is pending. If a reviewer asks, the answer is one AlphaFold3 run.

Two things still need your word:

1. **The UTP comparison is not matched.** The Δcap jobs contain no DNA, while the wild-type UTP job carries a fork. The
   text therefore leans on the GTP pair, which is matched. If you want the UTP comparison in the figure, the clean way is
   a wild-type UTP job without DNA.
2. **The ZBD result.** In the predictions the ZBD takes over a large share of the subunit interface in Δcap (945 Å²
   against 113 Å²), with the RPD falling. It reproduces across all five models of both jobs, but the ZBD is the least
   confident region in every model (pLDDT 61–63). It is in the text as a measurement, not as a claim. Say if you would
   rather it came out.

This also closes D15: a Δcap system for simulation can be built from the predicted coordinates, the same way as ΔZBD,
ΔCTT and Δtail. It would carry the extra deleted residue, which is the same caveat the figure already carries.


## Supplementary clean-up and reagents, 26 December 2026

**Figures.** Six of the 35 went, none of them cited in the main text: old S23 and S24 (re-plots of the Figure 2 endpoint
data), S31 (a re-plot of Figure 6), S12 and S13 (exploratory equilibrium fits and per-recording quotients, whose numbers
stay in Tables S4 and S6) and S18 (the two-dimensional pocket map, superseded by Figure 7 and Supplementary Figure S29).
The remaining 29 are numbered in the order they appear, so S1–S29 now runs straight through the document. Every label,
axis and legend entry in them is black; the construct and nucleotide colors stay on the marks and match the main figures.

**Tables.** The a/b split is gone: old S2a and S2b are now S2 and S3, and everything after shifts by one, ending at the
model comparison (S13). New **Supplementary Table S14** lists the chemicals, built from your inventory export of
25 December 2026. It carries CAS numbers for all 19 reagents the inventory holds and a supplier for the two that record
one. The export has no lot numbers and no entry for the CircleGrow broth (already cited in the Methods), IPTG, lysozyme,
ULP1, hydroxyapatite or the nucleotides; those six lines need your purchase records, and nothing was inferred.

**Margin notes.** Nine notes that explained work rather than asking for something were removed from the manuscript. What
they said is in this file: the title change, the Methods paragraph for the structural measurements, the Δtail refit, the
R601 overlap in the predictions, the moved paragraph, the removed Δcap mass-photometry note and the PubMed reference
audit. Two notes stay, because only you can answer them: define ΔPP, and give the ΔPrimase boundaries. Both also appear
in red on Figure 1.
