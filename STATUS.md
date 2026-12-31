# Status

Updated 26 December 2026. Nothing has been run on a GPU; no production simulation exists.

## Done
| Part | State | Where |
|---|---|---|
| Manuscript context and inputs | complete, 195 input files hashed | `MANUSCRIPT_CONTEXT.md`, `manifest.yaml` |
| Structure validation | complete | `reports/STRUCTURE_VALIDATION.md`, `analysis/validation/` |
| Force field and nucleotide parameters | complete, 14 tests pass | `parameters/`, `tests/test_parameters.py` |
| Five matched systems, solvated | complete: 522,000 atoms each, identical protein coordinates, net charge 0 | `structures/`, `simulations/{cond}/system.cif` |
| Single-point check of every system | complete: energies finite, about 1,200 atoms above 10⁵ kJ/mol/nm, as expected before minimization | `simulations/{cond}/static_check.json` |
| Pilot workflow, QC, Slurm scripts | written; the end-to-end test on a small system passes (7 tests, 11 min) | `scripts/12_run.py`, `13_qc.py`, `hpc/`, `tests/test_workflow.py` |
| Analysis, figures, movies | written; figures and movies refuse to run without 15 finished production runs | `scripts/30_analyze.py`, `40_md_figures.py`, `50_md_movies.py` |
| Resource estimate | complete, estimate only | `reports/RESOURCES.md` |
| Paper: figures, reorganization, supplement | complete; second pass adds Figure 8 and its Results section, a new title, ABT openings, and a reference pass (verified against PubMed, renumbered in citation order, first three authors + et al.) | `paper/manuscript/`, `paper/figures/`, `figures/variants/` |
| Paper: NAR-style typeset mock | complete, 19 pages, rebuilt from the tracked file | `paper/manuscript/TWINKLE_manuscript_NAR_mock.pdf`, `paper/scripts/build_nar.py` |
| Talk: 20-minute version with animations | complete | `talk/twinkle_talk_20min.pptx` |
| Deletion constructs: structure-based analysis | complete | `reports/VARIANTS.md`, `figures/variants/Fig_variants.*`, `analysis/variants/` |
| Deletion constructs: models for MD | ΔZBD, ΔCTT, Δtail built (apo and UTP); Δcap needs a predicted structure | `structures/variants/` |
| Deletion constructs: solvated systems | six built and statically checked: 521–522 k atoms, net charge 0, finite energies (−2.73 to −3.10 ×10⁶ kJ/mol), 31–34 Å between periodic images | `simulations/{ΔZBD,ΔCTT,Δtail}_{Apo,UTP}/` |
| Deliverable package | main, supp, data, plots with .pdf/.svg/.png/.ai figures | `deliverables/` |
| Δcap predictions (your two AlphaFold3 jobs, 26 Dec) | analysed: ring geometry, confidence, pocket contacts, interface and deviation from the matched WT prediction; new Figure 9 with two renders, Results section, Methods sentence, model figure renumbered to 10 | `reports/DCAP_AF3.md`, `analysis/variants/dcap_*.csv`, `figures/variants/Fig_dcap.*`, `scripts/73_dcap_af3.py`, `74_dcap_render.py`, `75_dcap_figure.py` |
| Editable documents | tracked and clean (accepted) Word files for the main text and the supplement, beside their PDFs | `paper/manuscript/*_clean.docx`, `deliverables/main/`, `deliverables/supp/` |
| Docking: tools surveyed, environment built, method tested | complete as a method check; the answer is that the Vina family cannot rank nucleotide poses in this site, so docking is not used for placement or for ranking | `reports/DOCKING.md`, `scripts/80_dock.py`, `analysis/docking/`, `environment-docking.yml` |
| MM-GBSA machinery, validated, run on all five conditions | single-frame interaction energies for the nucleotide in every site, two ligand groupings, no cutoff; no ranking of the nucleotides is supported, and two silent-failure traps in the method are documented | `reports/MMGBSA.md`, `scripts/81_mmgbsa.py`, `analysis/mmgbsa/` |
| Figure revision (your spoken notes) | linear concentration axes everywhere, fits drawn only over the measured range with a dotted leader to the origin, ΔZBD fitted (Hill through zero), new Figure 4K at 0–500 µM with the ΔPrimase fit, visible SE on both axes of Figure 5B, Figure 6B kept as the six-subunit window (now on a linear axis), recording counts moved from Figure 6A into its legend | `paper/figures/`, `paper/scripts/{style,figs_main,build_manuscript}.py` |

## Not done
- **Production MD.** Needs a GPU and your approval (`config/PRODUCTION_APPROVED`, which only you create).
- **Variant MD.** The six systems are built and checked but not run. Δcap now has a predicted structure, so a seventh and eighth system can be built from those coordinates; neither is built yet. The prediction deletes 622–632 while the construct deletes 623–632; the user chose on 26 December to keep these models, so a system built from them carries that one extra deleted residue. Each construct has its
  own water box, because reusing the wild-type box would leave a vacuum where the deleted residues were.
- The DNA question in `DECISIONS.md` (D2) is still open and is the one decision that changes what the simulations can address.

## How to pick this up on a cluster
```
# 1. edit hpc/site.sh   2. sbatch hpc/benchmark.sbatch   3. sbatch hpc/pilot.sbatch
# 4. read simulations/*/rep*/qc_pilot.json, then, if you approve the cost:
#    touch config/PRODUCTION_APPROVED && bash hpc/submit_production.sh
```

## R scripts for the figures, 26 December 2026
`paper/R/` holds one annotated R script per plotted figure (2, 3, 4, 5, 6, 8, 9), a shared `00_theme_twinkle.R`
(palette, theme, SE, Hill helpers, a bounded origin fit with minpack.lm) and `README.md` (which script makes which
figure, how the fits were obtained, what is deliberately not reproduced). They read `deliverables/data/` and write
PDF + 300-dpi PNG into `output/`. Every script was run under R 4.6.2 and its output inspected. `95_package.py` now
copies the folder into `deliverables/R/`.

Figures 1, 7 and 10, and the render panels of 8 and 9, have no R script: they are drawings and PyMOL images, with no
table behind them.

At the user's request of 26 December the R Figure 4 draws Δtail through the origin (floor fixed at 0, plateau capped
at 100%): plateau at the cap, K1/2 1.87 ± 1.79 mM, nH 0.71 ± 0.20, R² 0.86, AICc worse by 15 than the fit the
manuscript reports (floor 17.4 ± 2.2%, plateau 72.3 ± 3.7%, nH 2.6 ± 0.7, R² 0.94). The manuscript, Table 2 and
Figure 5B still carry the AICc-best fit; whether to propagate the origin fit into the paper is the user's call.

## Δcap simulation systems, 26 December 2026
`scripts/76_dcap_system.py` builds the Δcap starting structures from `inputs/af3/dcap_6utp_6mg` (the deletion is
internal, so the chain has to be re-routed and 71_variant_structures cannot cut it out of the wild type). The six
chains are placed in the wild-type frame by a motor-core fit (3.26 Å CA RMSD, the frame of the written files used an
all-residue fit at 31.6 Å, which is the same rigid geometry); the junction C621-N633 is 1.34-1.35 Å in all six
chains; the apo state is the same protein with the nucleotides, pocket Mg and their waters deleted, so apo and UTP
stay matched and share one water box.

Solvated: Δcap_Apo 521,810 atoms and Δcap_UTP 521,876 atoms, 195 Å image distance, 29.5 Å minimum periodic solute
distance. Static check: E = -2.47e6 and -2.53e6 kJ/mol, max force 1.2e7 kJ/mol/nm, 1179-1186 atoms above 1e5, which
is the pre-minimisation state the other systems are in (-2.4 to -3.1e6, 1.8-6.9e6, 1100-1200 atoms).

Eight variant systems now wait on a GPU: ΔZBD, ΔCTT, Δtail and Δcap, apo and UTP each. No production has been run
and none will be without the user's approval.

Caveat kept in `structures/variants/build_report.json`: the prediction deletes human 622-632, one residue more than
the construct, which keeps N622.

## Grids and replicate points, 26 December 2026
Asked for on 26 December: no grid lines anywhere, and replicate points in shades of the series colour, never black.
`paper/scripts/style.py` now sets `GRID = "none"`, so every `ax.grid(color=GRID)` draws nothing, and `RULE` is the
colour for a deliberate separator or reference band (the three places that used GRID for something meaningful were
moved to it). The R theme sets `panel.grid.major = element_blank()` and the bar panels draw their wells in a darker
shade of the series colour. Rebuilt: main figures, supplementary figures, illustrations, Figures 8 and 9, the
black-label supplementary set, both documents, the NAR mock, the talk figures and the deck.

## One design for every table, 26 December 2026

`paper/scripts/tablestyle.py` now restyles every table in both documents, from `redline.save()`, so the
manuscript's four tables and the supplement's fourteen share one design: a 1.5 pt rule at the top and foot, a
0.75 pt rule under the header and nothing else (no vertical or interior lines, no shading); black text in the
document's own font at 9 pt, dropping to 8.5, 8 or 7.5 pt only where a wide table would otherwise break a word in
half; a bold header row that repeats when a table runs over a page; columns sized to their content with a fixed
layout, because Word and LibreOffice lay an autofit table out differently; captions above in one shape ("Table 3."
bold, then the title in roman at 9.5 pt), notes below in italic at 8.5 pt. The change is formatting only — no text
is added, removed or reworded — so none of it needs a tracked change, and `validate.py --original` still passes for
both files. The supplement lost two pages (49 to 47) to the tighter tables.

## The manuscript's prose, 26 December 2026

The user sent back `Twinkle_NAR_typeset_copy.pdf` (LaTeX, 24 December 2026) saying the writing there reads better.
That file is a rewrite of the same paper by another hand: same results, livelier verbs, the question stated before
each measurement, and real transitions between sections — but it predates the refits (it still carries Δtail at
82.4%), the figure clean-up (its Figure 7 is our Figure 6) and the reference check.

`paper/scripts/prose.py` now carries 99 whole paragraphs — the abstract, the introduction, every Results section
and the whole Discussion, headings included — written in that voice but with our numbers, figure calls,
supplementary calls and citations, and with every caveat the earlier drafts had added. `build_manuscript.py`
applies them with `R.retext` after the renumbering passes, and skips any `S()` edit for a paragraph prose.py
covers. `Redline.retext` now drops our own earlier insertions whole instead of leaving them behind.

Materials and methods keep their current wording: the typeset copy reads better there too, but those paragraphs
carry the protocol numbers and the assay caveats, and merging them is a separate pass.

## Two papers, 27 December 2026

> Superseded: the split was withdrawn on 28 December 2026 (see *One paper again* below).
> The files this section names are no longer in the repository; they remain in history at `de7a26a`.

The one paper now also exists as two drafts, built by `paper/scripts/build_split.py` from the accepted
manuscript and supplement; `paper/scripts/split.py` holds the allocation and the prose the split needs.
The one-paper documents are untouched and remain the source, so a change there is re-split by one command.

The cut is between coupling and assembly, not between nucleotides and constructs: the headline, that
hydrolysis predicts neither the rate nor the extent of unwinding, is demonstrated twice in the one paper,
once by changing the fuel and once by changing the protein, and splitting along that axis would leave each
half with one demonstration.

- **Paper 1, coupling** (31 pp, 7 figures, 4 tables, 28 references; supplement 28 pp, S1–S16, Tables S1–S9):
  the eight-nucleotide series, the construct unwinding and hydrolysis, the nucleotide pocket, the cap-less
  prediction and the conservation of the cap. Keeps the current title.
- **Paper 2, assembly and gating** (18 pp, 5 figures, 25 references; supplement 22 pp, S1–S12, Tables S1–S8):
  mass photometry, fork binding, what each deletion removes from the ring and the two-gate model. New title,
  abstract, keywords, introduction, Results opening, discussion opening and conclusion; the rest is the one
  paper's own text, renumbered.

Each paper cites the other as a companion manuscript, a placeholder entry until the second has a journal.
Figures, tables, supplementary items and references are renumbered within each paper and the builder fails
loudly on a cross-reference that points outside its paper. `paper/split/README.md` carries the old-to-new
mapping; the vector files are not re-exported per paper. Two of paper 2's supplementary figures, the
ligand effects on the distributions and both fork binding series, were promoted into its main text with
their images; the builder carries the images into the package, cuts them from the supplement and rewrites
every reference to them in both documents.

## The read-through, 27 December 2026

> Superseded: the split was withdrawn on 28 December 2026 (see *One paper again* below).
> The files this section names are no longer in the repository; they remain in history at `de7a26a`.
Read both split drafts end to end. Nine sentences read oddly without their neighbours and are
repaired in `paper/scripts/split.py`; `paper/split/README.md` lists each one. One of them was a bug
in the single manuscript as well: the citation-renumbering pass had rewritten the model figure's
step markers "(1)(2)(3)" as citations, so Figure 10 read "(3) One route … (1) The distal tail". The
markers are now "Step 1." to "Step 3." in `paper/scripts/build_manuscript.py`, and the one paper was
rebuilt through the full chain. Both drafts, the manuscript, the supplement, the NAR mock and
`deliverables/` are rebuilt from these sources; 418 outputs hashed.

## The repository, 28 December 2026
The project now lives in the private GitHub repository
`Sebasud1220/twinkle-nucleotide-dependent-dynamics`, at the root of its checkout, and work continues
there. Five commits carry it: the pipeline and notes, the source material and system builds, the
figures, the paper, and the talk. Two kinds of build output are deliberately untracked and stay on
disk: the thirteen solvated `simulations/*/system.cif` files, and `deliverables/` apart from its
README, whose 274 other files are byte-identical copies of files in `paper/`, `figures/` and
`analysis/`. `README.md` says how to rebuild both. Nothing secret was found in the project: no keys,
tokens, `.env` files or credentials, and no virtual environments or installed packages. GitHub warns
about the two talk decks (60 and 54 MB); they are under its 100 MB limit and were pushed as they are.

## The promoted figures at main-figure size, 28 December 2026

> Superseded: the split was withdrawn on 28 December 2026 (see *One paper again* below).
> The files this section names are no longer in the repository; they remain in history at `de7a26a`.
`paper/scripts/figs_promoted.py` re-exports the two supplementary figures that paper 2 promotes, at
main-figure size and in the paper's ink: Figure 2 (old S17) goes from 123 to 155 mm wide and its
labels from 4.9 to 7.0 pt, Figure 3 (old S7) from 170 to 178 mm and 6.4 to 7.0 pt. Scaling type in
a converted vector moves hand-placed text, so the script infers each element's alignment from the
file and keeps it; both figures were rendered and read by eye. `build_split.py` now embeds these
renderings instead of copying the supplement's black-label images.

## The raw data, 28 December 2026

The shared Drive folder (`1b2XJaXuv3ZcI0q7kWqiNcrelkJNKwJL0`) turned out to be the
user's whole *Downloads* directory — 171 direct children, 152 of them folders, most
unrelated to Twinkle. Two subfolders held the data, and both were pulled:

- `Spreadsheets and Data` → the unwinding plate reads (`Raw_R1/R2/R3`), the malachite
  green hydrolysis workbooks, the filter binding intensities, and ten derived tables.
- `mass photometry` → 13 Refeyn event-level CSV exports, 44 MB, 2 869 to 45 319 events
  each.

They now sit in `data/raw/`, `data/processed/` and `data/plotting/`, original names and
bytes kept in the raw tier. `data/catalogue/drive_index.csv` catalogues all 286 Drive
entries with their ids; `scripts/15_data_index.py` checksums the three tiers into
`data/catalogue/index.csv` (33 files, 43.5 MB) and is idempotent.

Left in Drive: the 19 `.mpr` acquisitions (2.3 GB), `WT100.csv` (11.4 MB, over the Drive
connector's per-file limit), the 16 MB compilation workbooks and the Prism masters, the
gels, the 44 Sanger order folders, and everything belonging to other projects.

Not resolved: which construct `diff*.csv` and `ibarra*.csv` are; what is in the 17
analysis-output folders that were catalogued but not opened. Nothing in `inputs/` was
touched and no figure script was rewired.

## One paper again, 28 December 2026

The two-paper split is withdrawn. The single unified manuscript is the deliverable, and the
repository now holds only that:

- `paper/manuscript/TWINKLE_manuscript_reorganized.docx` — tracked changes
- `paper/manuscript/TWINKLE_manuscript_reorganized_clean.docx` / `.pdf` — 41 pp, 10 main figures
- `paper/manuscript/TWINKLE_supplement_matched_clean.docx` / `.pdf` — 47 pp, Figures S1–S29, Tables S1–S14
- `paper/manuscript/TWINKLE_manuscript_NAR_mock.pdf` — the NAR mock of the same paper
- `deliverables/main`, `deliverables/supp`, `deliverables/data`, `deliverables/plots`, `deliverables/R`

Removed: `paper/split/` (both drafts and their supplements), `paper/scripts/split.py`,
`build_split.py`, `figs_promoted.py`, `paper/figures/promoted/` and `deliverables/split/`.
They remain in git history at `de7a26a` if the split is ever wanted again. The nine prose
repairs that lived in `split.py` were fixes for cross-paper references and do not apply to
the unified paper; the one real bug among them, the Figure 10 step markers being renumbered
as citations, was fixed in `build_manuscript.py` and is in the unified PDF ("Step 1." …).

The supplementary figures keep their one numbering, S1–S29: nothing is promoted into the
main text.

## The bundle is tracked, 28 December 2026

`deliverables/` is no longer ignored: the packaged set is on GitHub, 266 files — `main/`
(manuscript, NAR mock, Figures 1–10 as `.pdf`, `.svg`, `.png`, `.ai`), `supp/` (supplement,
Figures S1–S29), `data/`, `plots/` and `R/`. Because most of those files are byte-identical
to files already tracked in `paper/` and `figures/`, git reused the existing blobs and the
repository's `.git` did not grow. Tracked content is now 975 MB in 1 044 files, which is
close to the 1 GB GitHub asks repositories to stay under; the two talk decks (60 MB and
54 MB) and the tracked-changes `.docx` files are most of it.

The bundle is still rebuilt by `paper/scripts/95_package.py --force`, so a rebuild will show
up as modified files rather than as an untracked tree.

## Docking, 31 December 2026

Asked to take up molecular docking using four named repositories and to find anything else that
docks without a GPU. The GPU was never the obstacle: all four repositories are wrappers around
AutoDock Vina, which is CPU-only, and the stack (Vina 1.2.7 bindings, Meeko 0.9, RDKit, gemmi)
installs from wheels and runs on four cores. `environment-docking.yml` pins it, deliberately apart
from `twinkle-md`.

`scripts/80_dock.py` then asked the question that matters: can docking reproduce a nucleotide pose
we already have? It rebuilds the nucleotide from SMILES as a fresh 4- conformer, docks it into one
site of a chosen structure, and compares every pose with that structure's own nucleotide by a
symmetry-aware heavy-atom RMSD. Eight runs, against the observed ATP of 8E2L and against our own
relaxed AlphaFold3 models.

The search finds near-native poses; the scoring function will not rank them first. Against the
8E2L cryo-EM pose the best of twenty is 1.79 Å but sits sixth, and the top-ranked pose is 4.6 Å
away. Scored in place, the observed pose comes out at −7.72 kcal/mol against −10.58 for that
top-ranked decoy: the function prefers the wrong pose by 2.3 kcal/mol. Exhaustiveness 8 → 32 → 64,
a 26 Å box → 20 Å, `vina` → `vinardo`, and dropping the site Mg all leave the top pose within
0.01 Å of where it was. The metal that organises the site is nearly invisible to the function.

What follows for the project: docking is not used to place nucleotides — the relaxed AlphaFold3
exchange of D1 and D11 is a better starting point — and a docking affinity must not be used to
rank ATP, UTP, CTP and dGTP, which is the manuscript's own question. `reports/DOCKING.md` carries
the full evaluation of the four repositories, the other CPU-only engines worth knowing, what
docking could legitimately do here (receptor-ensemble docking into MD snapshots, once production
exists), and the four things that would need approval before going further. Nothing from this went
into the paper, the talk or the deliverables.

## MM-GBSA, 31 December 2026

Docking having shown that an empirical score cannot rank nucleotide poses here, the next rung up is
MM-GBSA on the structures we already have: the same CHARMM36m force field as the simulations, a
physical decomposition rather than a fitted score, and no GPU. `scripts/81_mmgbsa.py` computes the
ligand-receptor interaction exactly - Coulomb summed directly from the force field's charges,
dispersion taken from the force field's own NBFIX pair tables - and the solvation difference with
OpenMM's OBC2 and the ACE surface term, for each of the six sites, under two ligand groupings
(nucleotide plus its Mg and three first-shell waters, or the nucleotide alone).

Two traps were found by measurement, and both return a plausible number rather than an error. This
force field puts all of its Lennard-Jones in a `CustomNonbondedForce` for NBFIX, leaving every
epsilon in the `NonbondedForce` at zero, so reading sigma and epsilon from the obvious place gives
**exactly zero** for the dispersion term - worth -136 kJ/mol at ATP site 1. And a 2.5 nm cutoff on
the GB pair sums, which is 25 times faster, gives a solvation term of +1743 kJ/mol where the
untruncated value is **+3646**: truncation does not cancel in the complex - receptor - ligand
subtraction when the receptor carries +30 e. No cutoff is now the default.

The result does not support a ranking, and the report says so first. Differences between conditions
(12 to 91 kJ/mol from ATP) are the size of the scatter across the six chemically identical sites of
one ring (SD 27 to 57), which differ only in model geometry. The one nucleotide that stands out is
GTP - the AlphaFold3 reference model the other four were exchanged into, which is the signature of
model bias rather than chemistry. The only cleanly resolved term is dispersion, which separates
purines from pyrimidines by about 30 kJ/mol because a purine is a bigger base. Magnitudes near
-900 kJ/mol are not binding free energies and must never be quoted as such: the ligand is charged,
there is no entropy term, and there is one frame.

What this is really for: the machinery is finished and frame averaging is the only thing it still
needs. Once production trajectories exist, each nucleotide would be scored in a pocket relaxed
around itself instead of around GTP, and the model-bias objection above would lift. Nothing from
this went into the paper, the talk or the deliverables.
