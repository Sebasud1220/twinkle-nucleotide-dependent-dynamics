# Prompt for Antigravity — full review of the Twinkle manuscript

Paste everything below the horizontal rule into Antigravity with this repository open.
It asks for a review and patches, not silent edits.

---

You are reviewing a single manuscript for submission to *Nucleic Acids Research*: human
mitochondrial helicase Twinkle, why nucleotide hydrolysis does not necessarily translate
into productive DNA unwinding. Act as a demanding senior reviewer and a figure designer,
not as a copy-editor. I want to know what is weak and how to fix it.

**This is one paper with one supplement.** Review it as a single work. Do not propose
splitting it into companion papers, and do not treat any part of it as belonging to a
second manuscript.

## Read these first, in this order

- `STATUS.md` — what has been done, and what is deliberately unfinished
- `DECISIONS.md` — decisions already taken; do not relitigate them, flag them only if wrong
- `CLAUDE.md` — the project's hard limits
- `MANUSCRIPT_CONTEXT.md` — the manuscript's content in text form
- `paper/manuscript/CHANGES_AND_QUESTIONS.md` — the open questions already known

The manuscript:

- `paper/manuscript/TWINKLE_manuscript_reorganized_clean.docx` and `.pdf` — the paper,
  41 pages, 10 main figures
- `paper/manuscript/TWINKLE_supplement_matched_clean.docx` and `.pdf` — the supplement,
  47 pages, Supplementary Figures S1–S29 and Tables S1–S14
- `paper/manuscript/TWINKLE_manuscript_reorganized.docx` — the same paper with tracked changes
- `paper/manuscript/TWINKLE_manuscript_NAR_mock.pdf` — the journal mock-up
- Figures are generated: `paper/scripts/figs_main.py`, `figs_supp.py`, `illus.py`, shared
  style in `paper/scripts/style.py`; R equivalents in `paper/R/` with `00_theme_twinkle.R`
- Source tables the figures read — `inputs/paper_archive/Data/*.csv`
- Experimental data in tiers — `data/raw/`, `data/processed/`, `data/plotting/`, with
  `data/README.md` and `data/catalogue/`

Read the `.docx` text with `pandoc -t markdown`. To judge the figures, render the PDFs to
images and actually look at them:

    pdftoppm -jpeg -r 150 paper/manuscript/TWINKLE_manuscript_reorganized_clean.pdf /tmp/main
    pdftoppm -jpeg -r 150 paper/manuscript/TWINKLE_supplement_matched_clean.pdf /tmp/supp

## Hard limits — do not break these

1. **Never invent data, results, fits or panels.** If a number is missing, say it is missing.
2. **The molecular dynamics results are placeholders.** Production MD has not run. Do not
   write MD findings, and do not propose text that implies simulations were completed.
3. **Do not compute or suggest mechanochemical coupling efficiencies** from the hydrolysis
   and unwinding assays: they were measured on unmatched conditions, and dividing one by
   the other is exactly the error the paper is written to avoid.
4. **Do not treat AlphaFold3 predictions as experimentally established conformations**, and
   do not equate a fixed nucleotide occupancy in a model with an experimental concentration.
5. **`inputs/` is read-only.** Never edit the originals.
6. **Residue numbers are human Q96RR1** throughout (AF3 = seqid + 31; 8E2L = human + 120).
7. **Replica is the unit of replication.** Six nucleotide sites in one ring are not six
   independent measurements; call out any claim that treats them as such.

## The figure and plot rules that are already decided

These are the author's standing rules. Judge every panel against them; do not propose
alternatives to them.

- **No grid lines anywhere.** None: no y grid, no x grid, no faint background rules. A
  deliberate reference line (zero, a wild-type value) is fine; a grid is not.
- **Replicate points are a lighter or darker shade of the series colour — never black,
  never grey.** The mean is the full colour.
- **Colour scheme:** ATP blue, UTP burnt orange, CTP purple, GTP and dGTP teal, helicase
  domain gold, the cap green. Colour means identity; keep it constant across every figure.
- **Vector output**, 178 mm main-figure width, 7 pt type, uniform table design.
- Uncertainties are reported as fit ± standard error, with n stated as replicates.
- Supplementary figures keep one numbering, S1–S29. Nothing is promoted into the main text.

## What I want reviewed

Go through all of it and tell me what to change. Specifically:

**1. Argument and structure.** Is there one question, and does every section serve it? Name
any paragraph that could be cut with nothing lost. Does the title promise what the data
deliver? Check the abstract against the figures: every claim in it should be traceable to a
panel. Then check the reverse — any figure whose result never reaches the abstract or the
discussion.

**2. Ten main figures is a lot for one paper.** Tell me which of them carry the argument and
which could move to the supplement without weakening it, and whether any two should merge.
Say if the order of the figures matches the order of the argument.

**3. Writing.** The target is the plain, direct voice of the typeset draft: short sentences,
the point first, no hedging stacks ("may potentially suggest"), no "interestingly", no
methods verbs in the results. Flag passive constructions that hide who did what, and any
sentence where an observation has silently become a conclusion. Keep my voice; do not
smooth it into journal boilerplate.

**4. Every figure, panel by panel** — main figures 1 to 10 and Supplementary Figures S1–S29.
Produce a table with one row per panel:

   - what the panel is supposed to show, and whether a reader gets that in five seconds
   - axes: does the scale start where it should, are units and tick labels right, is the
     range honest, are equivalent panels on the same scale
   - error bars: defined in the legend, and the right kind for the claim
   - n: replicates stated, and not inflated by treating sites or wells as replicates
   - fits: is the model named, are the parameters reported with uncertainty, does the curve
     start where the data start
   - the standing rules above: grids, replicate shades, colours, type size
   - legend: self-contained, and does it over-claim relative to the panel
   - whether the panel earns its space, or belongs in the supplement

**5. Statistics and fits.** Check every reported parameter for a stated uncertainty and a
stated model. Flag any comparison made by eye that needs a test, and any test that is not
justified by the design. Flag anywhere a difference is called significant without one.

**6. Tables and supplement.** Are the 14 supplementary tables consistent in design and
necessary? Is anything in the supplement that should be in the main text, or the reverse?
Does every main-text pointer to a supplementary figure or table resolve to the right number?

**7. References and formatting.** NAR style, citation order, completeness. Flag any
citation that does not support the sentence it is attached to.

## How to report back

Write `REVIEW_ANTIGRAVITY.md` at the repository root with:

- **Blocking issues** — things that would draw a reviewer's objection, worst first, each
  with the file and paragraph or panel, what is wrong, and the fix
- **The panel-by-panel figure table** described above
- **Writing edits** — concrete before/after sentences, grouped by section, not a lecture
- **Optional improvements** — ranked by effect on the paper per hour of work
- **What you could not check**, and why

Then, for the figure fixes, give me a patch against `paper/scripts/figs_main.py`,
`figs_supp.py`, `style.py` or the R scripts in `paper/R/` — as a diff I can read, in one
commit per figure. Do not edit the manuscript `.docx` files; put prose changes in the report
as before/after text.

Be blunt. I would rather hear that a figure does not work than be told it is fine.
