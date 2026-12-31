# twinkle-nucleotide-dependent-dynamics

Nucleotide-dependent molecular dynamics of the human mitochondrial helicase Twinkle, together with
the manuscript, supplement and talk that the modelling supports.

The central question is why nucleotide hydrolysis by Twinkle does not necessarily translate into
productive DNA unwinding. Experimental observations in `MANUSCRIPT_CONTEXT.md` are motivations and
constraints for the modelling, not results that a simulation has to reproduce.

## Where to start

| File | What it holds |
|---|---|
| `STATUS.md` | What is done, in order, with the checks that were run. Read this first. |
| `DECISIONS.md` | Every methodological choice and why it was made. |
| `CLAUDE.md` | The working rules: scope, approvals, conventions. |
| `MANUSCRIPT_CONTEXT.md` | The manuscript's measurements, so the PDF need not be reopened. |

## Layout

```
inputs/        Read-only source material: the manuscript archive, AlphaFold3 jobs, the talk,
               the chemical inventory. Never edited.
structures/    Validated models and experimental structures (AF3 WT and variants, 8E2L, 7T8B/C).
parameters/    Force field choice and the nucleotide parameters built for it.
config/        project.py holds every constant: regions, motifs, colours, conditions.
               md.yaml holds the run parameters.
scripts/       Numbered, idempotent pipeline steps. Each skips finished outputs unless --force.
simulations/   One directory per condition. system.json and static_check.json record each build;
               the solvated system.cif files are not tracked (see below).
hpc/           Slurm submission. submit_production.sh refuses to run without
               config/PRODUCTION_APPROVED, which only the user creates.
analysis/      Analysis code and the CSV/JSON summaries it writes. Trajectories are never loaded
               into an LLM context.
figures/       Figure generation (Python and R) and the rendered figures, including PyMOL sessions.
paper/         The manuscript and supplement: build scripts, tracked and clean .docx, PDFs and the
               NAR mock. One paper, one supplement; there is no split version.
talk/          The 20-minute talk with its animations.
movies/        Movie scripts. They read real trajectories only and refuse test data.
reports/       Resource estimates and QC reports.
tests/         pytest suite.
deliverables/  The packaged bundle (main, supp, data, plots, .ai). Not tracked; see below.
```

## Environment

```bash
mamba env create -f environment.yml     # the project python is /opt/mamba/envs/twinkle-md/bin/python
```

R figures use a second environment, `r-twinkle`. Docking uses a third, `twinkle-dock`
(`environment-docking.yml`), kept apart because Meeko and the Vina bindings pin their own numpy and
nothing in it is needed to build or run a simulation; only `scripts/80_dock.py` uses it, and
`reports/DOCKING.md` says what that script found and why docking is not used for placement or
ranking. Residue numbers are human Q96RR1 throughout;
AlphaFold3 numbering is seqid + 31, and 8E2L (*Lates calcarifer*) is human + 120.

## What is not tracked, and how to rebuild it

Two kinds of build output are excluded by `.gitignore` to keep the repository a reasonable size.
Both are reproducible from what is here.

- `simulations/*/system.cif` — the solvated starting systems, about 64 MB each. Rebuild them with
  the numbered build scripts; `system.json` and `static_check.json` beside each one record what was
  built and the checks it passed.
- `deliverables/` apart from its README — 274 of its 275 files are byte-identical copies of files in
  `paper/`, `figures/` and `analysis/`. Rebuild the bundle with
  `python paper/scripts/95_package.py --force`.

No production MD has been run. The MD result sections of the manuscript are marked placeholders
until production is approved, finished and checked.
