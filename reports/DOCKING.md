# Docking without a GPU: what the tools are, and whether they can place a nucleotide in this pocket

31 December 2026. Written in answer to a request to take up molecular docking for this project
using four named repositories, and to look for anything else that would let us dock without a GPU.

**Short answer.** Docking without a GPU is not the problem: every program behind all four
repositories is AutoDock Vina, which is CPU-only by design, and the whole stack installs and runs
on this four-core container in minutes. The problem is the ligand. A nucleoside triphosphate is
close to a worst case for the Vina family — 10 or 11 rotatable bonds, a 4- charge, and a pose held
by a magnesium ion and by arginines and lysines reaching across the subunit interface, all of it
electrostatic, and the Vina scoring function has no electrostatic term. Tested against a pose we
already have, the search does find a near-native placement, and the scoring function then ranks it
sixth. Against the experimental ATP pose in 8E2L the function prefers a pose 4.6 Å away over the
one actually observed, by 2.9 kcal/mol as deposited and 2.3 kcal/mol after letting the observed
pose relax locally. Docking can therefore be run here today, but it
cannot be trusted to place a nucleotide in this site, and an affinity it reports must not be used
to rank ATP, UTP, CTP and dGTP.

---

## 1. The four repositories

All four were cloned and read on 31 December 2026; two of them were installed and run.

| Repository | What it is | Engine | GPU | Headless | Licence | Verdict |
|---|---|---|---|---|---|---|
| [AMDP](https://github.com/mustafajaved745-source/Advanced-Molecular-Docking-Protocol-AMDP-) (Aug 2026) | 9-stage receptor→screen pipeline with a Tkinter GUI | Vina 1.2 + PyMOL + Meeko, all external | none needed | no CLI; the GUI is the only entry point, though `pipeline.run_pipeline()` takes a log callback and is importable | AGPL-3 + paid commercial | useful ideas (deterministic active-site choice, redock validation with Hungarian-matched RMSD), wrong shape for a cluster or a cloud session |
| [anyone-docking / ACD](https://github.com/nyelidl/anyone-docking) (Dec 2026) | Browser app, local Streamlit app, CLI and Colab notebook over one workflow | Vina 1.2.7, optional VinaXB and GNINA | Vina-GPU only in the Colab path; the CLI is CPU | **yes** — `pip install anyonecandock` gives an `acd` command with `dock`, `batch`, `codock`, `ensemble`, `receptor`, `ligand`, `redock`, `diagram` | MIT | **the best of the four for us.** Installed cleanly here. Fetches the official Vina 1.2.7 Linux binary from GitHub on first use. `acd ensemble` docks into several receptor conformations, which is the one docking idea that would pair naturally with our MD |
| [Jupyter_Dock](https://github.com/AngelRuizMoreno/Jupyter_Dock) (last commit May 2022) | Seven teaching notebooks: docking, screening, blind, reverse, scaffold, covalent, analysis | Vina and LeDock | none | notebooks | MIT | **do not try to install it.** `Jupyter_Dock.yml` pins 2021 conda builds (down to `cudatoolkit=11.2.2`) and will not solve today, and `bin/obabel`, `bin/prepare_ligand` and `bin/prepare_receptor` are shell wrappers with the author's own machine paths hard-coded (`/mnt/c/Users/angel/…`). Worth keeping anyway as a **binary stash**: `bin/` ships statically linked Linux x86-64 `smina`, `qvina2.1`, `qvina-w`, plus `ledock_linux_x86`, `lepro_linux_x86` and `fpocket`. Also the clearest written protocol of the four |
| [PandaDock](https://github.com/pritampanda15/PandaDock) v5.0.1 (Dec 2026) | Python docking suite with its own search, an SE(3)-equivariant GNN scorer, PoseBusters validation, a GUI | its own | **GNN scoring wants PyTorch**; the base docking does not, and `pip install pandadock` leaves torch out | yes, ten CLI entry points | MIT | installed and runs here. Three parts are interesting for us: `pandadock-metal` (metal-site protocols), `pandadock to-md` (hands poses to OpenMM or GROMACS) and `pandadock calibrate` (per-target Vina weight calibration by ridge regression with leave-one-out). The GNN is trained on co-folded complexes and its published correlation is with affinity, not with pose accuracy |

## 2. Other ways to dock without a GPU

Nothing below needs a GPU. Only the first group was installed and run here.

**Run and tested here.** AutoDock Vina 1.2.7 through its Python bindings (`pip install vina`, a
manylinux wheel, no compiler), Meeko 0.9 for receptor and ligand PDBQT including flexible side
chains, RDKit for the ligand build and the symmetry-aware RMSD, gemmi for cutting one site out of
the hexamer. This is what `environment-docking.yml` pins and what `scripts/80_dock.py` uses.
Vina's own `vinardo` scoring comes with the same wheel and needs no extra install.

**Known, not tested here.**

- **smina** — a Vina fork whose scoring terms can be reweighted, and which takes an SDF directly
  and auto-boxes around a reference ligand. A static Linux binary is sitting in `Jupyter_Dock/bin`.
  The one engine here that would let us *fit* a scoring function to this pocket rather than accept
  the published weights.
- **QuickVina 2 / qvina-w** — faster Vina variants for the same accuracy; `qvina-w` widens the
  search for blind docking. Binaries also in `Jupyter_Dock/bin`. A third-party benchmark of 2 772
  cases puts first-pose accuracy within about one point of each other (smina 24.4 %, Vina 24.0 %,
  QuickVina 2 23.2 %) with QuickVina 2 about twice as fast.
- **LeDock** — small, fast, free for academic use, good on tight pockets. Binary in the same place.
- **RxDock** (the maintained rDock) — built originally for nucleic acid targets, with explicit
  pharmacophore and metal restraint support. A CHARMM-GUI comparison reports it below Vina on
  ordinary redocking, but its restraint machinery is the right shape for a metal site.
- **EasyDock** — a maintained automation layer over Vina, smina and GNINA with an SQLite job store.
- **fpocket** — pocket detection, not docking. Binary in `Jupyter_Dock/bin`.
- **ProLIF and PLIP** — interaction fingerprints. ProLIF is already in `environment.yml`.

**Needs a service, not a GPU.** Boltz-2 co-folding (the `boltz-api` CLI, and `Boltzina` for
docking-guided screening with it) handles ions and charged ligands natively and would sidestep
every objection in section 4. It is not usable from this container as things stand: the installer
host `install.boltz.bio` is outside this environment's network allowlist, it needs an account, and
jobs are priced per run. Worth asking for if co-folding is the direction. AlphaFold3, which this
project already uses, is the same kind of answer by a different route.

## 3. The test

A redocking test, run by `scripts/80_dock.py`. The nucleotide is rebuilt from SMILES as a fresh
conformer — so the docked molecule owes nothing to the answer — docked into one site of a structure
we already have, and every pose compared with that structure's own nucleotide coordinates by a
symmetry-aware heavy-atom RMSD. Under 2 Å on the top-ranked pose is the usual pass mark.

Each run also scores the reference pose itself, in place and after a local minimisation, which is
what tells a sampling failure from a scoring failure.

The receptor is the two chains that contact the nucleotide, held rigid, because the site sits at a
subunit interface and one chain alone is the wrong pocket. The site Mg is kept in the receptor. The
nucleotide is built as the 4- anion, matching D5. Cubic box 26 Å on a side, centred on the
reference nucleotide; seed fixed; four CPU cores.

Two kinds of reference, and the difference matters:

- **observed** — ATP in `inputs/pdb/8e2l.cif`, seen in a cryo-EM map of *Lates* Twinkle. A failure
  here cannot be blamed on our model.
- **predicted** — our own `structures/*.cif`, the AlphaFold3 model after the exchange and
  relaxation of D1 and D11. A pose we chose, not one that was measured.

| Reference | Structure | NTP | Scoring | Exh. | Box Å | Mg | Reference pose scored in place, kcal/mol | Top docked pose, kcal/mol | Top pose RMSD, Å | Best of 20, Å | its rank | Time |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| observed | `8e2l.cif` | ATP | vina | 32 | 26 | yes | -7.72 (-8.27 min.) | -10.58 | **4.6** | 1.79 | 6 | 2 min |
| observed | `8e2l.cif` | ATP | vina | 64 | 26 | yes | -7.72 (-8.27 min.) | -10.58 | **4.6** | 1.83 | 4 | 5 min |
| predicted | `ATP_dry.cif` | ATP | vina | 32 | 26 | yes | -8.73 (-10.02 min.) | -9.9 | **6.32** | 2.01 | 7 | 2 min |
| predicted | `GTP_relaxed.cif` | GTP | vina | 8 | 26 | yes | -9.19 (-10.6 min.) | -10.65 | **6.5** | 5.18 | 3 | 1 min |
| predicted | `GTP_relaxed.cif` | GTP | vina | 32 | 26 | yes | -9.19 (-10.6 min.) | -10.65 | **6.5** | 3.69 | 13 | 3 min |
| predicted | `GTP_relaxed.cif` | GTP | vina | 32 | 26 | no | -9.62 (-10.19 min.) | -10.25 | **6.51** | 3.79 | 16 | 2 min |
| predicted | `GTP_relaxed.cif` | GTP | vina | 64 | 20 | yes | -9.19 (-10.6 min.) | -10.64 | **6.51** | 3.83 | 16 | 5 min |
| predicted | `GTP_relaxed.cif` | GTP | vinardo | 32 | 26 | yes | -7.94 (-8.79 min.) | -8.25 | **6.5** | 3.67 | 10 | 3 min |

## 4. What the numbers say

**The search is not the problem; the ranking is.** In every run a pose much closer to the reference
than the top-ranked one is among the twenty returned — for ATP it reaches 1.8 to 2.0 Å, a pass by
the usual mark — and in no run is it the pose ranked first. Raising exhaustiveness from 8 to 32 to
64, shrinking the box from 26 Å to 20 Å, swapping `vina` for `vinardo`, and taking the Mg out of
the receptor all leave the top pose where it was, to within 0.01 Å.

**The scoring function prefers the wrong pose, and by how much can be measured.** Every run above
also scores the reference pose in place, with the same function, before anything is docked. The
experimental ATP pose in 8E2L comes out at −7.72 kcal/mol, −8.27 after local minimisation. The
pose Vina ranked first, 4.6 Å away, scores −10.58: the function prefers the decoy to the pose that
was actually observed by 2.9 kcal/mol, or 2.3 after the observed pose is allowed to relax. On our
own GTP model the two are within 0.05 kcal/mol of each other once minimised (−10.60 against
−10.65), which is not a preference for the right answer but an inability to tell the two apart.
`vinardo` behaves the same way on a different scale (−7.94 against −8.25).

**Removing the Mg leaves the pose where it was** (6.50 Å against 6.51 Å on the top pose). It does
move the numbers a little — the reference pose scores 0.43 kcal/mol better without the metal, the
top pose 0.40 worse — but to this function the ion that organises the whole site is a bump of
shape and atom type and nothing more, and the pose it picks does not depend on it. That is the
clearest single statement of why the method does not fit the problem.

**The reference matters.** Against the observed ATP pose the search gets to 1.79 Å; against our own
relaxed GTP model, only 3.69 Å. Some of that gap is GTP's extra freedom, and some of it is that the
model pose is itself a modelling choice (D1, D11) rather than a measurement.

## 5. What this means for the project

**Do not use docking to place nucleotides.** The systems in `simulations/` were built by exchanging
the nucleotide in a relaxed AlphaFold3 model with the protein frozen (D1, D11). That is a better
starting point than anything the test above produced, and swapping it for a docked pose would make
the five conditions worse, not better.

**Do not use docking affinities to rank ATP, UTP, CTP and dGTP.** A function that cannot rank poses
of one nucleotide in one site cannot rank four nucleotides against each other, and the manuscript's
question is precisely about differences between them. Putting Vina scores next to the measured
K<sub>1/2</sub> values in Table 1 would be the same mistake as computing coupling efficiencies from
the unmatched assays, which `CLAUDE.md` already forbids.

**What docking could legitimately do here, if it is ever wanted:**

1. **Receptor-ensemble docking into MD snapshots** (`acd ensemble`, or smina over frames) — once
   production runs exist, this is the one place docking adds something the static models cannot:
   how the pocket's shape varies, and whether a given probe fits the conformations the ring visits.
   It still needs a ligand whose chemistry suits the scoring function.
2. **A neutral or singly charged probe**, if one ever enters scope. The objections in section 4 are
   about charge, the metal and ten torsions, not about this protein.
3. **Pocket shape and interaction fingerprints** — fpocket, ProLIF, PLIP. Not docking, and closer
   to what the manuscript's pocket questions actually need.

**For the question docking looks like it answers** — which nucleotide binds better, and why —
the honest routes are MM-GBSA or MM-PBSA on the existing matched systems (cheap, CPU-feasible,
but a weak ranking method in its own right), alchemical free energy (rigorous, needs a GPU and far
more time than the production runs themselves), or co-folding with affinity prediction
(Boltz-2 or AlphaFold3, a service rather than a local job). None of these is approved, and the
first two would sit inside the existing scope while the third would not.

## 6. Scope

`CLAUDE.md` fixes the conditions at WT Apo, ATP, UTP, CTP and dGTP, plus ΔZBD, ΔCTT, Δcap and Δtail
for modelling, and says no further scope change without approval. The test in this report stays
inside that: it docks the project's own nucleotides into the project's own structures, as a method
check, and produces no result for the paper.

**Anything beyond that needs a decision, which has not been asked for or given:**

- docking inhibitors, drug-like compounds or any other small molecule into Twinkle — a new scope
- any other nucleotide than the five — excluded by the hard limits
- paying for Boltz-2 or any other hosted prediction service, and allowing its host through this
  environment's network policy
- adding docking to the manuscript in any form

Nothing in this report has been added to the paper, the talk or the deliverables.

## 7. Reproducing it

```
mamba env create -f environment-docking.yml
mamba activate twinkle-dock
python scripts/80_dock.py --target 8e2l --exhaustiveness 32            # observed reference
python scripts/80_dock.py --target GTP_relaxed --exhaustiveness 32     # predicted reference
python scripts/80_dock.py --help                                       # the rest of the matrix
```

Results land in `analysis/docking/<tag>.json` with the poses beside them as `<tag>_poses.pdbqt`;
a finished output is skipped unless `--force`. Each run above takes one to five minutes on four
cores. The environment is deliberately separate from `twinkle-md`: Meeko and the Vina bindings
pin their own numpy, and nothing in it is needed to build or run a simulation.

## Sources

- [QuickVina 2 paper](https://academic.oup.com/bioinformatics/article/31/13/2214/195750)
- [Third-party CPU docking benchmark](https://github.com/slavanaprienko/docking-benchmarks)
- [CHARMM-GUI Ligand Docker comparison, including RxDock](https://pmc.ncbi.nlm.nih.gov/articles/PMC13080963/)
- [EasyDock 1.3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13471725/)
- [Boltzina: docking-guided screening with Boltz-2](https://arxiv.org/pdf/2508.17555)
- [Vina and AutoDock4 pose accuracy](https://dasher.wustl.edu/chem430/readings/jcim-60-204-20.pdf)
- [Kinase redocking accuracy for Vina, AutoDock4, DOCK 6 and GNINA](https://pmc.ncbi.nlm.nih.gov/articles/PMC12661494/)
