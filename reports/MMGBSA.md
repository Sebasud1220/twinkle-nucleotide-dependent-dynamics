# MM-GBSA on the matched nucleotide models

**Status: working, validated machinery; a result that does not support a ranking of the
nucleotides.** The headline finding is negative, and the two most useful things in this report are
the method traps in *Two ways to get this silently wrong* and the model-bias argument in *What the
differences do and do not say*. Written 31 December 2026, after the docking test in
`reports/DOCKING.md`.

## Why this, and why now

The docking test answered its question and closed a door. Sampling was fine — against the 8E2L
cryo-EM pose the best of twenty poses came within 1.79 Å — but the scoring function ranked a 4.6 Å
decoy above it by 2.3 to 2.9 kcal/mol, and it placed all five nucleotides inside a range narrower
than its own error. An empirical docking score cannot tell ATP from UTP in this pocket.

MM-GBSA is the next rung: the same force field the simulations use, a physical decomposition rather
than a fitted score, and no GPU required. It is also exactly the calculation that will be waiting
when production trajectories exist, because the machinery is identical and only the number of frames
changes. What it cannot do is stand in for those trajectories, which is the whole of the caveat
below.

## What is computed

In the single-trajectory decomposition, complex, receptor and ligand are taken from one set of
coordinates, so every bonded term is identical in all three and cancels exactly. What remains is

    dG = dE_MM + dG_solv

    dE_MM   = ligand-receptor Coulomb + Lennard-Jones, in vacuo, every pair, no cutoff
    dG_solv = G_GB+SA(complex) - G_GB+SA(receptor) - G_GB+SA(ligand)

**No entropy term is included.** A configurational entropy needs an ensemble and a normal-mode or
quasi-harmonic calculation, and neither exists here.

### The two ligand groupings

The site holds an NTP(4-), one Mg(2+) and three explicit first-shell waters (D5), so where the
boundary is drawn changes the answer completely. Both groupings are reported.

| Grouping | Ligand | Rationale |
|---|---|---|
| `cluster` (default) | NTP + its Mg + its three waters | The Mg-triphosphate ion pair is internal to the ligand, so it cancels. This is the grouping to read. |
| `ntp` | the NTP alone | The Mg and the waters count as receptor, so the Mg-triphosphate ion pair falls inside the cross term and swamps everything else. Reported to show how large that effect is. |

## Two ways to get this silently wrong

Both were found by measurement in the course of this work, and both return a plausible-looking
number rather than an error. They are the most portable part of this report.

**1. The dispersion term comes out as exactly zero.** This force field applies NBFIX (D4), so
OpenMM leaves every epsilon in the `NonbondedForce` at zero and puts the whole of the dispersion in
a `CustomNonbondedForce` with per-pair `acoef`/`bcoef` tables. Reading sigma and epsilon from the
`NonbondedForce` — the obvious thing, and what the first version of this script did — therefore
returns **0.0** for the Lennard-Jones term, with no warning. The script now asserts that those
epsilons are zero and takes the term from the NBFIX force itself, by giving that force a single
interaction group of ligand against receptor, so the pair coefficients are the force field's own.
The term is worth -136 kJ/mol for ATP at site 1, so the error is not small.

**2. A cutoff on the GB pair sums is wrong by a factor of two.** A 2.5 nm cutoff makes the
solvation term about 25 times cheaper and was the original default. It gives dG_solv = +1743 kJ/mol
for ATP site 1; with no cutoff the same site gives **+3646**. Truncation does not cancel in the
complex - receptor - ligand subtraction: the receptor carries +30 e, and the charge dropped beyond
the cutoff differs between the complex and the receptor. No cutoff is now the default, at about 16
minutes a site against 35 seconds.

## Validation

| Check | Result |
|---|---|
| Direct Coulomb sum against the same sum built as an OpenMM force | agrees to **0.000 kJ/mol** |
| Dispersion term present at all | **-136.1 kJ/mol** for ATP site 1, against 0.0 from the naive route |
| No bond or 1-4 exception crosses the ligand boundary (required for dE_MM to be exact) | asserted for every site of every run; none found |
| Repeat runs of the same site | identical to the last decimal |
| Two independent implementations of the dispersion term (OpenMM's force reused in place; the same force rebuilt from its pair tables) | agree exactly |
| Cutoff sensitivity of dG_solv | **not insensitive**: see above. All headline numbers are computed with no cutoff |

## Results

### The comparison across nucleotides: no cutoff, site 1, `cluster`

This is the defensible table. One site, computed exactly, under the five nucleotides.

Site 1 is not a representative site. In the six-site runs below it comes last or next to last by
dG_total in **every** condition, and its dispersion term is the weakest of the ring in every
condition (-136 against -153 to -166 for ATP, and the same pattern throughout), so this is a
property of the model's ring geometry rather than of any nucleotide. The same site is used for all
five conditions, so the comparison stays matched and the *differences* are the point; the
magnitudes are the low end of the ring, not its average.

| Condition | dE Coulomb | dE Lennard-Jones | dG solvation | dG total | vs ATP |
|---|---|---|---|---|---|
| ATP | -4390.7 | -136.1 | +3646.3 | **-880.5** | reference |
| UTP | -4390.0 | -106.2 | +3569.8 | **-926.4** | -45.9 |
| CTP | -4386.3 | -97.1 | +3561.5 | **-921.9** | -41.4 |
| dGTP | -4456.5 | -142.8 | +3707.1 | **-892.2** | -11.7 |
| GTP * | -4489.1 | -137.5 | +3655.4 | **-971.3** | -90.8 |

All values kJ/mol. \* GTP is the AlphaFold3 reference model (D1), not one of the five conditions.

### How much of that is geometry: 2.5 nm cutoff, all six sites

**These magnitudes are truncated and wrong**, for the reason given above. They are shown for one
purpose only: the spread across the six sites of one ring measures how far geometry alone moves each
term, and that spread is the yardstick the table above has to be read against.

#### Ligand = NTP + its Mg + its three first-shell waters

The default, and the one to read: the Mg-triphosphate ion pair is internal to the ligand here, so it cancels.

| Condition | dE Coulomb | dE Lennard-Jones | dG solvation | dG total | vs ATP |
|---|---|---|---|---|---|
| ATP | -4516 ± 72 | -153 ± 10 | 1786 ± 24 | **-2883 ± 57** | reference |
| UTP | -4485 ± 53 | -122 ± 8 | 1750 ± 38 | **-2856 ± 35** | +27 |
| CTP | -4457 ± 40 | -121 ± 12 | 1737 ± 30 | **-2841 ± 27** | +42 |
| dGTP | -4534 ± 50 | -160 ± 9 | 1835 ± 22 | **-2858 ± 46** | +25 |
| GTP * | -4576 ± 54 | -153 ± 9 | 1826 ± 44 | **-2904 ± 27** | -20 |

#### Ligand = the NTP alone; the Mg and the waters count as receptor

Shown for contrast. The Mg-triphosphate ion pair now falls inside the cross term and roughly doubles every total, which is the single clearest demonstration in this report that these magnitudes are an artefact of where a boundary is drawn.

| Condition | dE Coulomb | dE Lennard-Jones | dG solvation | dG total | vs ATP |
|---|---|---|---|---|---|
| ATP | -9729 ± 48 | -93 ± 14 | 4165 ± 38 | **-5658 ± 47** | reference |
| UTP | -9699 ± 52 | -62 ± 18 | 4126 ± 53 | **-5635 ± 45** | +22 |
| CTP | -9687 ± 59 | -55 ± 16 | 4115 ± 48 | **-5627 ± 25** | +31 |
| dGTP | -9817 ± 63 | -93 ± 15 | 4258 ± 36 | **-5652 ± 43** | +6 |
| GTP * | -9801 ± 58 | -97 ± 11 | 4221 ± 36 | **-5677 ± 50** | -19 |

All values kJ/mol, mean ± SD over the six sites of one ring. \* GTP is the AlphaFold3 reference model (D1), not one of the five conditions.

**The spread is not a standard error.** The six sites of one ring are chemically identical and are not independent (D12); they differ only in model geometry. Their SD is therefore a direct measure of how far geometry alone moves each term, and it is the right yardstick for every difference in the table.

## What these numbers are not

**There is no trajectory.** Every figure above comes from one geometry: the relaxed AlphaFold3 model
of D1 and D11, which by design carries identical protein coordinates in all five conditions.
MM-GBSA is meant to be averaged over an ensemble. A single frame carries no conformational
relaxation at all, so what is computed is a property of that one geometry and of the force field,
not an estimate of binding. This is not a presentational caveat that careful wording can soften; it
is what the numbers are.

**The magnitudes are meaningless as binding free energies.** The `cluster` ligand carries a net
charge of -2 e and the dry hexamer carries +30 e, so dE_coulomb is dominated by a monopole-monopole
term that GB screens only in part. That is why dG_total lands near -900 kJ/mol, about -215
kcal/mol, which is absurd for a nucleotide binding a protein. Charged ligands are the textbook
failure case for MM-GBSA magnitudes. Nothing here should be quoted as a binding energy, a
dissociation constant, or anything convertible to one.

**Mg(2+) is where GB is weakest.** It is absent from the mbondi2 table and falls through to a
generic 1.5 Å radius with a default screen parameter. A divalent metal at the heart of the site is
exactly where an implicit-solvent model is least trustworthy. The `cluster` grouping is the default
precisely so the metal sits inside the ligand, where its enormous interaction with the triphosphate
is internal and cancels; the `ntp` table shows what happens when it does not.

**The three explicit waters sit inside an implicit solvent.** That hybrid has no clean
interpretation. Under `cluster` they travel with the nucleotide, so at least their binding to it
cancels too.

**No comparison with the measured K_1/2 is made here, deliberately.** Those values come from
unwinding endpoints, not binding measurements, so they are not dissociation constants; and this
calculation has no entropy term and one frame. Correlating the two would be the kind of
unmatched-assay inference the project's rules forbid, and agreement or disagreement would carry no
information either way.

## What the differences do and do not say

Because D1 fixes the protein coordinates identically across conditions, and `scripts/ff.py` gives
all four nucleotides the same triphosphate parameters, everything that differs between conditions
comes from the base and, for dGTP, the missing 2'-OH. The monopole term is the same in all of them.
So a difference between two conditions is far better conditioned than either absolute value.

Three things follow, and none of them is a ranking.

**The spread between conditions is the size of the spread within one ring.** Differences from ATP
run from 12 to 91 kJ/mol; the site-to-site SD of the same quantity, across six chemically identical
sites that differ only in model geometry, is 27 to 57 kJ/mol. Most of the table is inside the noise
that geometry alone generates.

**The one condition that stands out is the one the pocket was built around.** GTP is the most
favourable by 45 kJ/mol over the next, and GTP is the AlphaFold3 reference model: every other
nucleotide was exchanged into a site modelled around it, with only R601 and the base relaxed (D11).
A ranking in which the reference model wins is the signature of model bias, not of chemistry. This
is the clearest single reason not to read the table as selectivity.

**The only term that separates cleanly is dispersion, and it separates by size.** Purines give -136
to -143 kJ/mol and pyrimidines -97 to -106, a gap of about 30 kJ/mol against a site-to-site SD of
8 to 12 — comfortably resolved, and comfortably trivial: a purine is a bigger base, so it makes more
van der Waals contact with the same pocket. The electrostatic and solvation terms, which is where
selectivity would have to live, do not separate at all.

## What would make this meaningful

Nothing here needs rebuilding; the script already takes the frame-averaging path. What it lacks is
frames.

1. **Production trajectories**, which need the user's explicit approval and a GPU. With an ensemble
   per condition the conformational relaxation that is entirely missing now would be present, each
   nucleotide would be scored in a pocket relaxed around itself rather than around GTP, and the
   model-bias argument above would no longer apply.
2. **Per-residue decomposition**, cheap once an ensemble exists, which says which contacts carry a
   difference instead of reporting a single total.
3. **Alchemical free energy** if a real ranking is ever wanted. It is the only method in reach that
   would give one, and it needs more GPU time than the production runs themselves.

## Scope and reproduction

In scope: WT, the five nucleotide conditions, no new structures, no production MD, nothing written
to `inputs/`. This is analysis of structures that already exist.

```bash
python scripts/81_mmgbsa.py --condition ATP --sites 1 --validate
```

```bash
python scripts/81_mmgbsa.py --condition ATP --group ntp --cutoff 2.5 --validate
```

Outputs land in `analysis/mmgbsa/<condition>_<group>_<cutoff>.json`, one file per run, holding every
site's terms and the spread across sites. Runs are idempotent and skip finished output unless
`--force`. With no cutoff, about 16 minutes a site on four CPU cores; with a 2.5 nm cutoff, about 35
seconds a site plus 75 seconds of setup.

The environment is the project's own `twinkle-md` (`environment.yml` already pins `openmm>=8.3`), so
no new environment file is needed. Implicit solvent is requested by adding `implicit/obc2.xml` to
the `ForceField` file list; the legacy `implicitSolvent=app.OBC2` argument to `createSystem` does
**not** work with this force field and fails with `ValueError: The argument 'implicitSolvent' was
specified to createSystem() but was never used`.
