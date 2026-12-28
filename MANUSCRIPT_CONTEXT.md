# Manuscript context (extracted once; do not re-read the PDF except to verify a source)

Source: `inputs/manuscript/Twinkle_NAR_typeset.pdf` (sha256 f2b09226…422ce5a). Plain text: `inputs/manuscript/*.drive_text.md`.
"Hydrolysis without unwinding: nucleotide identity and a C-terminal cap shape DNA strand separation by human Twinkle" — Urbano, Putnam, Hart, Magana-Colin, Lee, Hernandez.

## Question
Why does nucleotide hydrolysis not necessarily translate into productive DNA unwinding? MD asks only whether nucleotide identity changes pocket geometry, cap behaviour and intersubunit communication. Experiments are motivation and constraint, not targets.

## Kinetics, WT (Table 1)
| NTP | endpoint K1/2 mM | fitted endpoint % | initial-rate K1/2 mM | rate at 2 mM %/min | pooled Pi release 0.5–2 mM, µM/min (95% CI) |
|---|---|---|---|---|---|
| ATP | 1.55±0.22 | 33.5 | 1.45 | 0.33 | 0.31 (0.04–0.59) |
| UTP | 0.84±0.17 | 43.6 | 1.31 | 0.90 | 0.42 (0.10–0.74) |
| CTP | not resolved | not resolved | – | 0.03 | 0.14 (0.03–0.25; p=0.022) |
| dGTP | 0.74±0.12 | 31.3 | 1.14 | 1.20 | 0.09 (−0.03–0.22; p=0.125, indistinguishable from background) |
| GTP | 1.26 | 34.2 | 1.34 | 0.40 | 0.25 (0.17–0.33) |

(Out of scope for MD: dATP 27.6 %, dTTP 10.8 %, dCTP not resolved.)
**Never compute coupling efficiencies from these**: unwinding (600 nM protein) and hydrolysis (300 nM) are unmatched assays. Coupled unwinding would release ~0.007 µM Pi/min, below the malachite-green floor (0.14 µM/min).

## Assay conditions
- Unwinding: 600 nM Twinkle (monomer), 50 nM fork, 500 nM trap, 50 mM Tris-HCl pH 7.5, 50 mM K-glutamate, 0.1 mg/ml BSA, 10 mM MgCl2, 37 °C.
- Hydrolysis: 300 nM Twinkle, 50 nM fork, 0–2 mM NTP, 50 mM Tris pH 7.4, 50 mM K-Glu, 5 mM DTT, 10 mM MgCl2, 45 min.
- Fork: 20-bp duplex, 5′ dT30 arm, 40-nt 3′ arm.

## Constructs (context only; no mutant simulations)
| construct | ATP hydrolysis −DNA, pmol | +DNA, pmol | % of WT (+DNA) | UTP unwinding plateau % |
|---|---|---|---|---|
| WT | 291±111 | 501±55 | 100 | 43.6±3.7 |
| PPGG (P631G/P632G) | not detected | 163±53 | 32 | 22.8±2.5 |
| ΔPP | 2±3 | 257±11 | 51 | not measured |
| Δcap (623–632) | 458±163 | 638±142 | 127 | not resolved |
| ΔCTT | 1029±332 | 1048±291 | 209 | not resolved |
| Δtail | not detected | 164±88 | 33 | 82.4±6.7 |
| ΔZBD | 591±4 | 544±116 | 109 | 29.1±1.7 |
| ΔPrimase | not detected | 134±190 | 27 | 75±8 % at 62.5 µM UTP |

Values near 160 pmol sit within one control width of baseline (manuscript caveat). ΔPP is undefined in the manuscript (author placeholder).
**Proline logic to respect:** PPGG lowers DNA-stimulated hydrolysis to 32 % and unwinding to about half; it does not abolish either. Δcap deletes P631/P632 too and hydrolyses at 127 %, so the prolines are not needed for catalysis itself. PPGG also lowers apo hexamers (34 → 21 %) and its fork binding does not saturate, so assembly/loading is a competing explanation.
DNA binding, WT Kd,app: fork 39±3 nM, ssDNA 29±7, dsDNA 30±3; Δcap binds neither ssDNA nor blunt dsDNA.
Mass photometry six-subunit %: WT 34 (100 nM); 31 apo → 87 +UTP → 77 +fork; Δtail 49 → 8 with fork; PPGG 21; Δcap ~50.

## Static structure (Table 4, mean±SD) — comparison values for Phase 3E
| | centroid Å | lateral Å | angle ° |
|---|---|---|---|
| F621, AF3 GTP (24 sites) | 3.56±0.06 | 0.76 | 15.5±1.6 |
| F621, 8E2L ATP (5 sites) | 3.98±0.02 | 0.51 | 34.3±7.0 |
| F628, AF3 GTP | 6.14±0.15 | 5.12 | 55.5±2.0 |
| F628, 8E2L ATP | 6.02±0.03 | 5.31 | 61.0±1.1 |

F628 closest heavy-atom distance 3.48±0.19 Å: contact without stacking.
Salt bridges reported invariant: K421, H558, trans-K607, trans-R609. R601 contacts the base; trans-D611 H-bonds ~half the sites; K623–trans-D613 2.63±0.02 Å (models).
Manuscript AF3 models: DNA-free WT with GTP–Mg, GDP–AlF4–Mg, GDP+Pi–Mg. **ATP, UTP, CTP and dGTP were not modelled there.**

## Elements
WT 32–684. F621–P632 = FNKNSLTFSIPP. Cap 623–632; distal tail 633–684; ZBD 32–170; RPD 171–360; linker 361–384; helicase 385–622. Walker A 415–423; E445; Walker B D516; H558; R601; Arg finger R609 (K607 with it).

## Working interpretations in the manuscript (hypotheses here)
Cap acts downstream of catalysis; tail restrains the motor; P631/P632 may rigidify the cap.

## Stated limits
Technical replicates of single preps; short fork; no Polγ/mtSSB; constructs compared across ATP hydrolysis and UTP unwinding.
