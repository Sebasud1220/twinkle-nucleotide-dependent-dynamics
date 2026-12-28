# ΔZBD, ΔCTT, Δcap and Δtail: what the structures already say

Static, structure-based analysis of the four deletion constructs, run before any molecular dynamics.
Everything here comes from the prepared wild-type hexamer (AlphaFold3, relaxed), the cryo-EM structure 8E2L
(*Lates calcarifer*, with ssDNA and ATP) and the published mass photometry peaks.
Numbers: `analysis/variants/*.csv`. Figure: `figures/variants/Fig_variants.{svg,pdf,png}`. Script: `scripts/70_variants.py`.

**None of this establishes a mechanism.** Predictions are not conformations, one cryo-EM structure is one state, and
nothing below measures an oligomerisation equilibrium, an unwinding rate or a causal path.

---

## 1. No deletion dismantles the subunit–subunit interface

One pair of neighbouring subunits buries **5,627 Å²** in the prepared hexamer. By region:

| region | cis face (Å²) | trans face (Å²) | share of the interface |
|---|---|---|---|
| helicase (385–622) | 2,587 | 1,054 | 65 % |
| linker (361–384) | 0 | 1,134 | 20 % |
| RPD (171–360) | 0 | 425 | 8 % |
| ZBD (32–170) | 166 | 6 | 3.0 % |
| tail (633–684) | 29 | 159 | 3.3 % |
| cap (623–632) | 70 | 0 | 1.3 % |

So ΔZBD removes 3.0 % of the interface, Δcap 1.3 %, Δtail 3.3 %, ΔCTT 4.6 %. Each construct should still be able to
form a hexamer, and mass photometry shows that each one does. Whatever produces the aberrant species, it is not the
loss of the ring interface.

Deleting the cap is also the only one of the four that **uncovers** protein surface (+247 Å² per subunit, upper bound,
rigid neighbours); removing the ZBD or the tail mostly carries away surface those regions contributed themselves
(−7,820 and −5,574 Å² per subunit).

## 2. The extra ΔZBD and ΔCTT species is twice the ring, not a larger ring

The ratio between a construct's two upper peaks needs no monomer mass and no calibration:

| construct | ring species | large species | ratio |
|---|---|---|---|
| ΔZBD | 6.97 | 13.45 | **1.93** |
| ΔCTT | 5.83 | 11.11 | **1.91** |

Both are two-to-one within the width of the peaks. A single ring of 11 or 13 subunits is a different claim, and the
geometry argues against it: closing a ring of *n* subunits needs 360/*n* degrees between neighbours — 32.4° for 11,
26.8° for 13.4 — while the rotation measured between adjacent subunits is **59.8–60.5°** in the AlphaFold3 hexamer
(rise ≈ 0.05 Å, a flat ring) and **58.3–58.9°** in 8E2L (rise 4.9 Å, the staircase). Deleting 10 to 62 peripheral
residues would have to change every interface by ~28° to give an 11-mer. Two rings associating is the smaller claim.

Reading the peaks as masses depends on which monomer mass the subunit axis was built on, which the archived data does
not record (`analysis/variants/mass_peaks.csv` gives both readings; monomer masses are 73.5 kDa for WT 32–684, 57.9
for ΔZBD, 66.9 for ΔCTT, 68.0 for Δtail, 72.4 for Δcap, no tag). On the wild-type axis the ΔCTT species is 816 kDa =
12.2 ΔCTT subunits; on its own axis it is 743 kDa = 11.1. **Either way it is twice the ring.**

## 3. The two regions whose loss gives doubled species sit on the ring's faces

Along the ring axis (median Cα, +z = the face the ZBD is on): ZBD **+28 Å**, RPD +21, linker −8, helicase −17,
cap **−30 Å**, tail **−61 Å**. The ZBD caps one face and the cap/tail the other. Both ΔZBD and ΔCTT strip an axial
face; Δtail, which removes the most distal part of the same face, does not give a doubled species — and Δcap, which
removes only ten residues of it, does not either.

A face-to-face association of two rings once a face is stripped is therefore a hypothesis worth testing, and it is
testable without simulation: negative-stain EM or crosslinking of the ΔCTT and ΔZBD samples would show whether the
large species is two stacked rings.

## 4. The cap reaches the nucleotide, not the DNA

In the prepared structures, three of the ~25 residues within 4.5 Å of the nucleotide are cap residues: **623, 626 and
628** (623 and 628 for dGTP). Both Δcap and ΔCTT remove them, and both hydrolyse at or above wild type (127 % and
209 %). The cap touches the chemistry without being needed for it.

In 8E2L — the only structure here that holds DNA — only helicase-domain residues contact the ssDNA (47 contacts over
six chains, closest K561 2.3 Å, Y532 2.6 Å, R560 2.8 Å, G575/S576 2.8–2.9 Å). The cap's closest approach to that DNA
is **23.9 Å**. So the DNA-binding defect of Δcap is not the loss of a direct contact in this state. The structure holds
12 nucleotides inside the channel and no fork, so it says nothing about the excluded strand or the fork junction.

## 5. Δtail: what can and cannot be said about the extra unwinding

The tail is 52 residues, 3.3 % of the interface, and the part of the protein that AlphaFold3 is least sure about
(pLDDT ≈ 37). Across the 15 models its distance from the ring axis has no consensus: medians 17–22 Å in samples 3 and
4, 55–75 Å in samples 0–2 — the same sample-index dependence found for the rest of the model set, not a
nucleotide-dependent difference.

In the sample our simulation systems were built from, the tail lies **along the axis below the C-terminal face**
(radius 9–10 Å at residue 652, 54 Å below the ring), i.e. past the exit the translocating strand takes. If that
placement is right, the tail sits where it could hold the product strand, and removing it would raise unwinding while
removing a drag that also consumes nucleotide — which is the pattern measured (hydrolysis 33 % of WT, unwinding
plateau 72 ± 4 % against 44 %). **This is a hypothesis generated by a low-confidence prediction, not a result.**

Testing it properly needs a DNA-bound starting structure, which we do not have: the AlphaFold3 fork models score
ipTM ≤ 0.22 with up to 414 clashes, and 8E2L lacks the tail entirely (its chains end at human 632).

---

## Models built for simulation

`structures/variants/{construct}_{Apo,UTP}_dry.cif`, each built from the **same relaxed wild-type coordinates** as the
five wild-type systems, so every comparison starts from one architecture:

- **ΔCTT** (623–684 removed), **Δtail** (633–684), **ΔZBD** (32–170) — terminal truncations; the new terminus is
  completed and only the residues within three of the cut are allowed to move.
- **Δcap** (623–632) is **not built**. It is an internal deletion, and removing it leaves C622 and N633 **18.5 Å**
  apart. The real construct must re-route the chain there; pulling the ends together would invent a conformation.
  This one needs a prediction of the Δcap sequence (AlphaFold3 or equivalent), which is a job you can submit.

## What simulation would add, and what it cannot settle

Can be addressed, with the production runs: whether the stripped face after ΔZBD/ΔCTT becomes hydrophobic and flat
enough to favour association; whether the cap's contacts with the nucleotide gate the pocket (and so whether removing
it loosens the site, consistent with higher hydrolysis); how far the tail travels from the channel exit and what it
contacts; whether the ring interface changes in each construct.

Cannot be addressed by classical MD at this scale: the oligomerisation equilibrium itself, unwinding or hydrolysis
rates, binding affinities, or a causal allosteric path. Correlated motions remain hypotheses.

## Open items

1. **Δcap structure** — predict the deletion construct; drop the model in `inputs/af3/` and this pipeline will build it.
2. **Which monomer mass the legacy mass photometry axis used** — it changes the absolute subunit counts, not the 2:1 ratios.
3. **Tail starting conformation** — AlphaFold3 does not agree with itself. If the tail matters to a result, replicas
   should be seeded from more than one of its placements (see `DECISIONS.md`, D14).
4. **A DNA-bound starting structure** — without one, nothing about unwinding can be simulated directly.
5. **Production approval and a GPU** — `reports/RESOURCES.md`. The four constructs add 8 systems; at 3 × 100 ns each
   that is roughly double the wild-type cost.
