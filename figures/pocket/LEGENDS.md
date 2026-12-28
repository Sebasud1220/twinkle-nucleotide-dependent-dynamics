# Pocket figure legends (draft)

**Fig_pocket_main (proposed replacement for Fig. 8A).** *The cap closes over the nucleotide base in prediction and experiment, but its K623–D613 contact differs.* (A) AlphaFold3 model of the human Twinkle hexamer with GTP–Mg²⁺, viewed onto the motor face and colored by domain as in Figure 1. Residues 32–59 and 633–684 (mean pLDDT < 50) are omitted; the box marks one nucleotide site. (B, C) The same site viewed along the base plane in the human GTP model (B) and in the ATP-bound *Lates calcarifer* cryo-EM structure 8E2L (C). F621 stacks on the base and F628 meets it edge-on. K623 lies 2.7 Å from D613 of the adjacent subunit in the model but 6.7 Å away in the pocket shown from 8E2L (5.0–6.9 Å over five sites), where it reaches D611′ or G612′ instead (3.0–3.8 Å). P631 packs beneath the cap edge and P632 points outward; the *Lates* residue at 632 is isoleucine. Values beneath each panel are ring-centroid distances and interplanar angles for that pocket. (D, E) The triphosphate end of the same two pockets. 8E2L carries the E445Q-equivalent substitution (E325Q in *Lates*), so Q445 is shown. Primes denote the adjacent subunit. Dashed lines are measured nitrogen–oxygen or Mg²⁺–oxygen distances. Panels B–E show the pocket closest to the median geometry of its structure, superposed on motor-domain Cα atoms (91 atoms, 1.09 Å) with one camera per row. Residues use human numbering.

**Fig_pocket_nucleotides (supplementary).** *Predicted pocket geometry is similar across nucleotides.* (A) ATP in cryo-EM structure 8E2L. (B, C) UTP and CTP in AlphaFold3 models of human Twinkle. (D) dGTP, modelled by deleting the 2′-OH from the GTP pocket without moving any other atom; it is not an independent prediction. The UTP model comes from a prediction that also contained fork DNA; the DNA was placed with low confidence (ipTM ≤ 0.22) and clashes with protein, so it is not shown. View, colors and measurements follow the main figure.

**Fig_pocket_prolines (main or supplementary).** *P631 anchors the cap edge to the strand that carries F621.* (A) AlphaFold3 GTP model 3: P631 packs against the P618 backbone and E620 of its own subunit, while P632 points into solvent. (B) 8E2L: P631 keeps the P618 contact and I632 contacts D620. (C) AlphaFold3 GTP model 0: the cap edge is detached. P631 packs on residue 618 or 620 in 11 of 15 AF3 models and in all chains of 8E2L and 7T8B; it is detached in AF3 models 0 and 2 of the GTP and CTP jobs. Dashed lines mark closest heavy atoms within 4.5 Å.

**Fig_cap_residue_roles (supplementary).** *The prolines sit outside the nucleotide pocket.* Closest side-chain heavy-atom distance from each residue to the nucleotide, to non-local residues of the same subunit, and to the adjacent subunit, with the buried fraction of each side chain. Dots are sites, bars are medians, gray marks contact (≤ 4.5 Å). The isolated 8E2L point in several rows is the subunit without a bound nucleotide at the open edge of the ring. Sites within one ring are not independent, and the five AF3 models share one seed.

## What the static structures say about each residue
| residue | touches | reading |
|---|---|---|
| F621 | base (stacked), T423 of Walker A, L626, F628 | base platform; also touches the P-loop |
| F628 | base edge, F424 and G420 of the P-loop helix, F621 | wedge that braces F621 against the P-loop |
| L626 | ribose side, T457/Q458, F621 | packs behind F621 |
| K623 | adjacent subunit: D613′ (AF3) or D611′/G612′ (8E2L) | the only cap residue that bridges subunits |
| E445 | γ-phosphate, R609′, N517 | catalytic glutamate; not part of the cap |
| E620 | S629, P631 (AF3) or I632 (8E2L); R637 in AF3 | next to F621 in sequence; ties the strand to the cap edge |
| **P631** | **P618 backbone and E620, own subunit**; 70–85 % buried when packed | anchor for the cap edge |
| **P632** | little or nothing in AF3 (< 15 % buried); I632–D620 in 8E2L | mostly exposed; may limit backbone freedom |

**Working hypothesis (not a result):** P631 holds the cap edge on the strand that carries F621, two residues away from E620–F621. Losing that anchor could let the cap sample positions that no longer present F621, F628 and K623 correctly. Both prolines are > 10 Å from the nucleotide and never touch the adjacent subunit in any structure, so any effect on hydrolysis has to be indirect.

**Two facts this hypothesis must survive:** Δcap removes both prolines yet hydrolyses ATP at 127 % of WT, so the prolines are not needed for catalysis; a mispositioned cap would have to be worse than no cap. PPGG also lowers hexamers (34 → 21 %) and its fork binding does not saturate, which could explain lower DNA-stimulated hydrolysis without any pocket effect.

**What the WT simulations can test:** how long P631–P618/E620 contacts last, whether losing them coincides with loss of F621 stacking or K623–D611′/D613′ contact, and whether that depends on nucleotide. They cannot show what PPGG does; that needs mutant runs, which are outside the approved scope.

## Say this in the text or legend
- **R601 is not drawn.** In every AF3 pocket checked its guanidinium overlaps the base (NH1 to C5 ≈ 2.2 Å for GTP); in 8E2L the closest approach is 3.1–3.3 Å. A 2.2 Å heavy-atom separation is a steric overlap, so the "R601 H-bond" and "R601 π–cation 100 %" rows in the current Fig. 8B rest on that overlap for the AF3 pockets.
- These are single static coordinates. They show geometry, not nucleotide preference, affinity or dynamics.
- AF3 pockets for the four nucleotides differ less from each other than samples within one job do elsewhere in the ring, so similarity here is not evidence that the nucleotides behave the same.

## Color scheme (from the manuscript)
Domains as Fig. 1a: helicase #F5DF92 (drawn #F0D06E for contrast on white), cap #96B218, RPD #45778D, ZBD #77B6C8, linker #CAD4E0. Nucleotides as Fig. 2: ATP #3163AD, UTP #B13E20, CTP #754898, GTP #2D8467, dGTP #73BFA4. F621 is green because Fig. 1a highlights it with the cap sequence.

## Rebuild
```bash
python scripts/20_pocket_render.py --view cap && python scripts/20_pocket_render.py --view phos --only GTP,ATP
```
```bash
python scripts/21_hexamer_locator.py && python scripts/22_pocket_compose.py
```
