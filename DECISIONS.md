# Decisions

Each entry gives the choice, the reason, and what would change it. **Needs your call** marks the open ones.

| # | Choice | Reason | Would change it |
|---|---|---|---|
| D1 | One protein model for all five conditions: AF3 WT + GTP, model 3. The nucleotide is exchanged in place and the protein is frozen during the exchange. | Differences between AF3 models follow the sample number, not the nucleotide. Five separate predictions would mix model noise with nucleotide effects. Protein coordinates are identical across conditions (0.000 Å shift). | An experimental human hexamer with nucleotide |
| D2 | **Needs your call.** No DNA in the primary set. | The AF3 fork placements have ipTM up to 0.22 and clash with the protein. Experimental DNA exists only in 8E2L (*L. calcarifer*, E325Q, staircase ring). Adding it means a different ring shape. | You want the DNA-bound state: template ssDNA and ring from 8E2L, same five conditions, about the same cost again |
| D3 | All six sites are filled in ATP, UTP, CTP and dGTP. None are filled in Apo. | Same occupancy in every condition. 8E2L has 5 of 6 filled. Full occupancy is a modeling choice and says nothing about concentration. | A mixed-occupancy set (extra runs) |
| D4 | CHARMM36m protein, CHARMM36 2024 nucleic acids, TIP3P, NBFIX. ATP and dGTP assembled from the published CHARMM fragments. | Same source for all four nucleotides. Parameters checked in `tests/test_parameters.py` (14 tests). | — |
| D5 | NTP⁴⁻ with one Mg²⁺ per site and three explicit first-shell waters. | Nonbonded Mg²⁺ does not exchange ligands on this time scale, so the coordination seen is the one we built. It must not be reported as a result. | — |
| D6 | Rhombic dodecahedron, 195 Å image distance, about 522,000 atoms. | The tails extend far from the ring. Closest periodic approach is 26.5 Å at the start. | Removing disordered tails would halve the size but changes the construct |
| D7 | One protonation state for all conditions, pH 7.5. K607 stays charged although its predicted pKa is 5.7. | Keeps the systems matched. K607 sits near a γ-phosphate that PROPKA does not model well. | — |
| D8 | Hydrogen masses 3.024 Da, 4 fs step, PME, 1.2 nm cutoff, 310.15 K, 1 bar. | Matches CHARMM practice for the cutoff and your assay temperature. | — |
| D9 | 50 mM KCl in place of 50 mM K-glutamate. The 10 mM bulk Mg²⁺ is left out. | Glutamate has no benefit here, and bulk Mg²⁺ would bind the tails and never leave. | — |
| D10 | cis peptides at 239 and 517 are kept. B682–683 was turned to trans. | 239 and 517 are cis in every chain. B683 was cis in one tail only, a model error. | — |
| D11 | R601 and the base were relaxed before the exchange (2.2–2.6 Å in AF3, 3.1 Å after). | The AF3 overlap is not physical. All else moved 0.13 Å (CA RMSD). | — |
| D12 | Three replicas per condition; replicas are the unit of replication. The first 20 ns are discarded. | Six sites in one ring are not independent. | Longer or more replicas if the PCA test fails |
| D13 | Checkpoint segments of 1 ns. | A 5 ns segment would lose up to half a day on a slow GPU. | — |

## Limits that no run length removes
Classical MD does not give hydrolysis rates, unwinding rates, affinities, oligomer equilibria or proof of allostery. 8E2L is a different species with an inactivating mutation. Residues 32–59 and 633–684 have low AF3 confidence, so their starting positions are arbitrary.

## D14 — The tail's starting conformation is one of several, and AlphaFold3 does not choose between them
Across the 15 AlphaFold3 models the tail (633–684) sits 17–22 Å from the ring axis in samples 3 and 4 and 55–75 Å in
samples 0–2, with pLDDT ≈ 37. Our five wild-type systems inherit one of those placements (the near-axis one). The
nucleotide comparison is unaffected — every system shares the same protein coordinates — but any result that depends on
where the tail is must be treated as conditional on that choice. If the tail becomes the question, seed replicas from
at least two placements. Recorded 25 December 2026.

## D15 — Δcap is not built by deletion
Removing 623–632 leaves C622 and N633 18.5 Å apart. Closing that by restrained minimisation would invent a backbone
path through the region the construct is meant to probe. Δcap waits for a predicted structure of its own sequence.
ΔZBD, ΔCTT and Δtail are terminal truncations and are built from the shared wild-type coordinates. Recorded 25 December 2026.
