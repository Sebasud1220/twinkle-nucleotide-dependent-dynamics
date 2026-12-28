# Δcap: what the AlphaFold3 predictions show

Written 25 December 2026 from two AlphaFold3 jobs you supplied, `DIFF_6UTP_6MG` (seed 10) and `DIFF_6GTP_6MG_1`
(seed 200242167): six copies of the Δcap sequence with six nucleotides and six Mg. Five models each, ten in all.
Everything below is a property of predicted coordinates. None of it is an experimental structure, and none of it is
a simulation. Scripts: `scripts/73_dcap_af3.py` (tables) and `74_dcap_render.py`, `75_dcap_figure.py` (figure).

## The construct in the file

The supplied sequence is 642 residues against 653 for WT. The missing block is human **622–632**, NKNSLTFSIPP:
eleven residues, one more than the cap as the manuscript defines it (623–632). The prediction therefore also removes
N622, and it joins F621 straight to N633.

Checked against your annotation on 26 December: **the Δcap and ΔCTT constructs both keep N622 and cut from K623**, so
Δcap is 623–632 and ΔCTT is 623–684, as the manuscript already said. The models are one residue shorter at the junction
than the protein. For everything measured here that residue is at the edge of the deletion and not in the nucleotide
site, so the comparisons stand. A prediction of the exact construct would remove the discrepancy; on 26 December you
chose to keep these models, so the manuscript states the one-residue difference rather than predicting again.
Both jobs carry the same sequence, so the UTP and GTP sets differ only in the nucleotide and the seed.

## What changes, and what does not

| Measurement | WT prediction | Δcap prediction | Comment |
|---|---|---|---|
| Rotation between neighbours | 60.00 ± 0.21° | 60.00 ± 0.18° (GTP), 59.99 ± 0.21° (UTP) | closed, flat, six-fold in every model |
| Rise along the axis | 0.12 ± 0.10 Å | 0.11 ± 0.07 Å | no staircase; 8E2L has 58.3–58.9° and 4.9 Å |
| Cα RMSD, motor core | 0.15–1.29 Å (WT against WT) | 3.11–3.26 Å (GTP), 3.46–3.98 Å (UTP) | 3–4× the prediction-to-prediction baseline |
| Ranking score / ipTM | 0.63 / 0.56 (GTP) | 0.65 / 0.59 (GTP) | confidence does not fall without the cap |
| pLDDT across the junction | 63.3 | 62.4 (GTP), 63.7 (UTP) | the new 621–633 joint is no worse than WT there |
| K421–phosphate | 2.99 ± 0.18 Å | 3.07 ± 0.17 Å | Walker A contact kept |
| R609′–γ-phosphate | 3.05 ± 0.38 Å | 3.00 ± 0.30 Å | trans arginine finger kept |
| E445–Pγ | 3.07 ± 0.23 Å | 3.58 ± 0.29 Å (GTP), 3.79 ± 0.37 Å (UTP) | catalytic glutamate sits further out |
| F621–base | 3.28 ± 0.07 Å | 3.80 ± 0.31 Å (GTP) | stacking loosens and scatters |
| F628–base, K623–D613′ | 3.38 ± 0.12 Å, 2.68 ± 0.09 Å | removed | deleted by construction |
| Nucleotide solvent exposure | 10.1 ± 1.5% of free | 12.4 ± 1.6% (GTP), 6.8 ± 3.1% (UTP) | the site does not gape open |
| Buried surface per subunit pair | 5,755 Å² (GTP) | 5,974 Å² (GTP) | the same total, differently composed |
| Junction in the model | F621–N622–K623… | F621–N633, N622 also removed | one residue more than the construct |

Five findings follow.

**1. The predicted ring survives the deletion.** Every interface in every Δcap model is a 60° step with no rise, the
ring closes on six subunits, and all six nucleotides stay bound. This agrees with the mass photometry, where Δcap keeps
a hexamer peak. It is also the weakest kind of agreement: AlphaFold3 returns a symmetric closed hexamer for wild type
too, including for conditions where the experiment shows other species, so these models cannot be used to argue about
ring size. The one structure here that is not symmetric is the cryo-EM staircase of 8E2L.

**2. The motor domain is not the same protein without the cap.** Superposed on the matched wild-type prediction, the
Δcap motor core sits 3.1–4.0 Å away, while two wild-type predictions of the same protein sit 0.15–1.3 Å apart. The
deviation is therefore a response to the deletion, not model noise. The ring geometry absorbs none of it: the
subunit-to-subunit step is unchanged, so the change is inside each subunit.

**3. The catalytic contacts are kept and the catalytic glutamate is not.** K421 still holds the phosphates, and the
trans arginine finger R609′ and K607′ still reach the γ-phosphate, at distances that match wild type within the spread
of the models. E445, the catalytic glutamate, moves 0.5–0.7 Å further from Pγ in every Δcap model. If that shift is
real it would slow chemistry without abolishing nucleotide binding, which is the shape of the measured Δcap behaviour
(hydrolysis at 127% of the wild-type amount with fork DNA, unwinding low). It is a 0.5 Å difference in a prediction, so it is a hypothesis for simulation,
not a result.

**4. The site loses its lid and partly regains one.** Over the thirty wild-type GTP sites, K623, L626 and F628 contact
the nucleotide in 80%, 100% and 100% of sites. In Δcap those contacts are gone, and residues **634 and 635 — the first
residues of the distal tail — take their place in 40% and 53% of sites**, while the trans contact at 581 rises from 47%
to 83% and the cis contact at 416 from 23% to 43%. The nucleotide ends up 12.4% exposed against 10.1% in wild type:
the pocket is uncovered, but not opened. This gives a structural reading of why ΔCTT is worse than Δcap in every assay:
ΔCTT removes the cap **and** the residues that stand in for it.

**5. The ZBD takes up interface surface in the predicted ring.** The subunit pair buries much the same total in both,
5,974 Å² in Δcap against 5,755 Å² in wild type, but the ZBD contributes 945 Å² of it against 113 Å², while the RPD falls
from 557 to 83 Å² and the distal tail from 400 to 98 Å² (means over the five models of each job).
Treat this with care: the ZBD is the least confident part of every model (pLDDT 61–63), and a rearrangement of the
least confident region is the easiest thing for a predictor to get wrong. It is listed here because it is measurable
and reproducible across the models, not because it is established.

## What these models cannot answer

- **Aberrant oligomers.** AlphaFold3 was given six chains and returned a six-fold ring; it was never free to build
  another stoichiometry. The larger species of ΔCTT and ΔZBD remain a question for mass photometry and for geometry
  arithmetic, not for these files.
- **The effect of DNA.** The Δcap jobs contain no DNA. The matched wild-type UTP job contains a fork, so the UTP
  comparison mixes two differences; the GTP comparison is clean, and the text above leans on it.
- **Dynamics.** Every number is one static pose. The E445 shift, the loosened F621 stacking and the 634–635
  substitution are the three things worth testing in simulation.

## What this unblocks

Decision D15 refused to build a Δcap model for MD because the internal deletion leaves C621 and N633 18.5 Å apart and
that is a prediction problem. These files are that prediction. A Δcap system can now be built the same way as ΔZBD,
ΔCTT and Δtail, from `inputs/af3/dcap_6utp_6mg/fold_diff_6utp_6mg_model_0.cif`, once you confirm the construct
boundaries. Production still needs a GPU and your approval.
