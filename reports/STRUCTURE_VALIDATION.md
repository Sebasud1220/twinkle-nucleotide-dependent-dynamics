# Starting structures: what was checked

Numbers come from `analysis/validation/` (scripts 01–05). Residues use human numbering.

| Set | Ring | Rise between subunits | Atom clashes | cis peptides besides 239/517 | F621–base | F628–base | K623–D613′ |
|---|---|---|---|---|---|---|---|
| AF3 GTP, 5 models | planar hexamer | 0.1–0.2 Å | 0–19 | 0–12 per model, all in the tail | 3.5–3.6 Å, 14–18° | 6.0–6.2 Å, 50–57° | 2.6–2.7 Å |
| AF3 CTP, 5 models | planar hexamer | 0.1–0.2 Å | 0–20 | 0–12, tail | 3.6 Å, 21–24° | 5.8–6.2 Å, 57–63° | 2.6–2.7 Å |
| AF3 UTP + fork, 5 models | planar hexamer | 0.2–0.3 Å | 25–414 | 3–36, tail | 3.4–3.6 Å, 16–19° | 5.6–6.0 Å, 54–58° | 2.4–2.7 Å |
| 8E2L (*L. calcarifer*, E325Q, ATP, DNA) | staircase hexamer | 10.7 Å | 0 | 1 | 4.0 Å, 37° | 6.0 Å, 61° | 6.7 Å |
| 7T8B / 7T8C (human W315L, no nucleotide) | planar octamer / heptamer | 0.1 Å | 0 | 0 | — | — | — |

## Conclusions used downstream
1. **Start model:** AF3 GTP model 3: no clashes, and one wrong tail peptide (B682–683), corrected before use.
2. **The AF3 models are not evidence for a nucleotide effect.** Across GTP and CTP, models with the same sample number match better (motor RMSD 0.13 Å for model 0) than models with the same nucleotide (0.5–0.9 Å).
3. **The planar ring is a prediction.** The only structure with nucleotide and DNA is a staircase, 6.9 Å away over the hexamer core. DNA-free runs start planar and may stay so.
4. **K623–D613′ is uncertain.** 2.6 Å in AF3 and 6.7 Å in 8E2L, where K623 is nearer D611′.
5. **UTP + fork models are not usable for DNA:** highest protein–DNA ipTM 0.22, up to 414 clashes. Only the UTP base geometry was used, as a template.
6. **R601 overlapped the base** in all AF3 pockets. It was relaxed to 3.1 Å before the nucleotides were exchanged.
7. **Low-confidence regions:** 32–60 (pLDDT about 43) and 633–684 (about 37). Treat any motion there as sampling from an arbitrary start.

## The five simulation systems
| Condition | Atoms | Waters | K⁺ / Cl⁻ | Protein shift from shared model | Closest nucleotide–protein contact | Closest periodic image |
|---|---|---|---|---|---|---|
| Apo | 522,155 | 153,249 | 139 / 181 | 0.000 Å | — | 26.5 Å |
| ATP | 522,188 | 153,158 | 139 / 169 | 0.000 Å | 2.57 Å | 26.5 Å |
| UTP | 522,194 | 153,166 | 139 / 169 | 0.000 Å | 2.57 Å | 26.5 Å |
| CTP | 522,197 | 153,165 | 139 / 169 | 0.000 Å | 2.56 Å | 26.5 Å |
| dGTP | 522,197 | 153,161 | 139 / 169 | 0.000 Å | 2.57 Å | 26.5 Å |
