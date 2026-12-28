"""Supplement matched to the reorganized paper, December 2026 clean-up.

Six redundant figures are removed, the rest are renumbered in the order they appear, the tables lose the a/b split and
gain a reagent table built from the laboratory inventory, and every figure comes from the monochrome ink ladder.
The original is only read."""
import copy, re; from redline import *; import pandas as pd
import suppmap
from suppmap import FIG, TAB, CUT_FIG, N_FIG, N_TAB
import reagents
ROOT = Path(__file__).resolve().parents[2]; SUP = ROOT/"paper/figures/supp/btext"
R = Redline(ROOT/"inputs/paper_archive/TWINKLE_supplement.docx"); S = R.sub

# 1. the count sentence, before anything else moves
S(1, "Nucleotide choice and a ten-residue C-terminal cap shape DNA unwinding by human Twinkle", "Nucleotide hydrolysis does not predict DNA unwinding: the C-terminal cap and distal tail set the output of human Twinkle")
S(2, "S1–S31 and Supplementary Tables S1–S11", f"S1–S{N_FIG} and Supplementary Tables S1–S{N_TAB}")

# 2. figures that go: (image paragraph, legend paragraph). Nothing else in either document refers to them.
GONE = [(15, 16), (17, 18), (55, 56), (57, 58), (59, 60), (70, 71)]
for img, leg in GONE:
    R.drop(leg)
    R.drop(img)
    for r in list(R.b[img].findall(qn("w:r"))):
        if r.findall(qn("w:drawing")): R._dele(r)          # the picture goes with its legend

# 3. renumber every S reference in the original text
print(f"supplement: {suppmap.apply(R)} S references renumbered, {len(GONE)} figures removed")

# 4. figures, in the ink ladder
IMG = {13: "FigS02_trap", 19: "FigS03", 21: "FigS04", 23: "FigS05", 25: "FigS06_binding_assay", 27: "FigS07", 29: "FigS08",
       31: "FigS21", 33: "FigS22", 35: "FigS09_mass_photometry_assay", 37: "FigS10", 39: "Supp_Apo_25", 41: "Supp_Apo_50",
       43: "Supp_Apo_100", 45: "Supp_Apo_200", 47: "FigS11", 49: "Supp_Ligand_50", 51: "FigS20_ligands", 53: "Supp_Ligand_100",
       61: "FigS14_ligands", 63: "FigS15_alanine", 65: "FigS16_profile", 67: "FigS17_distance", 68: "FigS17_conservation",
       72: "FigS19"}
for i, f in IMG.items(): R.image(i, SUP/f"{f}.png", maxh=140 if i == 65 else 175)

# 5. text that the reorganization changed
S(20, "plotted in Figure 3.", "plotted in Figure 2E–H.")
S(12, "We’re missing the ∆CAP and the other potential mutants, we also loaded 1µg of protein per lane.", "We loaded 1 µg of protein per lane. The Δcap preparation is not shown.")
S(69, "(add prolines_by_clade.csv from Arturo's sequence-analysis data and summarize the clade pattern in Results.)", "[Add the clade analysis from Arturo’s prolines_by_clade.csv and summarize the pattern in the Results.]"); S(22, "Rates in Figure 5 are", "Rates in Figure 3 are")
S(24, "plotted in Figures 3 and 5:", "plotted in Figures 2 and 3:"); S(28, "fits of Figure 6, drawn", "fits of Figure 6D–F, drawn")
S(28, "fits in Figure 6 and", "fits in Figure 6D–F and"); S(36, "are in Figure 7A.", "are in Figure 6A.")
S(38, "We measured apo ΔPrimase at one concentration.", "We show apo ΔPrimase at one concentration.")
S(69, "F621 is magenta, F628 teal,", "F621 is coral, F628 green,"); S(69, "geometry of Figure 8C,", "geometry of Supplementary Figure S29B,")
S(84, "drawn in Figure 6.", "drawn in Figure 6D–F."); S(96, "plotted in Figure 7B,C.", "plotted in Figure 6B,C.")
S(96, "class in Figure 7C is", "class in Figure 6C is"); S(113, "curve in Figure 3.", "curve in Figure 2E–H.")
R.app(2, " Every label, axis and legend entry is in black; color carries the construct or the nucleotide in the marks only, "
         "and follows the main figures. Six figures of the earlier version that repeated main-text panels or exploratory fits "
         "were removed, and the remaining figures and tables are numbered in the order they appear.")

# 6. the four figures that came with the reorganization, numbered S26-S29
new = [("Supp_fit_comparison", f"Supplementary Figure S26. The construct responses to UTP need a floor and a Hill coefficient.", " Unwinding endpoints of WT (A), Δtail (B) and PPGG (C) with a Hill equation with a floor (solid) and the hyperbola through zero used previously (dashed). ΔAICc is the value for the hyperbola minus the value for the Hill equation, so positive values favor the Hill equation. Small symbols are replicates and large symbols are mean ± SE. The WT data do not distinguish the two models clearly. Supplementary Table S13 lists all models."),
 ("Fig_pocket_nucleotides", "Supplementary Figure S27. Predicted pocket geometry is similar across nucleotides.", " (A) ATP in cryo-EM structure 8E2L. (B,C) UTP and CTP in AlphaFold3 models of human Twinkle. (D) dGTP, modeled by removing the 2′-OH from the GTP pocket without moving any other atom, so it is not an independent prediction. The UTP model comes from a prediction that included fork DNA. The DNA was placed with low confidence (ipTM up to 0.22) and clashes with the protein, so it is not shown. View, colors and measurements follow Figure 7."),
 ("Fig_cap_residue_roles", "Supplementary Figure S28. The two prolines sit outside the nucleotide pocket.", " Closest side-chain heavy-atom distance from each residue to the nucleotide, to other parts of the same subunit and to the adjacent subunit, with the buried fraction of each side chain. Dots are sites, bars are medians, and gray marks contact (4.5 Å or less). The isolated 8E2L point in several rows is the subunit without a bound nucleotide at the open edge of the ring. Sites in one ring are not independent, and the five AlphaFold3 models share one seed. Residue 632 is isoleucine in 8E2L."),
 ("Supp_pocket_contacts", "Supplementary Figure S29. Contacts and ring geometry in predicted and experimental pockets.", " (A) Percentage of pockets carrying each PLIP contact in the predicted GTP-bound pockets (green circles, n = 24, four runs) and in ATP-bound 8E2L (blue diamonds, n = 5). Shaded rows are F621 and the cap residues. The predicted R601 contacts come with an overlap between R601 and the base (see Results). (B) Ring centroid separation and interplanar angle for F621 and F628. Shading marks angles below 30°. Table 4 summarizes the values.")]
at = R.b[74]      # the second paragraph of the last original legend
for f, t, x in new:
    im = copy.deepcopy(R.b[72]); [y.getparent().remove(y) for y in list(im.iter(qn("w:bookmarkStart"), qn("w:bookmarkEnd")))]
    at.addnext(im); R.image(im, SUP/f"{f}.png", maxh=175); at = R.add(73, [(t, True), (x, False)], after=im)

# 7. tables: the model comparison (S13) and the reagents (S14)
W8 = [1000, 2000, 800, 700, 1250, 1250, 1300, 1300]
def table_from(src, W, head, rows, anchor, heading, footnote, like=126):
    T = copy.deepcopy(src); [y.getparent().remove(y) for y in list(T.iter(qn("w:bookmarkStart"), qn("w:bookmarkEnd")))]
    trs = T.findall(qn("w:tr")); h0, b0 = trs[0], trs[1]; [T.remove(t) for t in trs[2:]]
    g = T.find(qn("w:tblGrid")); [g.remove(c) for c in list(g)]
    for w in W: c = OxmlElement("w:gridCol"); c.set(qn("w:w"), str(w)); g.append(c)
    def row(tr, vals, hd=False):
        cs0 = tr.findall(qn("w:tc")); [tr.remove(x) for x in cs0[1:]]; cs = [cs0[0]]
        for _ in vals[1:]: x = copy.deepcopy(cs0[0]); cs[-1].addnext(x); cs.append(x)
        for tc, v, w in zip(cs, vals, W):
            p = Paragraph(tc.findall(qn("w:p"))[0], R.d); rr = p.runs; rr[0].text = v; [x._r.getparent().remove(x._r) for x in rr[1:]]
            rr[0].font.size = docx.shared.Pt(8); rr[0].font.color.rgb = docx.shared.RGBColor(*((255, 255, 255) if hd else (0x19, 0x2D, 0x3C)))
            rr[0].bold = hd or bool(vals[0] and v == vals[0]); q_ = tc.find(qn("w:tcPr")).find(qn("w:tcW")); q_.set(qn("w:w"), str(w)); q_.set(qn("w:type"), "dxa")
    proto = copy.deepcopy(b0); row(h0, head, True); T.remove(b0)
    for v in rows: t = copy.deepcopy(proto); row(t, v); T.append(t)
    h = R.add(like, [(heading, None)], after=anchor); h.addnext(T); R.add(like, [(footnote, None)], after=T); return T
q = pd.read_csv(ROOT/"paper/data/refit_comparison.csv").query("response == 'endpoint'"); rows = []
f = lambda v, e, d: "—" if pd.isna(v) else (f"{v:.{d}f}" if pd.isna(e) or e > 3*abs(v)+1 else f"{v:.{d}f} ± {e:.{d}f}")
for k, n in (("UTP", "WT"), ("Δtail",)*2, ("PPGG",)*2, ("ΔZBD",)*2, ("Δcap",)*2, ("ΔCTT",)*2):
    z = q[q.name == k]; z = z.assign(d=z.dAICc-z.dAICc.min())
    for j, (_, r) in enumerate(z.iterrows()):
        bad = r.model != "constant" and ((k in ("ΔZBD", "Δcap", "ΔCTT")) or (r.top_se > r.top))
        P_ = ["n.c."]*3 if bad else [f(r.top, r.top_se, 1), f(r.K, r.K_se, 2), f(r.h, r.h_se, 1)]
        rows.append([n if j == 0 else "", {"constant": "constant", "hyperbola": "hyperbola through zero", "baseline+hyperbola": "hyperbola with floor", "hill": "Hill through zero", "baseline+hill": "Hill with floor"}[r.model],
                     f"{r.d:.1f}", f"{abs(r.R2):.2f}", ("n.c." if bad else f(r.base, r.base_se, 1)) if not pd.isna(r.base) else "—", *(["—"]*3 if r.model == "constant" else P_)])
T13 = table_from(R.d.tables[8]._tbl, W8, ["Construct", "Model", "ΔAICc", "R²", "Floor (%)", "Plateau (%)", "K1/2 (mM)", "Hill coefficient"], rows, R.b[129],
    "Supplementary Table S13. Models compared for the UTP response of each construct",
    "Least-squares fits to individual endpoint measurements from 62.5 µM to 8 mM UTP. ΔAICc is relative to the best model for that construct, and lower is better. Values are estimate ± fit SE. n.c. (not constrained) marks parameters that the data do not determine. For ΔZBD the Hill fit through zero ranks first only because it reproduces a step between 62.5 and 125 µM.")
rg, missing = reagents.table()
W4 = [3200, 1800, 2200, 2400]
rrows = [[r.reagent, r.cas or "—", r.supplier or "—", r.inventory_name or "—"] for r in rg.itertuples()]
table_from(R.d.tables[8]._tbl, W4, ["Reagent", "CAS number", "Supplier", "Name in the laboratory inventory"], rrows, T13.getnext(),
    "Supplementary Table S14. Chemicals used in this study",
    "Compiled from the laboratory chemical inventory exported on 25 December 2026, which identifies each substance by CAS "
    "number. The export records a supplier for only some containers and no lot numbers, so those fields are left empty rather "
    "than inferred. The inventory holds no entry for the CircleGrow broth, IPTG, lysozyme, ULP1 protease, hydroxyapatite or the "
    "ribo- and deoxyribonucleoside triphosphates: the broth is cited in the Methods, and the others need a supplier and catalog "
    "number from the purchase records.")

print("supplement:", R.blacken(), "runs set to black")
R.save(ROOT/"paper/manuscript/TWINKLE_supplement_matched.docx")
