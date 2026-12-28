#!/usr/bin/env python3
"""The manuscript's prose, in the voice of the typeset copy the user prefers (Twinkle_NAR_typeset_copy.pdf,
24 December 2026): confident verbs, the question stated before the measurement, one transition into each section.

Each entry replaces a whole paragraph of the original Word file, addressed by its index there. The numbers,
figure calls and supplementary calls are the current ones, not the typeset copy's, which predates the refits
and the figure clean-up. Citation numbers are the final ones too, so these paragraphs go in after the
renumbering pass (see build_manuscript.py), which only touches the live runs it has not yet replaced.

*text* marks italics.
"""
import re

TEXT = {}

def parts(s):
    """split on *italic* markers into the (text, bold, italic) runs retext wants"""
    out = []
    for k, piece in enumerate(re.split(r"\*(.+?)\*", s)):
        if piece: out.append((piece, None, bool(k % 2)))
    return out

def apply(R):
    for i, s in sorted(TEXT.items()):
        R.retext(i, parts(s))
    return len(TEXT)

# ---------- abstract and introduction
TEXT[5] = (
    "Twinkle is the replicative helicase of human mitochondrial DNA (mtDNA). It unwinds the DNA duplex ahead of DNA "
    "polymerase γ (Pol γ), which incorporates deoxyribonucleotides, whereas Twinkle itself hydrolyzes both "
    "ribonucleoside triphosphates (rNTPs) and deoxyribonucleoside triphosphates (dNTPs). Because hydrolysis and "
    "strand separation are not strictly coupled, we asked what determines how much nucleotide hydrolysis is "
    "converted into productive unwinding. Using a model DNA fork in vitro, we measured both activities across all "
    "four rNTPs and all four dNTPs, and we then held the nucleotide constant and mutated the C-terminus to pinpoint "
    "the elements that couple hydrolysis to unwinding. Nucleotide identity separated the two activities in opposite "
    "directions: Twinkle hydrolyzed cytidine triphosphate (CTP) without unwinding DNA, whereas deoxyguanosine "
    "triphosphate (dGTP) supported the fastest initial unwinding with hydrolysis at background, and uridine "
    "triphosphate (UTP) yielded the greatest overall extent of unwinding. Mutagenesis identified two C-terminal "
    "elements that govern this coupling: the cap, the ten ordered residues K623 to P632 that lie across the "
    "nucleotide pocket, and the distal tail, residues 633 to 684. Deleting the cap abolished detectable "
    "UTP-dependent unwinding while leaving ATP hydrolysis at or above the wild-type (WT) level, placing the defect "
    "in the conversion of hydrolysis into strand separation rather than in catalysis itself. Deleting the distal "
    "tail did the opposite, raising the fitted plateau from 44% of the fork in the WT nucleotide series to 72% in "
    "the construct series while lowering hydrolysis, and replacing the cap proline pair compromised hexamer "
    "assembly and cut the plateau to 19%. The isolated helicase domain, from a single protein preparation, unwound "
    "75% of the fork at the lowest UTP concentration tested, where WT unwound 3%, and became slower as UTP rose. "
    "AlphaFold3 modeling places F621 stacked on the nucleotide base and F628 against its edge, geometries that the "
    "ATP-bound structure 8E2L reproduces. A phosphate-release assay therefore reports neither the rate nor the "
    "extent of DNA unwinding, and both the fuel and the C-terminal architecture govern how efficiently human "
    "Twinkle converts chemical turnover into fork progression."
)
TEXT[8] = (
    "Mitochondrial DNA (mtDNA) encodes core subunits of the respiratory chain. Three proteins are essential for its "
    "replication: the replicative helicase Twinkle, DNA polymerase γ (Pol γ) and the mitochondrial single-stranded "
    "DNA-binding protein (mtSSB), which together support extended DNA synthesis in a minimal reconstituted "
    "replisome (1). Twinkle unwinds the DNA duplex 5′ to 3′ and is stimulated by mtSSB (2). Mutations in the gene "
    "encoding Twinkle (*TWNK*) cause mitochondrial disorders accompanied by mtDNA deletions or depletion (3)."
)
TEXT[9] = (
    "Twinkle belongs to helicase superfamily 4 (SF4) and is evolutionarily related to the bacteriophage T7 "
    "primase–helicase (gp4). Its C-terminal region houses the helicase motor, where the nucleotide-binding sites "
    "sit at the interfaces between neighboring subunits of a ring that can adopt several conformational states "
    "(4,5). Its N-terminal region retains the fold of a DnaG-type primase, including a zinc-binding domain (ZBD), "
    "but human Twinkle has no reported primase activity; instead, this region binds DNA and supports processive "
    "synthesis by Pol γ (6,7). We therefore refer to it as the primase-like domain throughout, without implying "
    "that it synthesizes primers."
)
TEXT[10] = (
    "Simply binding and hydrolyzing nucleotides at those subunit interfaces is not sufficient to unwind DNA. "
    "Productive unwinding requires Twinkle to load onto the substrate, coordinate the nucleotide-driven "
    "conformational changes around the ring, and keep the separated strands apart against backward slippage and "
    "reannealing. Hydrolysis and strand separation therefore report on distinct aspects of motor function that can "
    "be measured independently. Throughout this work, productive unwinding refers to separated DNA that accumulates "
    "under our assay conditions."
)
TEXT[11] = (
    "To understand what governs how efficiently Twinkle converts hydrolysis into net strand separation, we "
    "investigated two variables: nucleotide identity and C-terminal motor architecture. First, how effectively "
    "hydrolysis drives unwinding depends on the nucleotide substrate itself. While Pol γ uses only dNTPs, Twinkle "
    "hydrolyzes both rNTPs and dNTPs, and the homologous T7 primase–helicase sets a precedent both for "
    "nucleotide-dependent slippage that uncouples hydrolysis from forward movement (8) and for base and sugar "
    "discrimination within the nucleotide pocket (9). At the same time, Twinkle promotes nucleotide-independent DNA "
    "annealing, which actively competes with unwinding (2,10,11). To define the role of nucleotide chemistry, we "
    "compared all four rNTPs, adenosine triphosphate (ATP), guanosine triphosphate (GTP), cytidine triphosphate "
    "(CTP) and uridine triphosphate (UTP), with all four dNTPs, deoxyadenosine triphosphate (dATP), deoxyguanosine "
    "triphosphate (dGTP), deoxycytidine triphosphate (dCTP) and deoxythymidine triphosphate (dTTP). The nucleotides "
    "that supported the fastest initial unwinding, the greatest overall extent of unwinding, and futile hydrolysis "
    "without unwinding were all distinct."
)
TEXT[12] = (
    "The second variable is the C-terminal architecture of the protein. Earlier mutagenesis implicated R609 and the "
    "phenylalanines F621 and F628 in helicase function (12), while single-molecule studies linked the ZBD and the "
    "C-terminal region to pausing, unwinding and rewinding (13). In the human sequence, residues F621 to P632 form "
    "the motif FNKNSLTFSIPP. Because the apo cryo-EM structures 7T8B and 7T8C resolve residues K623 to P632 lying "
    "directly across the nucleotide pocket (4), we term this ten-residue stretch the cap and the remaining "
    "C-terminal segment, residues 633 to 684, the distal tail. Conventional C-terminal truncations remove both "
    "elements at once; we therefore separated their contributions with constructs lacking the cap (Δcap, Δ623–632), "
    "the distal tail (Δtail, Δ633–684) or both (ΔCTT), alongside targeted substitution of the C-terminal proline "
    "pair. The two regions acted in opposite directions."
)
TEXT[13] = (
    "We examined the two variables independently, testing the nucleotide series on wild-type (WT) Twinkle and the "
    "C-terminal construct series in the presence of UTP, and we report them as separate mechanistic axes rather "
    "than as a single unified pathway. For each construct we combined UTP-dependent unwinding, ATP hydrolysis, DNA "
    "binding and mass photometry, which together ask whether a variant assembles into a ring, engages the DNA "
    "substrate and accumulates unwound product (Figure 1), complemented by ortholog conservation and "
    "ligand-conditioned AlphaFold3 modeling of the nucleotide pocket. Finally, a seventh construct comprising the "
    "isolated helicase domain (ΔPrimase) unwound the fork most effectively at the lowest UTP concentration tested, "
    "raising the possibility that the primase-like domain restrains the motor when fuel is limiting."
)

# ---------- results: the nucleotide series
TEXT[75] = (
    "UTP yields the highest unwinding extent, whereas dGTP drives the fastest initial rate"
)
TEXT[76] = (
    "Twinkle can hydrolyze both rNTPs and dNTPs even though Pol γ incorporates only dNTPs during mtDNA synthesis, yet "
    "it was unclear whether nucleotide identity changes how effectively that hydrolysis drives strand separation. We "
    "therefore measured both the initial rate and the overall extent of unwinding on a 20-bp model DNA fork across "
    "nucleotide concentrations from 62.5 µM to 8 mM, using a complementary trap oligonucleotide to limit reannealing "
    "of the displaced strand."
)
TEXT[77] = (
    "Among the four rNTPs, ATP, GTP and UTP all supported measurable strand separation, but their effectiveness "
    "differed sharply (Figure 2A–D). UTP produced the highest fitted unwinding plateau, 43.6% of the fork, and needed "
    "little more than half the concentration ATP did for half-maximal activation (endpoint K1/2 0.84 mM versus 1.55 "
    "mM). ATP and GTP reached lower plateaus of 33.5% and 34.2%, while dATP, dGTP and dTTP reached 27.6%, 31.3% and "
    "10.8%, respectively. By contrast, neither CTP nor dCTP raised unwinding above background at any concentration "
    "tested (Table 1)."
)
TEXT[78] = (
    "The nucleotide that gave the greatest extent of strand separation was not the one that drove the fastest onset "
    "(Figure 2E–H). At 2 mM, dGTP supported the fastest initial unwinding, 1.20% of the starting fork per minute, "
    "against 0.90% for UTP, 0.33% for ATP and 0.13% for dTTP, while CTP and dCTP stayed near background "
    "(approximately 0.03% min−1). Extent and rate therefore ranked UTP and dGTP in opposite order (Figure 2K)."
)
TEXT[79] = (
    "Unwinding also showed a steep, cooperative dependence on concentration across the six active nucleotides, with "
    "Hill coefficients for the six resolved endpoint responses ranging from 2.55 to 3.47 over the 62.5 µM to 8 mM "
    "range. The responses diverged at the highest dose, however: between 4 and 8 mM the measured fraction unwound "
    "continued to edge upward for UTP, from 40.7% to 44.9%, but fell for dATP, from 31.3% to 22.9%, and for dTTP, "
    "from 12.4% to 7.6%. The Hill fits therefore summarize the overall activation, while these downturns point to an "
    "additional effect at 8 mM, where nucleotide approaches the total Mg2+ concentration of the assay."
)
TEXT[84] = (
    "Hydrolysis and DNA unwinding diverge in both directions across nucleotides"
)
TEXT[85] = (
    "Given that UTP maximized the extent of unwinding and dGTP its initial rate, we asked whether either activity "
    "simply tracked nucleotide hydrolysis. We therefore measured phosphate release by WT Twinkle across all eight "
    "nucleotides (Figure 3A–E)."
)
TEXT[86] = (
    "We first compared UTP with CTP, which gave little unwinding at any concentration, pooling the measurements at "
    "0.5, 1 and 2 mM to reduce replicate scatter near the plateau. Across these concentrations Twinkle released 0.14 "
    "µM Pi min−1 with CTP, roughly one-third of the 0.42 µM Pi min−1 with UTP and distinguishable from zero (p = "
    "0.022), yet CTP never lifted unwinding above background. At 2 mM, CTP hydrolysis reached 0.27 ± 0.05 µM Pi "
    "min−1, nearly matching UTP (0.33 ± 0.18 µM Pi min−1), but only UTP drove detectable strand separation."
)
TEXT[87] = (
    "dGTP showed the converse, rapid unwinding without detectable bulk hydrolysis. Despite supporting the highest "
    "initial unwinding rate of any nucleotide, pooled dGTP hydrolysis was 0.09 µM Pi min−1 and indistinguishable from "
    "zero (p = 0.125), as was that of dCTP (p = 0.095), which supported no detectable unwinding at all. Bulk "
    "hydrolysis therefore predicted neither the initial rate nor the final extent of strand separation (Figure 3F)."
)
TEXT[88] = (
    "The concentration scales told the same story. Only GTP yielded a constrained hydrolysis midpoint, 1.5 mM against "
    "1.34 mM for its initial unwinding rate, whereas for UTP, ATP, dATP and dGTP the SE of the hydrolysis midpoint "
    "exceeded its estimate (Table 1 and Supplementary Tables S5 and S11)."
)
TEXT[89] = (
    "Nucleotide usage indices confirm the uncoupling between turnover and unwinding"
)
TEXT[90] = (
    "The two assays report different quantities, so comparing nucleotide usage across them needs a common currency "
    "that accounts for both the maximal rate and the concentration required to reach half of it. For unwinding, we "
    "divided the fitted upper rate per Twinkle monomer by the initial-rate K1/2. The resulting unwinding index ranked "
    "dGTP highest, followed by UTP, dATP, GTP, ATP and dTTP (Supplementary Table S10), while neither cytosine "
    "nucleotide gave a resolved response."
)
TEXT[91] = (
    "We calculated the matching hydrolysis index by dividing the fitted maximal hydrolysis rate per monomer by its "
    "half-response concentration, and compared the two indices for the six nucleotides that supported measurable "
    "unwinding (Supplementary Figure S25). The indices separated the two activities again. Among the rNTPs, ATP and "
    "UTP yielded nearly identical hydrolysis point estimates (185 and 188 M−1 s−1), yet UTP produced a threefold "
    "higher unwinding index (13.9 versus 4.6 × 10−3 M−1 s−1). GTP gave a lower hydrolysis index (23 M−1 s−1) with an "
    "unwinding index close to that of ATP (5.5 × 10−3 M−1 s−1)."
)
TEXT[92] = (
    "For the purine dNTPs the two rankings inverted completely: dATP gave the higher hydrolysis estimate (350 versus "
    "224 M−1 s−1 for dGTP), whereas dGTP gave a 1.9-fold higher unwinding index (17.7 versus 9.2 × 10−3 M−1 s−1), and "
    "dTTP scored lowest in both assays (Supplementary Figure S25B). Because only GTP had a constrained hydrolysis "
    "midpoint among the six paired responses, we relied on the observed hydrolysis rates for the primary comparison "
    "(Figure 3 and Supplementary Table S11)."
)
TEXT[93] = (
    "Removing the ribose 2′-hydroxyl accelerates purine-driven unwinding"
)
TEXT[94] = (
    "Because dATP and dGTP outpaced their ribonucleotide counterparts in unwinding index, we compared each sugar pair "
    "directly at a fixed 2 mM concentration (Figure 2J). Removing the 2′-hydroxyl roughly doubled the initial "
    "unwinding rate for adenine, dATP against ATP, and tripled it for guanine, dGTP against GTP, so a ribose "
    "2′-hydroxyl is not required for rapid strand separation. By contrast, UTP drove unwinding roughly seven times "
    "faster than dTTP, a comparison that conflates the loss of the 2′-hydroxyl with the addition of the 5-methyl "
    "group of thymine."
)

# ---------- results: the construct series
TEXT[95] = (
    "The C-terminal cap and distal tail exert opposite effects on DNA unwinding"
)
TEXT[96] = (
    "Having established how the fuel shapes unwinding, we held the nucleotide constant, choosing UTP because it gave "
    "the largest extent of unwinding, and varied the protein. Conventional C-terminal truncations remove the "
    "nucleotide-proximal cap (residues 623–632) and the distal tail (residues 633–684) together, obscuring their "
    "individual functions; we therefore compared WT with Δcap, Δtail and ΔCTT (Figure 1 and Supplementary Figure S1)."
)
TEXT[97] = (
    "Removing the distal tail raised the fitted unwinding plateau to 72.3 ± 3.7% against 43.6 ± 3.7% for the WT "
    "reference from the nucleotide series, a 1.7-fold increase (Figure 4A,B and Table 2). Its response to UTP was "
    "cooperative, with a Hill coefficient of 2.6 ± 0.7, and a hyperbola described it poorly (ΔAICc 14.8; "
    "Supplementary Figure S26); the WT response gave the same coefficient, 2.6 ± 1.1, with more scatter between "
    "replicates. Two other parameters differed from WT. The half-maximal UTP concentration was 1.45 ± 0.17 mM for "
    "Δtail and 0.84 ± 0.17 mM for WT, and Δtail already unwound about 17% of the fork at 62.5–250 µM UTP, where WT "
    "unwound 3–5%. Removing the distal tail therefore raised unwinding at every UTP concentration we tested without a "
    "detectable change in cooperativity, although the series began at 62.5 µM, so we cannot say whether the low-UTP "
    "signal requires nucleotide. By contrast, deleting the cap alone or together with the tail abolished any "
    "measurable UTP-dependent unwinding. In a complementary protein titration at 4 mM UTP, WT reached a saturating "
    "initial rate of 1.30% of the fork per minute, whereas ΔCTT reached about a quarter of that rate and ΔZBD fell "
    "between them (Supplementary Figure S8 and Supplementary Table S8). That titration varied protein at a single UTP "
    "concentration, and the WT reference comes from the eight-nucleotide series, so the cross-series endpoint "
    "comparison remains descriptive pending confirmation of the recorded difference in assay concentration."
)
TEXT[98] = (
    "Substituting the two cap-edge prolines with glycine (PPGG, P631G/P632G) while leaving F621 and F628 intact cut "
    "the fitted plateau to 19.2 ± 0.9% (Figure 4C and Table 2). ΔZBD behaved differently. It rose from 11% at 62.5 µM "
    "UTP to 28% at 125 µM and did not rise further up to 8 mM, reaching about two-thirds of the WT reference plateau "
    "(Figure 4D), so nearly all of its response lies between the two lowest concentrations. A Hill equation through "
    "zero ranked first for these data and gives a plateau of 28.4 ± 1.1%, but its midpoint of 0.06 ± 0.08 mM lies "
    "below the lowest concentration tested, so the rise itself is not resolved and the midpoint should not be read as "
    "an affinity. Earlier single-molecule work also reported that C-terminal truncation alters both unwinding and ATP "
    "hydrolysis (13)."
)
TEXT[99] = (
    "Because ΔZBD remained active at low UTP, we next asked whether the isolated helicase motor (ΔPrimase) could "
    "unwind the fork on its own. At 62.5 µM UTP, the lowest concentration tested, ΔPrimase unwound 75 ± 8% of the "
    "substrate at an initial rate of 1.34 ± 0.03% of substrate per minute, where WT unwound 3% (Figure 4G, "
    "Supplementary Figure S10 and Supplementary Table S12). Raising UTP from 0.5 to 8 mM reversed this advantage, "
    "reducing the fraction unwound from 82 ± 6% to 56 ± 6% and the initial rate from 1.47 ± 0.09 to 0.82 ± 0.05% per "
    "minute (mean ± SE), and the decline persisted when we omitted the negative trace at 4 mM. Removing the "
    "primase-like domain therefore unleashes rapid unwinding at low UTP but introduces an inhibitory effect at high "
    "UTP."
)
TEXT[103] = (
    "Deleting the cap leaves hydrolysis intact while abolishing unwinding"
)
TEXT[104] = (
    "Does deleting the cap disable catalysis itself, or does it uncouple hydrolysis from strand separation? To "
    "distinguish these possibilities, we measured ATP hydrolysis for every construct in the absence and presence of "
    "fork DNA, over two independent runs with the no-enzyme controls described in Methods (Figure 5A). WT hydrolyzed "
    "291 ± 111 pmol of ATP without fork DNA and 501 ± 55 pmol with it. The constructs sorted into three catalytic "
    "behaviors: ΔCTT and ΔZBD hydrolyzed more ATP than WT even without DNA, 1029 ± 332 and 591 ± 4 pmol, and gained "
    "nothing from its addition; Δtail, PPGG and ΔPrimase gave no signal above the control without DNA and modest "
    "turnover with it, 164 ± 88, 163 ± 53 and 134 ± 190 pmol; and Δcap mirrored WT, hydrolyzing 458 ± 163 pmol "
    "without DNA and 638 ± 142 pmol with fork DNA."
)
TEXT[105] = (
    "Setting these values beside the UTP titrations separates the two activities within one construct series. Δcap "
    "and ΔCTT gave no resolvable unwinding plateau (Table 2), yet in the presence of DNA they hydrolyzed 127% and "
    "209% of the WT amount. Deleting the cap therefore leaves both catalysis and its stimulation by DNA intact while "
    "severing their conversion into strand separation. Δtail inverted this pattern: it unwound a larger fraction of "
    "the fork than WT, 72.3 ± 3.7% against 43.6 ± 3.7%, while consuming a third of the WT ATP (Figure 5B), with "
    "fitted midpoints of 1.45 mM and 0.84 mM from the same model. A higher endpoint on lower turnover points to a "
    "change in productive unwinding, although hydrolysis was measured with ATP and unwinding with UTP, and the WT "
    "comparison uses a separate titration."
)
TEXT[106] = (
    "The cap and the distal tail therefore act at different steps: the cap is required for hydrolysis to drive strand "
    "separation, whereas the distal tail is dispensable for unwinding and instead adds unproductive turnover. "
    "Assembly does not account for the difference. The apo six-subunit fraction of Δtail, 37.4 ± 0.7%, was "
    "indistinguishable from the 34.0 ± 4.8% of WT (Supplementary Table S7), so Δtail reaches a higher plateau on less "
    "hydrolysis from a similar population of apo rings; this comparison holds for the apo protein only, because fork "
    "DNA moved the two distributions in opposite directions (see below). Two features of the assay bound these "
    "statements. Mean signed control-subtracted values for Δtail, PPGG and ΔPrimase without DNA were negative, "
    "between −95 and −109 pmol, and are reported as no detectable hydrolysis; the same scatter places the three "
    "lowest positive values, all near 160 pmol, within about one control width of the baseline, so their ordering is "
    "not established."
)
TEXT[109] = (
    "Read together, hydrolysis, assembly and DNA binding sort the constructs into three classes. First, Δtail "
    "hydrolyzes least yet converts most: no detectable turnover without DNA, a third of the WT amount with it, and "
    "the highest unwinding plateau, from an apo six-subunit fraction indistinguishable from WT. Second, Δcap retains "
    "both catalysis and its stimulation by DNA, 458 ± 163 pmol without DNA and 638 ± 142 pmol with it, an increase of "
    "180 pmol against 210 pmol for WT, yet separates no detectable strands. Third, ΔCTT and ΔZBD hydrolyze more than "
    "WT without DNA, gain nothing from fork DNA, and are the two constructs whose mass distributions are dominated by "
    "species larger than a hexamer. PPGG falls between these extremes, with no detectable hydrolysis without DNA, low "
    "DNA-stimulated turnover (163 ± 53 pmol), a reduced apo six-subunit fraction (21.4 ± 0.3%) and a halved plateau "
    "(19.2 ± 0.9%). Hydrolysis was measured with ATP and unwinding with UTP, so the grouping compares two nucleotides "
    "and not two readouts of one."
)

# ---------- results: binding, assembly, pocket geometry and conservation
TEXT[110] = (
    "Deleting the C-terminal region or the ZBD impairs DNA fork binding"
)
TEXT[111] = (
    "Because impaired unwinding can also stem from a failure to engage the substrate, we next measured equilibrium "
    "binding to fork DNA, ssDNA and blunt dsDNA by double-filter binding (Figure 6D–F)."
)
TEXT[112] = (
    "WT Twinkle bound all three substrates, reaching a fork-binding amplitude of 0.89 ± 0.03 with a Kd,app of 39 ± 3 "
    "nM and comparable apparent affinities on ssDNA (29 ± 7 nM) and blunt dsDNA (30 ± 3 nM)."
)
TEXT[113] = (
    "Deleting either the full C-terminal region or the ZBD compromised substrate engagement. Both ΔCTT and ΔZBD gave "
    "lower fork-binding amplitudes than WT in both titration series, and their defects diverged on the simpler "
    "substrates: ΔCTT still bound blunt dsDNA at roughly half the WT amplitude (0.41 ± 0.12, Kd,app 45 ± 24 nM) but "
    "showed no measurable ssDNA binding, whereas ΔZBD showed no detectable binding to blunt dsDNA and Δcap none to "
    "either ssDNA or blunt dsDNA. DNA binding by Δtail was not measured in this series."
)
TEXT[114] = (
    "C-terminal and ZBD mutations reshape the oligomeric distribution of Twinkle"
)
TEXT[115] = (
    "Because loss of unwinding could equally follow from a failure to form rings, we profiled the apo oligomeric "
    "distributions of WT and every variant by mass photometry (Figure 6A–C)."
)
TEXT[116] = (
    "At 100 nM hexamer equivalents, WT and Δtail assembled similarly, with roughly one-third of particles in the "
    "six-subunit window (34% and 37%, respectively) and a clear hexamer peak in each (Figure 6A,B and Supplementary "
    "Table S7). Mutating the cap prolines reduced this population to 21%, though a distinct six-subunit peak "
    "persisted."
)
TEXT[117] = (
    "In sharp contrast, ΔZBD and ΔCTT shifted toward larger assemblies. At 100 nM, the larger of two major size "
    "classes accounted for 47.1 ± 2.7% of ΔZBD particles and 45.3 ± 3.0% of ΔCTT particles (Figure 6C), with the "
    "ratio of the larger to the smaller peak position spanning 1.93 to 2.07 across the original recordings "
    "(Supplementary Table S7). For ΔZBD these peaks corresponded to 6.4–7.0 and 12.8–13.9 apparent subunits, in "
    "keeping with the known propensity of human Twinkle to form heptamers and stacked heptamers (4,16), although "
    "calibration uncertainty can shift both peaks. Δcap also assembled into rings: its 50 nM recording gave a "
    "six-subunit fraction of 50.4% with a prominent peak near 427.5 kDa, while K623A populated 23.0% of the same "
    "window. The two available apo ΔPrimase recordings at 50 nM hexamer equivalents gave a mean six-subunit fraction "
    "of 0.26 ± 0.26% and a mean-profile peak near 2.3 apparent subunits, with no distinct six-subunit peak, so the "
    "isolated motor does not stably pre-assemble into hexamers without ligands. The distributions and replicate "
    "overlays are shown in Figure 6 and the supplementary mass photometry section."
)
TEXT[118] = (
    "Fork DNA shifts the hexamer fractions of WT and Δtail in opposite directions"
)
TEXT[119] = (
    "Because apo assembly alone did not explain why Δtail unwinds more fork DNA than WT, we next tested how UTP and "
    "fork DNA reshape these distributions at 50 nM hexamer equivalents (Supplementary Figures S12, S17 and S21). For "
    "WT, either ligand strongly stabilized ring-sized assemblies, lifting the six-subunit fraction from 31% in the "
    "apo controls to 87% with UTP and 77% with fork DNA. Fork DNA had the opposite effect on Δtail, collapsing its "
    "six-subunit fraction from 49% to 8%, while ΔZBD and ΔCTT kept their larger populations under every condition. "
    "The apo percentages differ slightly from those in Supplementary Table S7, 29% for WT and 45% for Δtail, because "
    "the ligand comparison uses a common calibration and common window boundaries."
)
TEXT[120] = (
    "Given these opposite effects, we asked whether fork DNA also shifted ΔPrimase, which showed almost no apo signal "
    "near six subunits. Fork DNA alone moved its dominant peak from approximately 80 to 190 kDa (Supplementary "
    "Figures S17F and S19G). Although 190 kDa is close to the mass of six ΔPrimase subunits (189.6 kDa), bound DNA "
    "also contributes to the optical mass, so this shift alone cannot assign a hexamer. In the same series, apo WT "
    "and PPGG at 150 nM monomer both showed a dominant peak near 450 kDa (Supplementary Figures S12A,B and S19A,B)."
)
TEXT[121] = (
    "F621 and F628 contact the nucleotide base in distinct geometries"
)
TEXT[122] = (
    "Because Δcap still forms rings and hydrolyzes ATP yet cannot unwind DNA, we sought the atomic contacts within "
    "the cap that couple nucleotide binding to motor output. We therefore compared the nucleotide pockets of DNA-free "
    "AlphaFold3 models of the human hexamer with those of the ATP-bound experimental structure."
)
TEXT[123] = (
    "The predictions place the human cap across the nucleotide pocket between neighboring subunits (Figure 7A–C). We "
    "detected contacts with PLIP in 24 predicted pockets, four prediction runs by the six subunit interfaces of each "
    "hexamer, and in the five ATP-bound pockets of the *Lates calcarifer* structure 8E2L, whose numbering maps onto "
    "the human sequence with a constant offset of 120 residues. Because the 24 predicted pockets come from repeated "
    "runs of one model rather than independent observations, we treat their agreement with 8E2L, and not their "
    "internal consistency, as the test."
)
TEXT[124] = (
    "The two phenylalanines engage the base in fundamentally different ways. F621 stacks on the purine in all 24 "
    "predicted pockets, in a parallel-displaced geometry (Figure 7B and Supplementary Figure S29). F628 approaches "
    "the base edge-on instead: its closest heavy atoms sit 3.48 ± 0.19 Å away, yet its ring centroid is laterally "
    "displaced and steeply inclined (Table 4), and no pocket yields a stacking call. Ring orientation, not heavy-atom "
    "distance, distinguishes the two contacts."
)
TEXT[125] = (
    "The ATP-bound structure reproduces both orientations. The five pockets of 8E2L match the predicted centroid "
    "separation and lateral offset of F628 to within 0.2 Å (Table 4). The cap is ordered without nucleotide as well: "
    "the apo human structures 7T8B and 7T8C resolve the chain to residues 631 and 630, covering most of K623 to P632 "
    "(4)."
)
TEXT[129] = (
    "Phosphate and intersubunit contacts were equally consistent between models and experiment. The Walker A residues "
    "G418, G420, K421, T422 and T423 hydrogen bond to the phosphates in every pocket of both sets, and K421, H558, "
    "trans-K607 and trans-R609 form salt bridges in every pocket of both. R601 contacts the base in both, as a "
    "hydrogen bond and, in the predictions, as a cation–π interaction in all 24 pockets; in the GTP models, however, "
    "the R601 guanidinium lies 2.2–2.6 Å from the base, closer than non-bonded heavy atoms can approach, against "
    "3.1–3.3 Å in 8E2L, so we do not interpret the predicted R601 contacts. trans-D611 hydrogen bonds in half of the "
    "predicted pockets and in four of the five experimental ones. K623 reaches the nucleotide itself in only 5 of 24 "
    "predicted pockets and in none of the experimental ones, so that approach is occasional, but it holds a separate "
    "and persistent contact with trans-D613 on the neighboring subunit, at a minimum side-chain separation of 2.63 ± "
    "0.02 Å, which places the cap between nucleotide occupancy and subunit-to-subunit communication. The same pair "
    "lies 5.0–6.9 Å apart in 8E2L, where K623 instead approaches trans-D611 or trans-G612 (3.0–3.8 Å; Figure 7B,C)."
)
TEXT[130] = (
    "Modeling five alanine variants highlighted the same interface. The substitutions lowered prediction confidence "
    "specifically at the nucleotide interface while leaving global and chain-to-chain scores largely unchanged, and "
    "the F621A/F628A double and F617A/F621A/F628A triple substitutions caused sharper local drops than the single "
    "ones (Supplementary Figure S22). Because shorter alanine side chains complicate the comparison of minimum ligand "
    "distances at substituted sites, these outputs identify model-sensitive regions rather than measured effects."
)
TEXT[131] = (
    "Residues closest to the nucleotide are the most conserved across Twinkle orthologs"
)
TEXT[132] = (
    "If the cap senses nucleotide identity and relays it across the subunit interface, the residues facing the "
    "nucleotide should be under the strongest evolutionary constraint. We tested this prediction with a broad SF4 "
    "profile-HMM alignment and an independent alignment of Twinkle orthologs spanning the F621–P632 segment."
)
TEXT[133] = (
    "Across the 21,029 SF4 helicase regions covering both mapped positions, aromaticity was deeply conserved: an "
    "aromatic residue occupied F621 in 92.0% of sequences, F628 in 95.5% and both at once in 89.6%, and all but one "
    "sequence preserved the seven-residue spacing between them (Supplementary Figure S23)."
)
TEXT[134] = (
    "Within human F621 to P632, four positions, F621, K623, L626 and F628, approached the modeled nucleotide within 4 "
    "Å in at least one ligand condition and never exceeded 5.3 Å, whereas the remaining eight stayed at least 8.8 Å "
    "away (Supplementary Figure S24). Those four nucleotide-facing residues were also the most conserved across the "
    "111 orthologs covering the window, matching the human residue in 95.5%, 92.8%, 91.9% and 86.5% of sequences "
    "against a best value of 83.8% among the other eight, so identity ranked inversely with distance across all "
    "twelve positions (Spearman ρ = −0.81). ConSurf grades, computed from a separate sequence set, reproduced the "
    "gradient exactly, giving the four nucleotide-facing positions a mean grade of 8.5 against 5.6 for the other "
    "eight (ρ = −0.82; Supplementary Figure S24)."
)

# ---------- discussion: coupling, the cap, the primase-like domain and assembly
TEXT[138] = (
    "A central question in helicase enzymology is how faithfully bulk nucleotide hydrolysis predicts DNA unwinding. "
    "For human Twinkle, our eight-nucleotide comparison shows that it predicts neither the rate nor the extent: CTP "
    "supported measurable phosphate release without measurable strand separation, dGTP drove the fastest initial "
    "unwinding while hydrolysis stayed indistinguishable from background, and UTP yielded the greatest accumulation "
    "of unwound DNA. Because the two activities were measured in separate reactions, containing 600 and 300 nM "
    "Twinkle monomer, we compare the rank order of the nucleotides rather than a ratio of the two rates."
)
TEXT[139] = (
    "Mutating the protein at a fixed nucleotide reproduced the same uncoupling. Δcap and ΔCTT hydrolyzed ATP at or "
    "above the WT level while separating no detectable strands, whereas Δtail unwound more fork DNA than WT on a "
    "third of the ATP turnover. These opposing phenotypes place the cap downstream of catalysis, in the conversion of "
    "chemical energy into strand separation rather than in the chemical step itself, although hydrolysis was measured "
    "with ATP and unwinding with UTP."
)
TEXT[140] = (
    "The sensitivity of the hydrolysis assay explains the dGTP result. A reaction containing 50 nM of a 20-bp fork "
    "holds 1 µM base pairs; if Twinkle hydrolyzed one nucleotide per base pair, unwinding 31% of the substrate once "
    "would generate only 0.31 µM Pi, a mean rate of 0.007 µM Pi min−1 even if all of it accumulated within 45 min. "
    "The lowest nonzero standard, 6.25 µM Pi, corresponds to 0.14 µM Pi min−1 over the same interval, about twenty "
    "times that estimate. Productive unwinding can therefore proceed with little measurable hydrolysis."
)
TEXT[141] = (
    "The converse case is equally instructive. The mean UTP hydrolysis rate of 0.42 µM Pi min−1 at 0.5–2 mM generates "
    "approximately 19 µM Pi over 45 min, far more than a single pass through the available duplex would require under "
    "the same assumption. Repeated engagement of DNA, futile cycling or idling could all contribute to that excess."
)
TEXT[142] = (
    "This excess bears on how the construct series should be read. The same reaction holds about 1 µM base pairs "
    "while WT released approximately 19 µM Pi over 45 min, so most bulk hydrolysis by WT is not converted into net "
    "strand separation. Lower bulk hydrolysis, as in Δtail, therefore does not mean the motor lacks the energy to "
    "unwind, and higher bulk hydrolysis, as in ΔCTT or ΔZBD, does not signify a stronger motor. In a coupled "
    "helicase, mechanical load and the gating of the ring normally restrain turnover; a variant that hydrolyzes more "
    "than WT has more likely lost that restraint than gained catalytic power."
)
TEXT[143] = (
    "The maximal rate and the midpoint together show how nucleotide preference arises (Supplementary Figure S25). UTP "
    "outperformed ATP threefold in unwinding index through both a 2.7-fold higher upper rate and a slightly lower "
    "midpoint (1.31 versus 1.45 mM). Between dGTP and dATP, however, dGTP had the higher midpoint (1.14 versus 0.96 "
    "mM) and still achieved the higher index, strictly through its superior maximal rate; the hydrolysis fits cannot "
    "resolve a corresponding difference in catalytic efficiency. Normalizing by total monomer accounts for the enzyme "
    "added, but the fraction of active hexamers may still vary among nucleotides."
)
TEXT[144] = (
    "Which steps could account for these differences? Nucleotide identity could govern fork loading, forward "
    "stepping, pausing, backward slippage or competing reannealing. The homologous T7 primase–helicase shows both "
    "nucleotide-dependent slippage and specific base and sugar recognition in its pocket (8,9), and Twinkle itself "
    "anneals DNA and exchanges strands in substrates containing ribonucleic acid (11,17). Our trap oligonucleotide "
    "curbs spontaneous reannealing, but it does not distinguish forward stepping from unproductive engagement. "
    "Measuring initial hydrolysis and strand separation simultaneously under matched conditions, alongside the free "
    "energy available from hydrolysis and a measure of mechanical work, would be needed to fix the nucleotide cost "
    "per base pair."
)
TEXT[145] = (
    "One further factor operates at the highest concentrations. Initial rates with dATP, dTTP and GTP declined "
    "between 4 and 8 mM nucleotide while total MgCl2 was held at 10 mM, so depletion of free Mg2+ may contribute to "
    "the high-dose downturns. Assays at matched free Mg2+ concentrations would separate chelation from direct "
    "substrate inhibition."
)
TEXT[146] = (
    "At 2 mM, the two- to threefold faster initial rates with dATP and dGTP than with ATP and GTP confirm that "
    "Twinkle does not require a ribose 2′-hydroxyl for rapid unwinding, with the largest gain for guanine. Because "
    "UTP against dTTP alters both the sugar and the 5-methyl group of thymine, comparing UTP with deoxyuridine "
    "triphosphate, and ribothymidine triphosphate with dTTP, would separate those contributions. The distinct "
    "geometries of F621 and F628 offer direct mutational tests of base recognition: F621Y and F621L would perturb the "
    "stacking surface, whereas F628Y and F628L would alter the edge-on contact."
)
TEXT[148] = (
    "Holding UTP constant while mutating the C-terminus exposed a sharp division between two adjacent segments: "
    "removing the distal tail raised UTP-dependent unwinding, whereas deleting the ten-residue cap abolished it "
    "(Figure 4)."
)
TEXT[149] = (
    "Which residues account for that loss? Δcap and ΔCTT both remove F628 alongside neighboring residues, yet PPGG "
    "retains F621 and F628 and still drops the plateau to 19%, while Δtail removes K633, N634 and the rest of the "
    "distal tail without impairing unwinding. These comparisons place the requirement for unwinding in the cap itself "
    "and implicate its terminal proline pair. Matsushima and colleagues showed that mutating aromatic residues in "
    "this region impairs hydrolysis and causes mtDNA depletion (12); our deletions and proline substitutions target "
    "distinct elements within the same module."
)
TEXT[150] = (
    "The relative conservation of F621 and F628 depended on the sequence set. F628 was more frequently aromatic "
    "across SF4, yet slightly less often identical to the human phenylalanine among Twinkle orthologs. Four "
    "positions, F621, K623, L626 and F628, stand out as the most conserved of the twelve by both ortholog identity "
    "and ConSurf grade. Because K623 simultaneously bridges the subunit interface to trans-D613 in the models, the "
    "cap is well placed to relay nucleotide occupancy into intersubunit coordination, echoing mechanisms described "
    "for other ring helicases (18–20)."
)
TEXT[152] = (
    "Whereas deleting the cap abolished the response to UTP, removing the N-terminal primase-like domain left a motor "
    "that unwound most of the fork at the lowest UTP concentration tested (Figure 4G). The advantage was strongly "
    "concentration-dependent: at 0.5 mM UTP, ΔPrimase unwound roughly nine times faster than WT (1.47 ± 0.09 versus "
    "0.16 ± 0.05% of the substrate per minute), yet by 8 mM their rates converged (0.82 ± 0.05 versus 0.92 ± 0.06% "
    "per minute), because rising UTP accelerated WT while slowing ΔPrimase (Supplementary Figure S10 and "
    "Supplementary Table S12)."
)
TEXT[153] = (
    "The primase-like domain may act as a brake when nucleotide is limiting. Single-molecule measurements show that "
    "contacts between the ZBD and DNA induce pausing and slow unwinding by Twinkle, an inhibition that mtSSB can "
    "relieve (13). At low UTP, longer waits for nucleotide binding may give the ZBD extra time to grip the DNA, and "
    "breaking that contact would then delay the next translocation step. Removing the primase-like domain would "
    "therefore shorten pauses and raise the fraction of time spent actively unwinding, even if the stepping speed "
    "between pauses were unchanged. The model predicts a larger effect of the deletion on pause duration than on the "
    "speed of uninterrupted unwinding."
)
TEXT[154] = (
    "Could this restraint also shape nucleotide selectivity? With WT Twinkle, dGTP supported the fastest initial "
    "unwinding whereas UTP gave the greatest extent of strand separation (Figure 2). If the time spent paused depends "
    "on which nucleotide occupies the pocket, the primase-like domain could suppress some fuels more strongly than "
    "others. Testing WT and ΔPrimase across the full eight-nucleotide panel would resolve this directly: a uniform "
    "fold increase across all fuels would indicate a general brake, whereas a shift in the relative rates with UTP, "
    "ATP and dGTP would implicate the primase-like domain in nucleotide discrimination. We tested ΔPrimase only with "
    "UTP."
)
TEXT[155] = (
    "Alternatively, deleting the primase-like domain could simply increase the fraction of molecules that "
    "productively engage a short fork, through more active complexes, fewer pauses per complex or faster stepping, "
    "and these possibilities differ in their consequences for sustained synthesis. High activity on a 20-bp fork does "
    "not guarantee effective genome replication: Johnson and colleagues showed that a C-terminal Twinkle construct "
    "retaining the linker supported strand displacement by Pol γ on short forks but failed to sustain multikilobase "
    "synthesis (7). The contacts that slow the motor over short distances may be the very contacts that prevent "
    "dissociation over long templates."
)
TEXT[156] = (
    "The mass distributions bear on how many motors engage the fork. Apo ΔPrimase rarely populated the six-subunit "
    "window, yet fork DNA shifted its dominant peak from approximately 80 to 190 kDa (Figure 6 and Supplementary "
    "Figure S19G). That mass is close to six ΔPrimase subunits, but bound DNA also contributes to the signal, so the "
    "shift leaves open whether the fork templates assembly of the motor or captures a minor species already present "
    "in solution (6,7,16)."
)
TEXT[157] = (
    "Effects of the deletions and proline substitutions on assembly"
)
TEXT[158] = (
    "Mass photometry shows that C-terminal and N-terminal changes alter oligomerization even without DNA. "
    "Substituting the cap prolines lowered the hexamer population across the concentration series, whereas deleting "
    "either the ZBD or the entire C-terminal region shifted roughly half of all particles into a higher-mass class at "
    "about twice the mass of the smaller peak. Stacked rings could produce that twofold relationship, but mass "
    "photometry alone cannot distinguish stacked hexamers from other ring stoichiometries or from less ordered "
    "associations, so we classify these states by size class. The modeled ring geometry is consistent with the "
    "conservative reading: a closed ring of 11 or 13 subunits would require the rotation between adjacent subunits to "
    "fall from 58–60° to 32° or 27° (Figure 8B)."
)
TEXT[159] = (
    "These distributions are equilibrium snapshots and do not reveal the order in which subunits add. Time-resolved "
    "concentration jumps, dilution, reassembly and subunit-exchange assays, paired with thermal or denaturant "
    "stability measurements, would be needed to separate assembly pathways from reversibility and conformational "
    "stability."
)

# ---------- discussion: loading and activation, nucleotide choice, limitations
TEXT[161] = (
    "What ultimately determines whether a Twinkle ring establishes an active replication fork? We propose a two-step "
    "model that separates fork loading from motor activation (Figure 10). Twinkle must first encircle the strand on "
    "which it will translocate, and the loaded ring must then begin separating the duplex before it dissociates. "
    "Shifting either the fraction of templates that acquire a ring or the probability that a loaded ring begins "
    "unwinding will alter the amount of product that accumulates."
)
TEXT[162] = (
    "The two steps need not share a nucleotide dependence. Jemt and colleagues showed that Twinkle can encircle "
    "circular ssDNA without added nucleotide, and then support primer extension by Pol γ into a duplex once "
    "nucleotide is supplied (10). In our measurements, fork DNA alone (77%) and UTP alone (87%) each enriched WT "
    "particles in the six-subunit window relative to the apo controls (31%; Supplementary Figure S21). Because UTP "
    "alone drives ring-sized assembly without DNA, the abundance of ring-sized particles cannot serve as a proxy for "
    "loading, and mass alone does not show that a strand passes through the central channel."
)
TEXT[163] = (
    "The hydrolysis and mass photometry datasets link oligomeric state to DNA gating. ΔCTT and ΔZBD are the only two "
    "constructs dominated by species above the hexamer, 11.2 to 11.6 apparent subunits for ΔCTT and 12.8 to 13.9 for "
    "ΔZBD, accounting for 45 to 57% and 39 to 60% of fitted particles across 25 to 200 nM hexamer equivalents "
    "(Supplementary Table S7), and they are also the only two that hydrolyze more ATP than WT without DNA, 1029 ± 332 "
    "and 591 ± 4 pmol, while gaining nothing from fork DNA. One interpretation is that the single hexamer is what "
    "makes hydrolysis conditional on DNA, whereas paired or higher-order rings turn over constitutively. Because the "
    "subunit assignments are provisional and we did not assay a separated higher-order fraction, this link remains a "
    "hypothesis rather than a demonstration."
)
TEXT[164] = (
    "PPGG appears to impair loading as well as assembly. Its largest apparent association penalty fell at the "
    "monomer–dimer step, yet it retained a six-subunit population about two-thirds that of WT; meanwhile its fork "
    "binding failed to saturate and its fitted UTP plateau fell from 44% for the WT reference to 19% (Figures 4 and "
    "6). The two prolines may therefore help a ring capture or retain the fork as well as contribute to its assembly."
)
TEXT[165] = (
    "How could two prolines affect both? P631 and P632 probably rigidify the unbound cap, and in the structures P631 "
    "also packs against the strand that carries F621 (Figure 7F,G). Replacing them with glycine broadens the "
    "conformational ensemble, making the geometry required for assembly and for fork capture costlier to reach. "
    "Altered intersubunit contacts or hydration could act in the same direction, and measurements at a single "
    "temperature cannot separate the two."
)
TEXT[166] = (
    "The residues immediately beyond the cap play a different part. Fork DNA alone reduced the Δtail six-subunit "
    "fraction from 49% to 8%, recovering to approximately 43% when UTP was also present in a single recording, yet "
    "Δtail reached a fitted plateau of 72% against 44% for WT. We therefore propose that the distal tail acts as a "
    "brake that delays the transition from a DNA-bound ring to a motor separating its first base pairs; removing it "
    "raises the probability that an encounter with the fork proceeds to strand separation. The titration fits this "
    "view, since Δtail unwound more at every concentration, including the lowest, without a detectable change in "
    "cooperativity. We did not measure fork binding by Δtail, so altered loading cannot yet be ruled out."
)
TEXT[167] = (
    "ΔZBD and ΔCTT bound the fork poorly in both series and accumulated particles of approximately 12 to 14 subunits, "
    "which would deplete the pool of single rings available for loading unless those larger particles dissociate "
    "before engaging DNA. The two deletions also remove surface from opposite faces of the ring (Figure 8C), so the "
    "pairings they favor need not be equivalent."
)
TEXT[168] = (
    "The response of ΔPrimase raises a further possibility. If the primase-like domain prolongs the lag between "
    "loading and the first unwinding step, deleting it would allow a larger share of loaded rings to fire at low UTP, "
    "which would account for a high ensemble rate even if individual motors stepped at normal speed. If the length of "
    "that lag depends on the bound nucleotide, the primase-like domain could also influence nucleotide selectivity at "
    "the onset of unwinding."
)
TEXT[170] = (
    "Our mutagenesis defines three mechanistic phenotypes. First, removing the distal tail preserves apo assembly and "
    "DNA gating while curbing futile turnover, funneling more hydrolysis into productive unwinding. Second, removing "
    "the cap preserves both hydrolysis and DNA sensing while eliminating unwinding, placing the cap squarely between "
    "the nucleotide pocket and the subunit interface rather than in catalysis or in DNA sensing. Third, removing the "
    "entire C-terminal region or the ZBD shifts the oligomeric state to higher-order species and abolishes DNA gating "
    "altogether. PPGG bridges the first and third, with no detectable apo turnover, a reduced hexamer fraction and "
    "weak unwinding. This grouping sets ATP hydrolysis against UTP unwinding, so matched single-nucleotide "
    "measurements are needed before it is stated as a mechanism."
)
TEXT[171] = (
    "In a replicating replisome, a loading or activation defect would strike the moment Pol γ encounters duplex DNA. "
    "On a primed template, Pol γ synthesizes across exposed ssDNA but stalls at the duplex junction unless Twinkle "
    "has already loaded and initiated unwinding (10). The model therefore makes three testable predictions on a "
    "primed circular template: PPGG should reduce the fraction of templates that acquire a ring, Δtail should shorten "
    "the lag between loading and the first strand separation, and ΔPrimase should shorten that lag most at low UTP. "
    "Measuring the time to first unwinding independently of fork speed would test all three."
)
TEXT[172] = (
    "In living cells, such delays could surface at two mtDNA transitions. Twinkle is required both to synthesize "
    "nascent D-loop strands and to extend full-length mtDNA (21), and it associates reversibly with the core "
    "termination-associated sequence (coreTAS) at the end of the D-loop (22). A defect at the first fork would "
    "deplete both early and full-length products, whereas a defect at coreTAS would let nascent D-loop strands "
    "accumulate while fewer molecules advance past it. Twinkle also clears linear mtDNA, and TWNK knockdown prolongs "
    "the persistence of linear fragments after restriction-induced breaks (23); a variant that slows synthesis and "
    "clearance together would reduce the number of intact genomes while leaving a short-amplicon signal deceptively "
    "unchanged, because the fragments still carry that sequence. Because disease-associated TWNK variants cause "
    "replication pausing and mtDNA depletion (24), determining which cellular step our constructs affect is the next "
    "question."
)
TEXT[173] = (
    "Fork progression in vivo is also shaped by replisome partners and by the nucleotide pool. Pol γ advances behind "
    "Twinkle while mtSSB suppresses dissociation and reannealing (1,25); if mtSSB relieves ZBD-mediated inhibition "
    "(13), the low-UTP gap between WT and ΔPrimase should narrow, even as the primase-like domain becomes more "
    "necessary to retain DNA over kilobase distances (7). Because Twinkle and Pol γ draw on overlapping pools, a "
    "change in dGTP affects both enzymes, whereas UTP drives Twinkle without serving as a Pol γ substrate, which "
    "offers a clean handle for tuning helicase activity alone in a reconstituted replisome (1,26). Bulk pool "
    "measurements overstate free availability, because much mitochondrial dGTP is sequestered by the NDUFA10 subunit "
    "of respiratory complex I (27), and free Mg2+, competition among nucleotides and product concentrations "
    "ultimately dictate motor occupancy (28–30), a vulnerability illustrated by the severe mtDNA depletion of RRM2B "
    "deficiency (31,32)."
)
TEXT[176] = (
    "Twinkle hydrolyzed all eight nucleotides to some degree, yet converted only a subset into productive strand "
    "separation. Most replicative helicases are framed around ATP, but the homologous T7 primase–helicase prefers "
    "dTTP over ATP, a nucleotide roughly 40-fold less abundant in cells, using pocket-lining residues to enforce that "
    "selectivity (9), and ATP has since been shown to be dispensable for bacterial DNA replication and for eukaryotic "
    "helicase activity (26). An enzyme that is chemically permissive yet mechanically selective is therefore not "
    "anomalous, which raises the question of what physiological advantage such selectivity might confer."
)
TEXT[177] = (
    "One possibility is pool partitioning, decoupling the helicase from the fuel supply of the polymerase. "
    "Mitochondria lack a de novo deoxyribonucleotide pathway and rely on small, asymmetric salvage pools whose "
    "depletion alone causes mtDNA loss (29,31,32). A helicase able to run on an rNTP such as UTP, which Pol γ cannot "
    "incorporate, would separate the energetic cost of unwinding from the pool of building blocks required for "
    "synthesis, echoing the T7 primase–helicase, whose primase consumes ATP and CTP while its helicase uses neither "
    "(9)."
)
TEXT[178] = (
    "Physiological abundance sharply qualifies this hypothesis. In matched measurements from rat heart and skeletal "
    "muscle, mitochondrial UTP sits near the detection limit whereas ATP and GTP are present at millimolar "
    "concentrations (29). UTP is therefore unlikely to be an abundant fuel in those tissues, and we use it here "
    "primarily as a biochemical tool to drive Twinkle independently of Pol γ."
)
TEXT[179] = (
    "The concentrations required for half-maximal unwinding point the same way. Every resolved nucleotide in Table 1 "
    "reaches its half-maximal response between 0.64 and 1.55 mM, above the reported matrix concentration of most "
    "nucleotides (29). Twinkle would thus operate well below saturation, in a regime where the unwinding rate "
    "responds directly to local fuel supply rather than being buffered against it. Whether that sensitivity is used "
    "at a fork is the question raised above."
)
TEXT[180] = (
    "Similarly, the fastest fuel in vitro is not necessarily the most available in vivo. Although dGTP drove the "
    "fastest initial unwinding in our assays, most mitochondrial dGTP is tightly bound to complex I through NDUFA10 "
    "and unavailable as free nucleotide (27), which opens the widest gap between total and bioavailable pools for our "
    "top-ranked kinetic fuel."
)
TEXT[181] = (
    "Because organelle-wide pool measurements average across a network that fission and fusion continually remodel, "
    "while a fork is a local environment, we cannot yet say which nucleotide occupies Twinkle at a replicating fork; "
    "local free Mg2+, competitor nucleotides and hydrolysis products all shape the driving force (28–30). What our "
    "experiments establish is an intrinsic property of the enzyme: the efficiency with which Twinkle converts "
    "hydrolysis into strand separation depends strongly on nucleotide identity. Testing whether that property "
    "regulates replication in a reconstituted replisome, by titrating UTP against fixed deoxyribonucleotide pools "
    "(1,26), would bridge this biochemical property to fork biology."
)
TEXT[183] = (
    "The distinction between rapid unwinding and sustained replication matters most for ΔPrimase. We measured strand "
    "separation on a short fork without Pol γ or mtSSB, assayed WT and ΔPrimase in separate titrations, and drew the "
    "replicate wells from one protein preparation per construct. We recorded no zero-UTP control for ΔPrimase, and "
    "its response was already high at 62.5 µM UTP, so the data do not resolve the concentration required for "
    "half-maximal activation and cannot establish that deleting the primase-like domain raises nucleotide affinity or "
    "that the domain itself binds UTP. The fork substrate already carried exposed single strands, neither filter "
    "binding nor mass photometry establishes that Twinkle encircled a particular strand, and we measured neither the "
    "time between loading and the onset of unwinding nor initiation at a mitochondrial origin."
)
TEXT[184] = (
    "Even a well-resolved concentration dependence would leave several steps of the catalytic cycle unresolved. Singh "
    "and colleagues showed how the distribution of times between successive turnovers of a single enzyme can "
    "constrain both the binding rate and the time spent in the bound state (33); variation among replicate wells does "
    "not provide those turnover times. Construct hydrolysis was measured with ATP over two runs per construct whereas "
    "construct unwinding was measured with UTP, so cross-activity comparisons span two nucleotides, and among the "
    "lowest-activity constructs the two runs differed by up to twofold, leaving their internal ranking unresolved. We "
    "also measured unwinding and hydrolysis in separate reactions containing 600 and 300 nM Twinkle monomer, so the "
    "45-min average hydrolysis rate cannot establish the number of nucleotides hydrolyzed per base pair unwound. "
    "Finally, mass photometry counts surface-landing events rather than solution concentrations, which makes the "
    "distributions sensitive to landing probability, nominal concentration, calibration and the number of recordings "
    "(Supplementary Table S6); apo ΔPrimase was recorded at 50, 100 and 200 nM hexamer equivalents, with two "
    "recordings at 50 nM and one at each of the others, apo Δcap across 25 to 200 nM in a single session with one "
    "recording per concentration, and the subunit assignments for the larger ΔZBD and ΔCTT assemblies remain "
    "provisional."
)

# ---------- limitations and conclusions (184 replaces the entry above)
TEXT[184] = (
    "Even a well-resolved concentration dependence would leave several steps of the catalytic cycle unresolved. Singh "
    "and colleagues showed how the distribution of times between successive turnovers of a single enzyme can "
    "constrain both the binding rate and the time spent in the bound state (33); variation among replicate wells does "
    "not provide those turnover times. We also measured unwinding and hydrolysis in separate reactions containing 600 "
    "and 300 nM Twinkle monomer, so the 45-min average hydrolysis rate cannot establish the number of nucleotides "
    "hydrolyzed per base pair unwound."
)
TEXT[185] = (
    "Two limits apply to every measurement reported here. Each construct came from a single protein preparation, and "
    "the replicate wells within an assay were technical replicates of that preparation, so the standard errors "
    "describe variation between wells rather than between independent preparations. Separate preparations would be "
    "needed to establish the size of the differences we report between constructs."
)
TEXT[186] = (
    "Construct hydrolysis was measured with ATP whereas construct unwinding was measured with UTP, so comparisons "
    "between the two activities span two nucleotides; matched single-nucleotide measurements are needed before a "
    "hydrolysis-to-unwinding ratio can be stated for any construct. The hydrolysis values are two replicates of one "
    "preparation per construct, and among the lowest-activity constructs the two replicates differ by up to twofold, "
    "leaving their internal rank order unresolved. For ΔPrimase, one replicate gave no detectable signal and the "
    "other a clear one, so its mean is provisional."
)
TEXT[187] = (
    "We could not determine what fraction of Twinkle formed active rings. Mass photometry counts the particles that "
    "land on a surface rather than solution concentrations, so the measured distributions are sensitive to landing "
    "probability, nominal concentration and mass calibration, and comparisons across concentrations depend on the "
    "number of recordings at each (Supplementary Table S9). Δcap and ΔPrimase have a single apo recording at most "
    "concentrations, and the subunit assignments for the larger ΔZBD and ΔCTT particles remain provisional."
)
TEXT[189] = (
    "Bulk phosphate release predicts neither the rate nor the extent of DNA unwinding by human Twinkle, in either "
    "direction. How much chemical turnover becomes productive strand separation is governed instead by two variables "
    "that we examined separately: nucleotide identity and C-terminal motor architecture. Within the C-terminus, the "
    "ten-residue cap, K623 to P632, is required to convert hydrolysis into UTP-dependent unwinding, whereas the "
    "distal tail, residues 633 to 684, restrains unwinding and adds unproductive turnover. Removing the N-terminal "
    "primase-like domain likewise unleashes rapid unwinding at low UTP. Together with the assembly and fork-binding "
    "data, these findings suggest that Twinkle regulates the onset of replication at two sequential gates: ring "
    "assembly and DNA capture govern how many templates acquire a helicase, and the response of the loaded motor to "
    "nucleotide then determines how many of those encounters launch a moving replication fork. Whether the "
    "primase-like domain also tunes nucleotide selectivity at that second gate remains an open question."
)
