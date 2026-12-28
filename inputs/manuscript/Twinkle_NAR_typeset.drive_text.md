Nucleic Acids Research Urbano et al.

Hydrolysis without unwinding: nucleotide identity and a C-terminal cap shape DNA strand separation by human Twinkle

Sebastian Urbano, Caroline Putnam, Colin Hart, Arturo Magana-Colin, Seung-Joo Lee, and Alfredo J. Hernandez∗

Department of Biology, Tufts University, Medford, Massachusetts, USA Correspondence: alfredo.hernandez@tufts.edu

ABSTRACT Twinkle is thereplicative helicase of human mitochondrial DNA (mtDNA). It unwinds the DNA duplex aheadof DNApolymeraseγ (Pol γ), which incorporates deoxyribonucleotides, whereas Twinkle itself hydrolyzes both ribonucleoside triphosphates (rNTPs) anddeoxyribonucleosidetriphosphates (dNTPs). Because hydrolysis and strand separation are not strictly coupled, we asked what determines how much nucleotide hydrolysis is converted into productive unwinding. Using a model DNA fork in vitro, we measured both activities across all four rNTPs and all four dNTPs. Holding the nucleotide substrate constant, we then systematically mutated the C-terminus to pinpoint structural elements that couple hydrolysis to unwinding. Nucleotide identity separated these two activities in opposite directions: Twinkle hydrolyzed cytidine triphosphate (CTP) without unwinding DNA, whereas deoxyguanosine triphosphate (dGTP) supported the fastest initial unwinding despite background-level hydrolysis, and uridine triphosphate (UTP) yielded the greatest overall extent of unwinding. Mutagenesis identified two C-terminal elements governing this mechanochemical coupling: the cap (ten conserved residues, K623–P632, lying across the nucleotide-binding pocket) and the distal tail (residues 633–684). Deleting the cap abolished detectable unwinding while leaving hydrolysis at or above wild-type (WT) levels, locating the defect in the conversion of hydrolysis into strand separation rather than in catalysis itself. By contrast, deleting the distal tail nearly doubled the extent of unwinding while reducing hydrolysis, whereas mutating the cap proline pair compromised hexamer assembly and halved unwinding. The isolated helicase domain unwound 75% of the fork at the lowest UTP concentration tested, where WT unwound 3%, and it became slower as UTP rose. AlphaFold3 modeling places F621 stacked on the nucleotide base and F628 against its edge; the ATP-bound structure 8E2L reproduces the edge-on geometry of F628 and places the F621 ring at a steeper angle to the base than the models do. A nucleotide hydrolysis assay therefore reports neither the rate nor the extent of DNA unwinding, and both fuel identity and C-terminal architecture govern how efficiently human Twinkle converts chemical turnover into fork progression.

Keywords:Twinkle; mtDNA replication; nucleotide hydrolysis; helicase; C-terminal cap; mechanochemical coupling

INTRODUCTION

Mitochondrial DNA (mtDNA) encodes core subunits of the respi- ratory chain. Three proteins are essential for its replication: the replicative helicase Twinkle, DNA polymerase γ (Pol γ), and the mi- tochondrial single-stranded DNA-binding protein (mtSSB), which together support extended DNA synthesis in a minimal reconstituted replisome (3). Twinkle unwinds the DNA duplex 5′ to 3′ and is stimulated by mtSSB (2). Mutations in the gene encoding Twinkle (TWNK) disrupt this machinery and cause mitochondrial disorders accompanied by mtDNA deletions or depletion (1).

Twinkle belongs to helicase superfamily 4 (SF4) and is evolution- arily related to the bacteriophage T7 primase–helicase (gp4). Its N- terminal region retains the fold of a DnaG-type primase, including a zinc-binding domain (ZBD), but human Twinkle has no reported primase activity; instead, this region binds DNA and supports pro- cessive synthesis by Pol γ (15, 16). We therefore refer to it as the primase-like domain throughout.

By contrast, the C-terminal region houses the helicase motor, wherenucleotide-bindingsitessit at theinterfacesbetweenneighbor- ing subunits of a ring capable of adopting multiple conformational states (4, 5). However, simply binding and hydrolyzing nucleotides at these subunit interfaces is not sufficient to unwind DNA. Pro- ductive unwinding requires Twinkle to load onto the substrate, co- ordinate nucleotide-driven conformational changes around the ring, and keep the separated strands apart against backward slippage and reannealing. Hydrolysis and strand separation therefore report on distinct aspects of motor function that can be measured indepen- dently. Throughout this work, productive unwinding refers to sepa- rated DNA that accumulates under our assay conditions.

To understand what governs how efficiently Twinkle converts hydrolysis into net strand separation, we investigated two distinct variables: nucleotide identity and C-terminal motor architecture. First, how effectively hydrolysis drives unwinding depends heav- ily on the nucleotide substrate itself. While Pol γ uses only dNTPs, Twinkle hydrolyzes both rNTPs and dNTPs, and the ho- mologous T7 primase–helicase sets a precedent both for base and sugar discrimination within the nucleotide pocket (13) and for nucleotide-dependent slippage that uncouples hydrolysis from for- wardmovement (8). At the sametime, Twinkle promotes nucleotide- independent DNA annealing, which actively competes with un- winding (2, 6, 7). To define the role of nucleotide chemistry, we

compared all four rNTPs, adenosine triphosphate (ATP), guano- sine triphosphate (GTP), cytidine triphosphate (CTP) and uridine triphosphate (UTP), with all four dNTPs, deoxyadenosine triphos- phate (dATP), deoxyguanosine triphosphate (dGTP), deoxycytidine triphosphate (dCTP) and deoxythymidine triphosphate (dTTP). The nucleotides supporting the fastest initial unwinding, the greatest overall extent of unwinding, and futile hydrolysis without unwind- ing were all distinct.

The second variable is the C-terminal architecture of the protein. Earlier mutagenesis implicated R609 and the phenylalanines F621 and F628 in helicase function (9), while single-molecule studies linked the ZBD and C-terminal region to pausing, unwinding, and rewinding (10). In the human sequence, residues F621 to P632 form the motif FNKNSLTFSIPP. Because apo cryo-EM structures (PDB: 7T8B and 7T8C) resolve residues K623–P632 lying directly across the nucleotide-binding pocket (4), we term this ten-residue stretch thecapandrefer totheremainingC-terminalsegment (residues633– 684) as the distal tail. Conventional C-terminal truncations remove both elements simultaneously; we therefore separated their contri- butions by generating constructs lacking the cap (Δcap, Δ623–632), the distal tail (Δtail, Δ633–684), or both (ΔCTT), alongside targeted substitutions of the C-terminal proline pair. The cap and distal tail acted in opposite directions.

We examined these two variables independently, testing the nu- cleotide series on wild-type (WT) Twinkle and the C-terminal con- struct series in the presence of UTP, and we report them as separate mechanistic axes rather than a single unified pathway. For each con- struct, we integrated UTP-dependent unwinding, ATP hydrolysis, DNA binding, and mass photometry to determine whether a variant assembles into a ring, engages the DNA substrate, and accumulates unwound product (Figure 1), complemented by ortholog conserva- tion analysis and ligand-conditioned AlphaFold3 modeling of the nucleotide pocket. Finally, a seventh construct comprising the iso- lated helicase domain (ΔPrimase) unwound the fork most effectively at the lowest UTP concentration tested, raising the possibility that the primase-like domain restrains the motor when fuel is limiting.

RESULTS

UTP yields the highest unwinding extent, whereas dGTP drives the fastest initial rate Twinkle can hydrolyze both rNTPs and dNTPs even though Pol γ incorporates only dNTPs during mtDNA synthesis, yet it was un-

1

Figure 1. Seven constructs separate the cap from the distal tail, and two assays separate the readouts. (a) Construct boundaries mapped onto the 684-residue human Twinkle sequence: WT (32–684), ΔZBD (171–684), Δtail (32–632), PPGG (P631G/P632G), Δcap (internal deletion of 623–632), ΔCTT (32–622), ΔPrimase (the isolated helicase domain) (I need to add this information: exact residue boundaries for ΔPrimase), and ΔPP (I need to add this information: define ΔPP, which appears in the hydrolysis dataset but nowhere else in the text). Colored blocks mark the ZBD, primase-like domain, linker, helicase domain, cap (623–632), and distal tail (633–684); dashed outlines mark deleted regions. The sequence detail below shows residues 621–632 (FNKNSLTFSIPP), highlighting F621, K623, L626, F628, P631, and P632. (b) Fork-unwinding assay. The substrate carries a 20-bp duplex stem labeled with Cy5 quenched by BHQ2, a 5′ poly(dT) arm, and a 3′ arm; strand separation relieves quenching, and a complementary trap oligonucleotide anneals to the displaced strand. (c) Hydrolysis assay. Inorganic phosphate released during unwinding is quantified by malachite green absorbance at 620 nm. Schematics are drawn for orientation and are not to scale. Purified protein preparations are shown in Supplementary Figure S1.2

Nucleic Acids Research Urbano et al.

Nucleic Acids Research Urbano et al.

rNTP dNTP

A ATP / dATP

60

3000 2 4 6 8 60

3000 2 4 6 8 Figure 2. Nucleotide identity sets how much DNA is unwound. (A–D) Absolute endpoint fractions unwound at approximately 105 min for ATP/dATP, GTP/dGTP, UTP/dTTP, and CTP/dCTP. Small symbols show individual measurements and larger symbols show mean ± SE (n = 3 technical replicates). Both nucleotide classes use solid curves in different shades of a shared base color. Hill curves were fitted over 62.5 µM to 8 mM using all observations; CTP and dCTP display their mean levels. (E,F) Measured fractions unwound at 62.5 µM and 2 mM. Bars show means, dots show individual measurements, and error bars show SE.

clear whether nucleotide identity changes how effectively hydrolysis drives strand separation. We therefore measured both the initial rate and overall extent of unwinding on a 20-bp model DNA fork across nucleotide concentrations from 62.5 µM to 8 mM, using a comple- mentary trap oligonucleotide to limit reannealing of the displaced strand.

Among the four rNTPs, ATP, GTP, and UTP all supported mea- surable strand separation, but their effectiveness differed sharply (Figure 2). UTP produced the highest fitted unwinding plateau at 43.6% of the fork and required nearly half the concentration for half-maximal activation compared with ATP (endpoint K1/2 of 0.84 mM versus 1.55 mM). By comparison, ATP and GTP reached lower plateaus of 33.5% and 34.2%, while dATP, dGTP, and dTTP reached 27.6%, 31.3%, and 10.8%, respectively. By contrast, nei- ther CTP nor dCTP raised unwinding above background (2–5%) at any concentration tested (Table 1).

The nucleotide that maximized total strand separation was not the one that drove the fastest onset of unwinding (Figure 3). At 2 mM nucleotide, dGTP supported the fastest initial unwinding rate at 1.20% of the starting fork per minute, against 0.90% min-1 for UTP,

E WT at 62.5 µM

ATP

dATP

GTP

dGTP

UTP

B GTP / dGTP

dTTP

CTP

dCTP

0 1 2 3 4 5 Fraction unwound (%)

C UTP / dTTP

60

3000 2 4 6 8 0 20 40 60

Fraction unwound (%)

0 2 4 6 8

Nucleotide (mM)

F WT at 2 mM

ATP

dATP

GTP

dGTP

UTP D CTP / dCTP

dTTP 60

CTP

dCTP 3000.33% min-1 for ATP and 0.13% min-1 for dTTP, whereas CTP and

dCTP remained at background (\~0.03% min-1).

Unwinding also exhibited steep, cooperative concentration de- pendence across the six active nucleotides, with Hill coefficients for the six resolved endpoint responses ranging from 2.55 to 3.47 over the 62.5 µM to 8 mM range. However, responses diverged at the highest dose: between 4 and 8 mM, measured unwinding continued to edge upward for UTP (40.7% to 44.9%) but declined for dATP (31.3% to 22.9%) and dTTP (12.4% to 7.6%). Thus, while the Hill fits capture overall activation, these high-concentration downturns point to an additional inhibitory or Mg2+-chelation effect at 8 mM nucleotide.

Hydrolysis and DNA unwinding diverge in both directions across nu- cleotides Given that UTP maximized unwinding extent and dGTP maximized initial unwinding rate, we asked whether either activity simply tracked nucleotide hydrolysis. We therefore measured phosphate re- lease by WT Twinkle across all eight nucleotides (Figure 5).

Comparing UTP with CTP revealed hydrolysis without unwind- ing. Pooling measurements at 0.5, 1, and 2 mM to dampen repli-

3

Nucleic Acids Research Urbano et al.

rNTP dNTP

A ATP / dATP

2

100 2 4 6 8 2

100 2 4 6 8 Figure 3. Initial unwinding rate ranks nucleotides differently from endpoint yield, with dGTP fastest. (A–D) Initial rates (Ak) derived from exponential fits to each replicate time course, expressed as percent of starting fork per minute. All concentrations from 62.5 µM to 8 mM were fitted to the Hill equation. Symbols and colors follow Figure 2. (E) Highest observed mean initial rate for each nucleotide, with the corresponding concentration indicated. (F) Initial rates measured at 2 mM. Bars show means ± SE and individual measurements (n = 3).

Table 1. Nucleotide dependence of unwinding and hydrolysis

Nucleotide Endpoint K1/2 (mM) Fitted endpoint (%) Initial-rate K1/2 (mM) Rate at 2 mM (% fork min-1) Hydrolysis K1/2 (mM) Hydrolysis rate, 0.5–2 mM (µM Pi min-1)

ATP 1.55 ± 0.22 33.5 1.45 ± 0.21 0.33 Not constrained 0.31 (95% CI 0.04–0.59) GTP 1.26 ± 0.09 34.2 1.34 ± 0.18 0.40 1.5 ± 0.8 0.25 (0.17–0.33) UTP 0.84 ± 0.17 43.6 1.31 ± 0.20 0.90 Not constrained 0.42 (0.10–0.74) CTP Not resolved Not resolved Not resolved 0.03 Nonsaturating 0.14 (0.03–0.25) dATP 0.80 ± 0.12 27.6 0.96 ± 0.20 0.63 Not constrained 0.21 (0.01–0.40) dGTP 0.74 ± 0.12 31.3 1.14 ± 0.27 1.20 Not constrained 0.09 (–0.03–0.22) dTTP 0.66 ± 0.24 10.8 0.64 ± 0.24 0.13 Nonsaturating 0.14 (0.02–0.27) dCTP Not resolved Not resolved Not resolved 0.03 Background 0.05 (–0.01–0.12)

Unwinding values are fit estimate ± fit SE from the Hill equation over 62.5 µM to 8 mM, with the fitted endpoint taken as the upper asymptote. ”Not resolved” marks a response that stays at background, so neither an marks asymptote a fit whose nor a SE half-response equals or exceeds concentration its estimate, is defined; and ”Nonsaturating” CTP and dCTP a sit response between still 2 and rising 5% at unwound 2 mM. The across pooled the hydrolysis series. Hydrolysis is the mean K1/2 of values nine measurements come from hyperbolic at 0.5, 1, fits and over 2 mM 0 to with 2 mM. its 95% ”Not CI. constrained” Estimates and fit SEs, in µM, are in Supplementary Table S4.

4

E Highest mean rate

mM

ATP 4dATP 4GTP 4dGTP 4UTP 8B GTP / dGTP

dTTP

2CTP 4dCTP 40.0 0.5 1.0 1.5 2.0 Initial rate (%/min)

C UTP / dTTP

2

100 2 4 6 8 0.0 0.5 1.0 1.5

Initial rate (%/min)

0 2 4 6 8

Nucleotide (mM)

F Rate at 2 mM

ATP

dATP

GTP

dGTP

UTP D 2

CTP / dCTP

dTTP

CTP

1dCTP

0

Nucleic Acids Research Urbano et al.

A ATP / dATP

B

GTP / dGTP

1.0

0.0

0.0

0.0 0.5 1.0 1.5 2.0

\[nucleotide\] (mM)

UTP / dTTP

0.0

1.0

0.5

0.5

0.0 0.5 1.0 1.5 2.0

\[nucleotide\] (mM)

C D

CTP / dCTP

1.0

0.0

0.0 0.5 1.0 1.5 2.0

\[nucleotide\] (mM)

Figure 5. Hydrolysis and unwinding rank nucleotides differently in both directions. Panels and symbols follow Figure 2. Rates represent phosphate accumulated over 45 min divided by 45 min after subtracting the matched no-nucleotide background; signed values are plotted with a gray line at zero. Solid curves show hyperbolic fits where saturation was resolved and constrained; UTP, ATP, dATP, and dGTP are shown without fitted curves because their K1/2 SEs equal or exceed their estimates. CTP and dTTP carry descriptive linear fits, and dCTP carries a constant background fit. Reactions contained 300 nM Twinkle monomer and were measured up to 2 mM (n = 3 technical replicates).

cate scatter near the plateau, Twinkle hydrolyzed CTP at 0.14 µM Pi min-1, roughly one-third of the 0.42 µM Pi min-1 rate with UTP and above zero (p = 0.022), yet CTP never lifted unwinding above background. At 2 mM, CTP hydrolysis reached 0.27 ± 0.05 µM Pi min-1, nearly matching UTP (0.33 ± 0.18 µM Pi min-1), but only UTP drove detectable strand separation.

dGTP showed the converse, rapid unwinding without detectable bulk hydrolysis. Despite supporting the highest initial unwinding rate of any nucleotide, pooled dGTP hydrolysis was 0.09 µM Pi min-1 and indistinguishable from zero (p = 0.125), matching the background level of inactive dCTP (0.05 µM Pi min-1, p = 0.095). Bulk hydrolysis therefore predicted neither the initial rate nor the final extent of unwinding. Only GTP yielded a constrained hydrol- ysis initial-rate for UTP, midpoint ATP, unwinding (KdATP, 1/2 = and midpoint), 1.5 dGTP ± 0.8 exceeded mM, whereas comparable the their hydrolysis estimates to its 1.34 K(Table 1/2 mM SEs 1; Supplementary Tables S4 and S10).

Nucleotide usage indices confirm uncoupling between turnover and un- winding

To evaluate nucleotide preference while accounting for both maxi- mal rate and concentration dependence, we calculated descriptive usage indices by dividing each fitted per-monomer upper rate by its corresponding tary Figure S19). KFor 1/2 unwinding, (Supplementary dGTP Table ranked S9 highest, and Supplemen- followed by UTP, dATP, GTP, ATP, and dTTP, while neither cytosine nu- cleotide produced a resolved response.

1.0

0.5

0.5

0.0 0.5 1.0 1.5 2.0

\[nucleotide\] (mM)

The unwinding indices and the hydrolysis point estimates sepa- rated the two activities again. Among the rNTPs, ATP and UTP yielded nearly identical hydrolysis indices (185 and 188 M-1 s-1), yet UTP produced a threefold higher unwinding index (13.9 versus 4.6 × 10-3 M-1 s-1), while GTP showed a lower hydrolysis index (23 M-1 s-1) with an unwinding index close to ATP (5.5 × 10-3 M-1 s-1). For the purine dNTPs, the two rankings inverted completely: dATP gave the higher hydrolysis estimate (350 versus 224 M-1 s-1 for dGTP), whereas dGTP gave a 1.9-fold higher unwinding index (17.7 versus 9.2 × 10-3 M-1 s-1), and dTTP scored lowest in both assays. Because only GTP had a constrained hydrolysis K1/2, we therefore relied on observed hydrolysis rates for our primary com- parisons (Figure 5 and Supplementary Table S10).

Removing the ribose 2′-hydroxyl accelerates purine-driven unwinding

BecausedATPanddGTPoutpacedtheirribonucleotidecounterparts inunwinding index, wedirectly compared eachsugar pair at a fixed2 mM concentration. Removing the 2′-OH roughly doubled the initial unwindingratefor adenine (dATPvs. ATP) and tripled it for guanine (dGTP vs. GTP), demonstrating that a ribose 2′-hydroxyl is not re- quired for rapid strand separation. By contrast, UTP drove unwind- ing roughly seven times faster than dTTP, a comparison that con- flates the loss of the 2′-OH with the addition of thymine’s 5-methyl group.

5

Nucleic Acids Research Urbano et al.

Table 2. Construct responses to UTP

Construct Fitted endpoint (% unwound) K1/2 (mM)

WT 43.6 ± 3.7 0.845 ± 0.166 Δtail 82.4 ± 6.7 1.075 ± 0.267 PPGG 22.8 ± 2.5 1.125 ± 0.375 ΔZBD 29.1 ± 1.7 0.029 ± 0.017 Δcap Not resolved Not resolved ΔCTT Not resolved Not resolved

Fit no resolved estimates saturating ± fit SE over response. 62.5 µM The to ΔZBD 8 mM fit UTP. explained The WT 25% row of is the the variance Hill fit from of individual the eight-nucleotide measurements series (R2 (Table = 0.25), 1). and For its Δtail, midpoint PPGG, is a and poorly ΔZBD, resolved we fitted descriptive Y = Top parameter. ⋅ S / (K1/2 + S). Δcap and ΔCTT showed Comparisons with WT use the reference experiment and should be interpreted in light of the recorded difference in assay concentration.

The C-terminal cap and distal tail exert opposite effects on DNA unwinding Having established how fuel identity shapes unwinding, we held the nucleotide constant, choosing UTP because it gave the largest unwinding extent, and varied the protein architecture. Previous C-terminal truncations removed both the nucleotide-proximal cap (residues 623–632) and the distal tail (residues 633–684) together, obscuring their individual functions; we therefore compared WT with Δcap, Δtail, and ΔCTT (Figure 1 and Supplementary Figure S1).The two regions gave opposite phenotypes (Figure 4 and Table 2). Removing the distal tail (Δtail) nearly doubled the fitted unwinding plateau to 82.4% compared with 43.6% for the WT reference (a 1.9- fold increase). By contrast, deleting the cap alone (Δcap) or together with the tail (ΔCTT) completely abolished UTP-dependent unwind- ing. In a complementary protein titrationat 4mM UTP, WT reached a saturating initial rate of 1.30% of the fork per minute, whereas ΔCTT reached only about one-quarter of that rate and ΔZBD fell in between (Supplementary Figure S8 and Supplementary Table S7). Because the WT reference comes from the eight-nucleotide series where assay concentration differed, cross-series endpoint compar- isons remain descriptive pending confirmation of that concentration difference.

Substituting the two cap-edge prolines with glycine (PPGG, P631G/P632G) while leaving F621 and F628 intact cut the fitted unwinding plateau roughly in half to 22.8% (Figure 4C and Table 2). Deleting the zinc-binding domain (ΔZBD) similarly lowered the plateau to 29.1%, about two-thirds of WT, with a low, poorly con- strained K1/2 (0.029 ± 0.017 mM, R2 = 0.25) that should not be interpreted as an affinity. Earlier single-molecule work also noted that C-terminal truncation alters both unwinding and ATP hydroly- sis (10).

Because ΔZBD remained active at low UTP, we next asked whether the isolated helicase motor (ΔPrimase) could unwind the fork on its own. At the lowest UTP concentration tested (62.5 µM), ΔPrimase unwound 75 ± 8% of the substrate at an initial rate of 1.34 ± 0.03% min-1, roughly twenty-four times the 3.1% that WT reached at the same concentration (Figure 4G, Supplementary Fig- ure S22, and Supplementary Table S11). However, raising UTP from 0.5 to 8 mM reversed this advantage, reducing ΔPrimase un- winding from 82 ± 6% to 56 ± 6% and its initial rate from 1.47 ± 0.09% to 0.82 ± 0.05% min-1 (a decline that persisted even after omitting one negative trace at 4 mM). Removing the primase-like domain therefore unleashes rapid unwinding at low UTP but intro- duces substrate-level inhibition at high UTP.

Deleting the cap leaves hydrolysis intact while abolishing unwinding Does deleting the cap disable catalysis itself, or does it uncouple hy- drolysis from strand separation? To distinguish these possibilities, we measured ATP hydrolysis for every construct in the absence and presence of fork DNA across two independent runs (Figure 10 and Table 3). WT Twinkle hydrolyzed 291 ± 111 pmol ATP without DNA and increased to 501 ± 55 pmol with fork DNA. The con- structs sorted into three catalytic behaviors: ΔCTT and ΔZBD hy- drolyzed more ATP than WT even without DNA (1029 ± 332 and 591 ± 4 pmol) and gained nothing when DNA was added; Δtail,

PPGG, and ΔPrimase showed no detectable hydrolysis above base- line without DNA and modest turnover with it (164 ± 88, 163 ± 53, and 134 ± 190 pmol); and Δcap mirrored WT’s DNA stimulation, hydrolyzing 458 ± 163 pmol without DNA and rising to 638 ± 142 pmol with fork DNA.

Both Δcap and ΔCTT failed to unwind DNA (Table 2), yet in the presence of fork DNA they hydrolyzed 127% and 209% of the WT ATP level, respectively. Deleting the cap therefore leaves both catalysisand DNA stimulationintact while severing their conversion into strand separation. Δtail inverted this pattern. It unwound nearly twice as much fork DNA as WT (82.4 ± 6.7% against 43.6 ± 3.7%, with comparable midpoints of 1.08 and 0.84 mM) while consuming 33% as much ATP.

Because apohexamer assemblyof Δtail (37.4 ± 0.7%six-subunit fraction) was indistinguishable from WT (34.0 ± 4.8%, Supplemen- taryTableS6), differencesinringassemblycannot explainwhyΔtail achieves more unwinding on less turnover. The cap and distal tail therefore act at distinct steps: the cap is required for hydrolysis to drive strand separation, whereas the distal tail is dispensable for un- winding and instead increases unproductive turnover. Two assay caveats bound this comparison: first, control-subtracted values with- out DNA for Δtail, PPGG, and ΔPrimase were slightly negative (– 95 to –109 pmol, reported as not detected), and the same baseline scatter places the three lowest DNA-stimulated values (\~160 pmol) within one control width of baseline so their internal ranking is not established; second, construct hydrolysis was measured with ATP whereas unwinding was measured with UTP.

Hydrolysis, assembly and DNA binding (detailed below) group theconstructsinto three classes. First, Δtail hydrolyzes least yet con- verts most: it eliminates DNA-independent idling, consumes a third of WT ATP with DNA, and achieves an 82% unwinding plateau from a WT-like apo hexamer population. Second, Δcap retains both catalysisandits DNA-dependent stimulation (+180 pmol upon DNA addition vs. +210 pmol for WT) yet produces no detectable strand separation. Third, ΔCTT and ΔZBD hydrolyze more than WT with- out DNA, show zero stimulation by fork DNA, and are uniquely dominated by oligomers larger than a hexamer. PPGG falls between these extremes, exhibiting no detectable apo hydrolysis, low DNA- stimulated turnover (163 ± 53 pmol), a reduced apo hexamer frac- tion (21.4 ± 0.3%), and halved unwinding (22.8 ± 2.5%).

Deleting the C-terminal region or ZBD impairs DNA fork binding

Because impaired unwinding can stem from failure to engage the substrate, we next measured equilibrium binding to fork DNA, ss- DNA, and blunt dsDNA using double-filter binding assays (Figure 6). WT Twinkle bound all three substrates tightly, reaching a fork- binding rable apparent amplitude affinities of 0.89 on ± ssDNA 0.03 (K(29 d,app ± = 7 39 nM) ± 3 and nM) blunt and dsDNA compa-

(30 ± 3 nM).

By contrast, deleting either the full C-terminal region or the ZBD compromised substrate engagement. Both ΔCTT and ΔZBD dis- played substantially lower fork-binding amplitudes than WT across titration series, and their defects diverged on simpler DNA sub- strates: ΔCTT still bound blunt dsDNA at roughly half the WT am- plitude (0.41 ± 0.12, Kd,app = 45 ± 24 nM) but showed no measur-

6

Nucleic Acids Research Urbano et al.

UTP titrations Fraction unwound (%)

A WT 100

B Δtail 100

H 62.5 µM UTP

80

50

50 6020000 4 8 0 4 8 10C PPGG

D ΔZBD 020

1050

000 4 8 0 4 8 20 1000 4 8 100

WT Δtail

PPGG

ΔZBD

Δcap

ΔCTΔTPrimase

WT Δtail

PPGG

ΔZBD

Δcap

ΔCTΔTPrimase

Figure 4. The cap and distal tail have opposing effects on UTP-dependent unwinding. (A) WT from the eight-nucleotide series, fitted to the Hill equation. (B–F) Δtail, PPGG, ΔZBD, Δcap, and ΔCTT measured in the construct series, with hyperbolic fits for B–D and overall means for E and F. The gray WT reference curve is overlaid in B, D, and G; y-axis scales in C, E, and F are expanded to resolve smaller responses. (G) ΔPrimase with its full-range substrate-inhibition fit across all 22 wells; a triangle at zero marks the negative J7 observation. (H,I) Absolute measured endpoint fractions at 62.5 µM and 2 mM UTP (H includes a 25–60% axis break). Bars show means ± SE with individual measurements. (J) Initial rates over 0–500 µM UTP for ΔPrimase and the WT reference, derived from full-range fits to the first-20-min slopes (curves begin at 62.5 µM, the lowest measured dose). ΔPrimase had no zero-UTP control. PPGG and ΔZBD have two or three technical replicates per concentration, and other constructs generally have three.

Table 3. Construct hydrolysis beside construct unwinding

Construct ATP hydrolyzed, –DNA (pmol) ATP hydrolyzed, +DNA (pmol) % of WT (+DNA) UTP unwinding plateau (%)

WT 291 ± 111 501 ± 55 100 43.6 ± 3.7 Δcap 458 ± 163 638 ± 142 127 Not resolved Δtail Not detected 164 ± 88 33 82.4 ± 6.7 ΔCTT 1029 ± 332 1048 ± 291 209 Not resolved PPGG Not detected 163 ± 53 32 22.8 ± 2.5 ΔZBD 591 ± 4 544 ± 116 109 29.1 ± 1.7 ΔPP 2 ± 3 257 ± 11 51 Not measured ΔPrimase Not detected 134 ± 190 27 Not measured

ATP hydrolyzed is the mean ± SD of two independent runs, control-subtracted. ”Not detected” marks a control-subtracted value at or below zero. Unwinding is the fitted plateau from the UTP titration (Table 2); the two activities were measured with different nucleotides. The percentage column divides the raw group mean by the matching WT raw group mean. The values for Δtail and PPGG with DNA differ by less than 2 pmol, so their 33% and 32% entries are not distinguishable. Figure 10B uses run-matched normalization.

7

I 2 mM UTP

100

80

E Δcap

F ΔCTT

604 40220000 4 8 G ΔPrimase J ΔPrimase initial rate (%/min)1001.6

50

0.8

WT

00 4 8

0.0

0 250 500 UTP (mM)

UTP (µM)

Nucleic Acids Research Urbano et al.

A ATP hydrolyzed in 15 min

1250

1000

750

−Fork DNA +Fork DNA 500

250

0

WT Δtail

PPGG ΔZBD Δcap ΔCTT ΔPP

ΔPrimase

B ATP hydrolysis relative to WT with matching DNA condition

600

400

200

0

WT Δtail

PPGG ΔZBD Δcap ΔCTT ΔPP

ΔPrimase

Figure 10. ATP hydrolysis by the Twinkle constructs. (A) ATP hydrolyzed after 15 min with 1 mM ATP and 600 nM Twinkle monomer in the absence (light bars) or presence (dark bars) of 15 nM fork DNA. (B) Hydrolysis relative to WT in the matching run and DNA condition (WT = 100%). Bars show mean ± SE of two independent runs, with individual run values shown as colored symbols. Negative control-subtracted differences are plotted as zero (Methods).

able ssDNA binding, whereas ΔZBD showed no detectable binding to blunt dsDNA and Δcap showed no detectable binding to either ssDNA or blunt dsDNA. DNA binding by Δtail was not measured in this series.

C-terminal and ZBD mutations reshape Twinkle’s oligomeric distribution

Since ΔZBD and ΔCTT bound fork DNA poorly and hydrolyzed ATP independently of DNA, we asked whether these mutations al- tered ring assembly. We therefore profiled the apo oligomeric distri- butions of WT and every variant by mass photometry (Figure 7).

At 100 nM hexamer equivalents, WT and Δtail assembled sim- ilarly, with roughly one-third of particles falling in the six-subunit window (34% and 37%, respectively) and forming a clear hexamer peak (Figure 7A,B and Supplementary Table S6). Mutating the cap prolines (PPGG) reduced this hexamer population to 21%, though a distinct six-subunit peak persisted. Δcap also assembled into rings. Its50 nM recording gavea six-subunit fraction of 50.4% with a peak near 427.5 kDa and its 100 nM recording gave 52.1%, while K623A populated 23.0% of the same window at 50 nM.

In sharp contrast, ΔZBD and ΔCTT shifted heavily toward larger assemblies. At 100 nM, the larger of two major size classes ac- counted for 47.1 ± 2.7% of ΔZBD particles and 45.3 ± 3.0%

of ΔCTT particles (Figure 7C), with the ratio of larger to smaller peak positions spanning 1.93 to 2.07 across recordings (Supplemen- tary Table S6). For ΔZBD, these peaks corresponded to 6.4–7.0 and 12.8–13.9 apparent subunits, consistent with human Twinkle’s known propensity to form heptamers and stacked heptamers (4, 17), though calibration uncertainty can shift both peaks. Apo ΔPrimase at 50 nM hexamer equivalents showed almost no hexamer signal (0.26 ± 0.26% in the six-subunit window; mean-profile peak near 2.3 apparent subunits), indicating that the isolated motor does not stably pre-assemble into hexamers without ligands.

Fork DNA shifts WT and Δtail hexamers in opposite directions

Because apo assembly alone did not explain why Δtail unwinds nearly twice as much DNA as WT, we next tested how UTP and fork DNA reshape oligomeric states at 50 nM hexamer equivalents (Supplementary Figures S10, S11, and S14). For WT Twinkle, ei- ther ligand strongly stabilized ring-sized assemblies, lifting the six- subunit fraction from 31% in apo controls to 87% with UTP and 77% with fork DNA. Fork DNA had the opposite effect on Δtail, collapsing its six-subunit fraction from 49% to 8%, while ΔZBD and ΔCTT retained their larger higher-mass populations under ev- ery ligand condition. (The apo percentages differ from those in Sup-

8

Nucleic Acids Research Urbano et al.

A

Fork DNA B

Singlestranded DNA C Blunt doublestranded DNA 0.8

0.0

0.0

0.0

0 100 200 300 400

0.2

0.8

0 100 200 300 400

0.8

0.4

0.4

0.4

0 100 200 300 400 D

E

F

0.2

0.2

0.2

0.2

0 100 200 300 400

0 100 200 300 400 \[Twinkle\] (nM monomer)

\[Twinkle\] (nM monomer)

WT CTT ZBD PPGG cap

Figure 6. Removing the cap and distal tail together reduces fork binding. (A) Fork DNA, (B) ssDNA, and (C) blunt dsDNA. Top row: full response scale; aligned bottom row: expanded mutant observations omitting WT throughout and ΔCTT from (C) because its amplitude exceeds the expanded frame. A caret marks one point lying above the frame (one PPGG ssDNA replicate at 1.56 nM reading 0.52 against –0.02 for its partner, while neighboring doses remain at background). Markers show mean ± SE across titrations; curves are fits to Y = Bmax ⋅ Sh / (Kd,apph + Sh) where binding was measurable and mean levels otherwise. Responses are baseline-corrected and signed. The shared 0–400 nM display omits PPGG fork measurements at 750–3000 nM (reported in the source table). No Δtail binding series was collected. Note that a small fitted Kd,app does not establish WT-like binding capacity when amplitude is low.

plementary Table S6, 29% for WT and 45% for Δtail, because the ligand comparisons use a common calibration and common window boundaries.)

We also tested whether fork DNA could induce assembly of ΔPrimase, which lacked an apo hexamer peak. Adding fork DNA alone shifted the dominant ΔPrimase peak from \~80 kDa to \~190 kDa (Supplementary Figures S11F and S20G). Although 190 kDa matchesthemassof sixΔPrimasesubunits(189.6 kDa), boundDNA also contributes to the optical mass signal, so this shift alone cannot definitively assign a hexamer. In the same measurement series, apo WT and PPGG at 150 nM monomer both exhibited a dominant peak near 450 kDa (Supplementary Figures S10A,B and S20A,B).

F621 and F628 contact the nucleotide base in distinct geometries

Because Δcap still forms hexamers and hydrolyzes ATP yet can- not unwind DNA, we sought to identify specific atomic contacts within the cap that couple nucleotide binding to motor output. We therefore compared DNA-free AlphaFold3 models of human Twin- kle hexamers (24 nucleotide pockets across four runs) with the five ATP-bound pockets of the experimental Lates calcarifer cryo-EM structure 8E2L, which maps onto human Twinkle with a constant 120-residue offset (Figure 8). Because the 24 predicted pockets de- rive from repeated runs of one model rather than independent exper- imental observations, we treated their agreement with 8E2L as the

0.2

0.0

0.0

0.0

0 100 200 300 400 \[Twinkle\] (nM monomer)

primary validation test.

Both the predictions and the experimental structure place the cap directly across the intersubunit nucleotide pocket, but its two con- served phenylalanines engage the base in fundamentally different ways (Table 4). F621 stacks directly on the purine ring in a parallel- displaced geometry across all 24 predicted pockets (centroid sepa- ration 3.56 ± 0.06 Å, interplanar angle 15.5 ± 1.6°). By contrast, F628 approaches the base edge-on: although its closest heavy atoms sit just 3.48 ± 0.19 Å from the base, its ring centroid is laterally displaced (5.12 ± 0.10 Å) and steeply inclined (55.5 ± 2.0°), yield- ing zero π–π stacking calls in any pocket. The five ATP pockets of 8E2L reproduce both orientations, matching F628’s predicted cen- troid separation and lateral offset within 0.2 Å, while placing the F621 ring at a steeper angle to the base than the models do (Ta- ble 4). Apo human cryo-EM structures 7T8B and 7T8C resolve the polypeptide chain through residues 631 and 630, so the cap is already ordered across the pocket before nucleotide binds (4).

Phosphate and intersubunit contacts were equally consistent be- tween models and experiment. Walker A residues G418, G420, K421, T422, and T423 hydrogen-bonded to the phosphates in ev- ery pocket of both sets, while K421, H558, trans-K607, and trans- R609 formed invariant salt bridges. R601 contacted the base in both (via a hydrogen bond and, in all 24 predicted pockets, a cation– π interaction), and trans-D611 hydrogen-bonded in half of pre-

9

Nucleic Acids Research Urbano et al.

A Apo Twinkle at 50 nM hexamer equivalents

Shown / eligible

50 0B Six-subunit window 100 M D T H 12 WT 2/3 80 Δtail 3/3

40080 PPGG 1/3

400C Higher-mass fraction

60 ΔZBD 1/1

30080 Δcap 1/1

40060 ΔCTT 2/3

300D Peak positions in panel A

80 ΔPrimase 2/2

4000 1 2 4 6 8 10 12 14

Apparent subunits per particle

Figure 7. Apo mass distributions of Twinkle and its variants. (A) Calibrated representative profiles at 50 nM hexamer equivalents, with SE shading where multiple profiles contribute to the mean. Labels indicate the numbers of shown and eligible recordings in the export collection. M, D, T, H, and 12 mark one, two, four, six, and twelve apparent subunits. (B) Fraction of particles in the six-subunit window across the concentration series, with descriptive fitted trends. (C) Higher-mass fraction for ΔZBD and ΔCTT on a 20–65% axis. (D) Detected peak positions from panel A. Original population summaries used instrument-based recording selection, while supplemental 50 nM overlays use available instrument- calibrated recordings. K623A and Δcap each have one eligible recording at 50 nM, and Δtail II remains separate pending confirmation of construct identity.

Table 4. Ring geometry of F621 and F628 relative to the nucleotide base

Residue Source Centroid separation (Å) Lateral offset (Å) Interplanar angle (°)

F621 AlphaFold3, n = 24 3.56 ± 0.06 0.76 ± 0.08 15.5 ± 1.6 F628 AlphaFold3, n = 24 6.14 ± 0.15 5.12 ± 0.10 55.5 ± 2.0 F621-equivalent 8E2L, n = 5 3.98 ± 0.02 0.51 ± 0.20 34.3 ± 7.0 F628-equivalent 8E2L, n = 5 6.02 ± 0.03 5.31 ± 0.02 61.0 ± 1.1

Mean ± SD. Values describe each phenylalanine ring relative to the plane of the nucleotide base. The closest heavy atoms of F628 lie 3.48 ± 0.19 Å from the base in the predicted pockets, so a short interatomic distance does not by itself indicate stacking. The 24 predicted pockets are four prediction runs by six subunit interfaces and are not independent observations. In 8E2L, the F621-equivalent ring sits 34.3 ± 7.0° from the plane of the base, outside the range that defines parallel stacking, whereas the predicted pockets give 15.5 ± 1.6°. The predicted geometry is therefore more nearly parallel than the experimental one, which is why PLIP calls π–π stacking at this position in every predicted pocket and in one of the five pockets of 8E2L.

10

WT Δtail PPGG

ΔZBD Δcap ΔCTT

ΔPrimase K623A

60

4020025 50 100 200

Twinkle (nM hexamer equivalents)

ΔZBD ΔCTT

60

5040302025 50 100 200 Twinkle (nM hexamer equivalents)

WT

2.0 6.0

Δtail

2.0 6.0

PPGG

1.9 6.0

ΔZBD

1.4 7.0 13.4

40 K623A 1/1

Δcap

1.1 5.9

ΔCTT

1.3 5.8 11.1

20ΔPrimase

2.3

K623A

5.4 00 2 4 6 8 10 12 14 16

Apparent subunits per particle

Nucleic Acids Research Urbano et al.

A B Contacts per pocket type

C Ring geometry

F621 F628

AlphaFold3 · GTP (24 pockets) 8E2L · ATP (5 pockets)

Figure 8. F621 stacks on the nucleotide base and F628 meets it edge-on, in both prediction and experiment. (A) Representative AlphaFold3 GTP–Mg pocket showing the cap ribbon K623–P632 (teal), F621 (magenta), the nucleotide (orange), and trans-D613 (dark red), with dotted lines marking selected atom pairs. (B) Percentage of pockets containing each PLIP contact in predicted GTP-bound pockets (blue circles, 24 pockets) and experimental ATP-bound 8E2L pockets (orange diamonds, 5 pockets); highlighted rows denote cap-associated residues. (C) Ring centroid separation and interplanar angle for F621 and F628 using the same symbols, with shading marking angles below 30°. Predicted and experimental geometries are summarized in Table 4; the 2D pocket interaction map and conservation-versus-distance analyses appear in Supplementary Figures S18 and S17, respectively.

11

0204060

T423 H-bond T422 H-bond S419 H-bond R609 salt bridge K607 salt bridge R601 H-bond R601 π–cation F621 π stack G420 H-bond H558 salt bridge K421 salt bridge G418 H-bond K421 H-bond R609 H-bond P416 H-bond D611 H-bond T417 H-bond E445 H-bond K623 H-bond Q581 H-bond F628 π stack Q445 H-bond G612 H-bond

3 4 5 6 7 Centroid separation (Å)

0 25 50 75 100

Pockets with contact (%)

Nucleic Acids Research Urbano et al.

dicted pockets and four of five experimental pockets. K623 con- tacted the nucleotide itself only occasionally (5 of 24 predicted pock- ets, 0 of 5 experimental), but it maintained an intersubunit contact with trans-D613 on the neighboring subunit at a minimum side- chain distance of 2.63 ± 0.02 Å, which places the cap between nu- cleotide occupancy and subunit–subunit communication. Modeling five alanine variants further highlighted local sensitivity: substitu- tions reduced prediction confidence specifically at the nucleotide in- terface while leaving global scores largely unchanged, with double (F621A/F628A) and triple (F617A/F621A/F628A) mutations caus- ingsharper local dropsthansinglesubstitutions(SupplementaryFig- ure S15).

Residues closest to the nucleotide are the most conserved across Twinkle orthologs If the cap directly senses nucleotide identity and relays it across the subunit interface, then residues facing the nucleotide should be un- der the strongest evolutionary constraint. We tested this prediction using both a broad SF4 profile-HMM alignment (21,029 sequences) and an independent alignment of 111 Twinkle orthologs spanning residues 615–635.

Across the 21,029 SF4 helicase regions, aromaticity at the F621 and F628 positions was deeply conserved: an aromatic residue occu- pied F621 in 92.0% of sequences, F628 in 95.5%, andboth positions simultaneously in 89.6%, with all but a single sequence preserv- ing the seven-residue spacing between them (Supplementary Fig- ure S16). Within human F621–P632, four positions, F621, K623, L626 and F628, approached within 4 Å of the modeled nucleotide in at least one ligand state (and never exceeded 5.3 Å), whereas the remaining eight positions stayed at least 8.8 Å away (Supplemen- tary Figure S17). Those four nucleotide-facing residues were also the most conserved across the 111 Twinkle orthologs (matching hu- man in 95.5%, 92.8%, 91.9%, and 86.5% of sequences, versus a maximum of 83.8% among the other eight), producing a strong in- verse correlation between nucleotide distance and sequence identity (Spearman ρ = –0.81). Independent ConSurf grades reproduced this gradient exactly, assigning the four nucleotide-facing residues a mean grade of 8.5 versus 5.6 for the remaining eight (ρ = –0.82; Supplementary Figure S17). The frequencies of P631 and P632 var- iedamong the sampledclades. (I needto addthis information: clade frequenciesfor P631 andP632and asupplementary figure/table call- out, or remove this sentence.)

DISCUSSION

Nucleotide hydrolysis and productive DNA unwinding A central question in helicase enzymology is how faithfully bulk nu- cleotide hydrolysis predicts DNA unwinding. For human Twinkle, our eight-nucleotide comparison demonstrates that it predicts nei- ther rate nor extent: CTP supported significant phosphate release without measurable strand separation, dGTP drove the fastest ini- tial unwinding while hydrolysis remained indistinguishable from background, and UTP yielded the greatest total accumulation of unwound DNA. Because unwinding and hydrolysis were measured in separate reactions (600 and 300 nM Twinkle monomer, respec- tively), we compare rank orders across nucleotides rather than abso- lute rate ratios.

Mutating the protein at a fixed nucleotide reproduced this same uncoupling. Both Δcap and ΔCTT hydrolyzed ATP at or above WT levels while separating no detectable strands, whereas Δtail unwound nearly twice as much fork DNA on a third of the ATP turnover. These opposing phenotypes indicate that the cap acts downstream of catalysis, converting chemical energy into mechani- cal strand separation, rather than driving the chemical step itself. (I need to get this data: matched ATP and UTP hydrolysis/unwinding measurements before stating this mechanistic conclusion uncondi- tionally.)

The detection limit of the malachite green assay accounts for

rapid dGTP unwinding without measurable hydrolysis. A reaction containing 50 nM of a 20-bp fork holds 1 µM base pairs; if Twin- kle hydrolyzed one nucleotide per base pair, unwinding 31% of the substrate once would generate only 0.31 µM Pi, corresponding to a 45-min average rate of 0.007 µM Pi min-1. That value lies roughly 20-fold below our lowest nonzero standard (6.25 µM Pi, or 0.14 µM Pi min-1), meaning productive, tightly coupled unwinding can easily proceed below the bulk hydrolysis detection floor.

By contrast, WT Twinkle’s mean UTP hydrolysis rate of 0.42 µM Pi min-1 generates \~19 µM Pi over 45 min, nearly twenty times the 1 µM base pairs present in the reaction. Most bulk hydrolysis by WT Twinkle is therefore not converted into net strand separation, likely reflecting repeated DNA engagement, futile cycling, or idling. This excess bears on how construct hydrolysis should be read: lower bulk hydrolysis (as in Δtail) does not mean the motor lacks energy to un- wind, and higher bulk hydrolysis (as in ΔCTT or ΔZBD) does not signify a stronger motor. In a coupled helicase, mechanical load and ring gating normally restrain ATPase turnover; consequently, a vari- ant that hydrolyzes more than WT has more likely lost that restraint than gained catalytic power. ence The arises maximal (Supplementary rate and K1/2 Figure together S19). show UTP how outperformed nucleotide prefer- ATP by a threefold margin in unwinding index through both a 2.7-fold higher upper rate and a slightly lower midpoint (1.31 vs. 1.45 mM). Between dGTP and dATP, however, dGTP had a slightly higher mid- point (1.14 vs. 0.96 mM) yet achieved a higher unwinding index strictly through its superior maximal rate. Although normalizing by total monomer accounts for protein input, the fraction of active hexamers could still vary across nucleotides.

Mechanistically, nucleotide identity could govern fork loading, forward stepping, pausing, backward slippage, or competing strand reannealing. The homologous T7 primase–helicase exhibits both nucleotide-dependent slippage and specific base/sugar recognition in its pocket (8, 13), and Twinkle itself catalyzes DNA annealing and RNA-strand exchange (7, 14). While our trap oligonucleotide curbs spontaneous reannealing, it does not distinguish forward step- ping from unproductive engagement; measuring initial hydrolysis and unwinding simultaneously under matched conditions, alongside the available free energy of hydrolysis and mechanical work, would be required to determine the true nucleotide cost per base pair. Fi- nally, because initial rates with dATP, dTTP, and GTP declined be- tween 4 and 8 mM while total MgCl2 was held at 10 mM, deple- tion of free Mg2+ may contribute to high-dose downturns; assays at matched free Mg2+ concentrations would separate chelation from direct substrate inhibition.

At 2 mM, the two- to threefold faster initial rates with dATP and dGTP over ATP and GTP confirm that Twinkle does not require a ribose 2′-OH for rapid unwinding, with the largest gain for gua- nine. Because UTP versus dTTP alters both the sugar and the 5- methyl group of thymine, comparing UTP against dUTP and riboth- ymidine triphosphate against dTTP would cleanly separate those contributions. Similarly, the distinct binding geometries of F621 and F628 offer direct mutational tests of base recognition: F621Y and F621L would perturb the stacking surface, whereas F628Y and F628L would probe the edge-on contact.

The contribution of the C-terminal cap to DNA unwinding Holding UTP constant while mutating the C-terminus exposed a sharp functional division between two adjacent segments: deleting the distal tail boosted unwinding nearly twofold, whereas deleting the ten-residue cap abolished it completely (Figure 9). Both Δcap and ΔCTT remove F628 alongside neighboring residues, yet PPGG retains both F621 and F628 and still drops the unwinding plateau to 23%. Meanwhile, Δtail removes K633, N634, and the rest of the distal tail without impairing unwinding. These comparisons place the essential unwinding requirement in the cap itself and implicate its terminal proline pair (P631/P632). While Matsushima et al. pre-

12

Figure 9. Proposed relationship between Twinkle loading, nucleotide binding, and fork activation. (1) Schematic illustrating a pathway in which nucleotide favors ring assembly prior to loading onto the 5′ strand (though Twinkle can also encircle circular ssDNA without added nucleotide (6)); nucleotide binding to a loaded ring then promotes initiation of strand separation. (2) In the modeled pocket, F621 stacks against the base, F628 contacts its edge, K623 approaches trans-D613 on the neighboring subunit, and P631/P632 sit at the distal edge of the cap. (3) The distal tail may delay the transition to active unwinding. Lower panels summarize variant phenotypes: fitted UTP plateaus were 82% for Δtail, 44% for WT, and 23% for PPGG (Table 2); higher-mass peaks corresponded to 12.8–13.9 apparent subunits for ΔZBD and 11.2–11.6 for ΔCTT across 25–200 nM hexamer equivalents (Supplementary Table S6), with paired rings shown as one possible interpretation. Δcap lacked detectable UTP-dependent unwinding (the broken ring is schematic; its apo profile retained a six-subunit peak in Figure 7). Loading and activation steps were not directly observed. Lower panels also distinguish ATP hydrolysis phenotypes: WT and Δcap are stimulated by fork DNA, Δtail and PPGG show no hydrolysis above baseline without DNA, and ΔCTT and ΔZBD hydrolyze constitutively without DNA stimulation.

viously showed that mutating aromatic residues in this region im- pairs hydrolysis and causes mtDNA depletion (9), our deletion and proline-substitution series targets distinct elements within the same regulatory module.

Across both the 21,029-sequence SF4 HMM and our 111- ortholog alignment, the four residues facing the nucleotide, F621, K623, L626 and F628, stand out as the most conserved positions in the F621–P632 motif (with F628 more frequently aromatic broadly across SF4, though slightly less strictly identical to human pheny- lalanine than F621 amongTwinkle orthologs). BecauseK623simul- taneously bridges across the subunit interface to trans-D613 in our models, the cap is ideally positioned to relay nucleotide occupancy into intersubunit coordination, echoing mechanochemical coupling mechanisms described in other ring helicases (18–20).

Does the primase-like domain restrain unwinding at low UTP concentra- tions? Whereas deleting the cap shut down unwinding, removing the entire N-terminal primase-likedomain(ΔPrimase) created a motor that un- wound 75% of the fork even at the lowest UTP concentration tested (62.5 µM; Figure 4G). This advantage was strongly concentration- dependent: at 0.5 mM UTP, ΔPrimase unwound roughly nine times faster thanWT(1.47 ± 0.09% vs. 0.16 ± 0.05% min-1), yet by8mM UTP their rates converged (0.82 ± 0.05% vs. 0.92 ± 0.06% min-1), because rising UTP accelerated WT while slowing ΔPrimase (Sup- plementary Figure S22 and Supplementary Table S11).

The primase-like domain may act as a brake when nucleotide is limiting. Single-molecule studies have shown that ZBD–DNA contacts induce pausing and slow unwinding by Twinkle, an inhi- bition that mtSSB can relieve (10). At low UTP, longer waiting times for nucleotide binding may give the ZBD extra time to grip the DNA; breaking that contact would then delay the next translocation step. Removing the primase-like domain would therefore shorten pauses and increase the fraction of time spent actively unwinding, even if the instantaneous stepping speed between pauses remained

unchanged.

Could this N-terminal restraint also shape nucleotide selectiv- ity? If pause duration depends on which nucleotide occupies the pocket, the primase-like domain could suppress some fuels more strongly than others. Testing WT and ΔPrimase across the full eight- nucleotide panel would directly resolvethis: a uniform fold-increase across all fuels would indicate a general brake, whereas a shift in rel- ative preference among UTP, ATP, and dGTP would implicate the primase-like domain in nucleotide discrimination.

Alternatively, deleting the primase-like domain could simply in- creasethefractionofmoleculesthat productivelyengageashort fork. High activity on a 20-bp fork does not guarantee effective genome replication: Johnson et al. showed that a C-terminal Twinkle con- struct retaining the linker supported Pol γ strand displacement on short forks but failed to sustain multikilobase DNA synthesis (16). Contacts that slow the motor over short distances may thus be the very contacts that prevent dissociation over long templates. In mass photometry, althoughapoΔPrimase rarely populated thesix-subunit window, fork DNA shifted its dominant peak from \~80 to \~190 kDa (Figure 7 and Supplementary Figure S20G), leaving open whether the fork actively templates hexamer assembly or selectively captures a minor pre-assembled species (15–17).

Effects of deletions and proline substitutions on assembly Mass photometry revealed that C-terminal and N-terminal perturba- tions alter oligomerization even in the absence of DNA. Substitut- ing the cap prolines (PPGG) lowered the hexamer population across concentrations, whereas deleting either the ZBD (ΔZBD) or the en- tire C-terminus (ΔCTT) shifted roughly half of all particles into a higher-mass class at twice the molecular weight of the smaller peak. Although stacked hexamersor heptamerscouldproduce this twofold mass ratio, mass photometry alone cannot distinguish stacked rings fromalternativeringstoichiometriesorlessorderedassociations; we therefore classify these states conservatively by size class. Because equilibrium snapshots do not reveal assembly order, time-resolved

13

Nucleic Acids Research Urbano et al.

Nucleic Acids Research Urbano et al.

concentration jumps, dilution and subunit-exchange assays, paired with thermal or denaturant stability measurements, will be needed to separate assembly pathways from kinetic and conformational sta- bility.

Ring formation, fork loading, and motor activation

What ultimately determines whether a Twinkle ring establishes an active replication fork? We propose a two-step model separating fork loading from motor activation (Figure 9): Twinkle must first en- circle the translocation strand, and the loaded ring must then initiate duplex separation before it dissociates. Shifting either the fraction of templates that acquire a ring or the probability that a loaded ring begins unwinding will alter net product accumulation.

These two steps need not share the same nucleotide requirement. Jemt et al. demonstrated that Twinkle can encircle circular ssDNA without nucleotide, and then support Pol γ primer extension into a duplex once nucleotide is supplied (6). In our mass photome- try assays, both fork DNA alone (77%) and UTP alone (87%) en- riched WT particles in the six-subunit window relative to apo con- trols (31%; Supplementary Figure S14). Because UTP alone drives hexamerization without DNA, the abundance of ring-sized particles cannot serve as a proxy for DNA loading, and mass alone does not prove that DNA passes through the central channel.

The hydrolysis and mass photometry datasets link oligomeric state to DNA gating. ΔCTT and ΔZBD are the only two constructs dominated by higher-order assemblies (11.2–11.6 and 12.8–13.9 apparent subunits, representing 45–57% and 39–60% of particles across 25–200 nM; Supplementary Table S6), and they are also the onlytwo constructsthat hydrolyzemoreATP than WTwithout DNA while gaining nothing from fork DNA. One interpretation is that the single hexamer enforces DNA-gated hydrolysis, whereas paired or higher-order rings turn over ATP constitutively without DNA stim- ulation. Because these subunit assignments are provisional and we did not assay isolated higher-order fractions separately, this link re- mains a hypothesis rather than a proof.

Within this framework, each C-terminal variant maps onto a dis- tinct step:

• PPGG impairs loading and assembly: Although PPGG retained roughly two-thirds of WT’s hexamer population (with its largest apparent penalty at the monomer–dimer step), its fork binding failed to saturate and its UTP unwinding plateau fell from 44% to 23% (Figures 4, 6, and 7). P631 and P632 likely rigidify the unbound cap; replacing them with glycine broadens the conformational ensemble, making the geometry required for both ring assembly and fork capture costlier to attain (though altered intersubunit contacts or hydration could contribute similarly at a single temperature).

• The distal tail restrains motor activation: Fork DNA alone reduced Δtail’s six-subunit fraction from 49% to 8% (re- covering to \~43% when UTP was also present in a single recording), yet Δtail reached an 82% unwinding plateau versus 44% for WT. We propose that the distal tail acts as a brake delaying the transition from a DNA-bound ring to an actively unwinding motor; removing it increases the probability that a fork encounter proceeds to strand separation (though without direct Δtail binding data, altered loading cannot yet be ruled out).

• ΔZBD and ΔCTT sequester rings into higher-order states: Both variants bound fork DNA poorly and accumulated \~12–14- subunit assemblies, which would deplete the pool of single rings available for fork loading unless those larger particles dissociate before engaging DNA.

• ΔPrimase accelerates initiation at low UTP: If theprimase-like domain prolongs the lag between loading and the first unwinding

step, deleting it would allow a larger share of loaded rings to fire at low UTP, which would explain its rapid ensemble rate even if individual motors step at normal speed.

Implications for mtDNA synthesis, turnover, and mitochondrial function Our mutagenesis defines three mechanistic phenotypes: (1) remov- ing the distal tail preserves assembly and DNA gating while curbing futile turnover, funneling more hydrolysis into productive unwind- ing; (2) removing the cap preserves both hydrolysis and DNA sens- ing while eliminating unwinding, placing the cap squarely between thenucleotidepocket andthe subunit interface; and (3) removing the entire C-terminus or the ZBD shifts the oligomeric state to higher- order species and abolishes DNA gating altogether. PPGG bridges the first and third states, showing no apo turnover, reduced hexam- ers, and weak unwinding. (I need to get this data: matched single- nucleotide hydrolysis and unwinding measurements before stating this three-class grouping as a definitive mechanism.)

In a replicating replisome, a loading or activation defect would strike the moment Pol γ encounters duplex DNA. On a primed tem- plate, Pol γ synthesizes across exposed ssDNA but stalls at the duplex junction unless Twinkle has already loaded and initiated unwinding (6). Our model therefore makes three testable predic- tions on a primed circular template: PPGG should reduce the frac- tion of templates acquiring a ring, Δtail should shorten the lag be- tween loading and initial strand separation, and ΔPrimase should shorten that lag most dramatically at low UTP. Measuring time-to- first-unwinding independently of translocation speed would test all three predictions.

In living cells, such delays could manifest at two key mtDNA transitions. Twinkle is required both to synthesize nascent D-loop strands and to extend full-length mtDNA (22), associating reversibly with the core termination-associated sequence (coreTAS) at the end of the D-loop (23). A defect at initial fork establishment would deplete both D-loop and full-length products, whereas a defect at coreTAS would cause nascent D-loop strands to accumulate while fewer forks advance past it. Twinkle also participates in clearing linear mtDNA fragments after double-strand breaks (24); a variant that slowsbothsynthesis andclearancewould reduceintact genomes while leaving short-amplicon qPCR signals deceptively unchanged. Because disease-associated TWNK variants cause replication paus- ing and mtDNA depletion (21), determining which cellular step our C-terminal elements govern remains an important next goal.

Finally, fork progression in vivo is shaped by replisome partners and mitochondrial nucleotide pools. Pol γ advances behind Twin- kle while mtSSB suppresses dissociation and reannealing (3, 25); if mtSSB relieves ZBD-mediated inhibition (10), the low-UTP gap between WT and ΔPrimase should narrow, even as the primase-like domain becomes increasingly necessary to retain DNA over kilo- base distances (16). Because Twinkle and Pol γ share overlapping nucleotidepools, fluctuationsindGTPaffect both enzymes, whereas UTP drives Twinkle without serving as a Pol γ substrate, offering a clean experimental handle to tune helicase activity independently in reconstituted replisomes (3, 26). In vivo, bulk pool measure- ments overstate free availability because most mitochondrial dGTP is sequestered by the NDUFA10 subunit of respiratory complex I (27), and free Mg2+, nucleotide competition, and product levels ul- timately dictate motor occupancy (28–30), a vulnerability shown by severe mtDNA depletion in RRM2B deficiency (31, 32).

Why might Twinkle use nucleotides this way? Twinkle hydrolyzed all eight nucleotides to some degree, yet con- verted only a subset into productive strand separation. While most replicative helicases are framed around ATP, the homologous T7 primase–helicase prefers dTTP over ATP, despite dTTP being \~40- fold less abundant in cells, using pocket-lining residues to enforce that selectivity (13), and ATP has recently been shown to be dis- pensable for both bacterial DNA replication and eukaryotic helicase

14

Nucleic Acids Research Urbano et al.

activity (26). An enzyme that is chemically permissive yet mechani- cally selective is therefore not anomalous, which raises the question of what physiological advantage such selectivity might confer.

One possibility is pool partitioning, decoupling the helicase from the polymerase’s fuel supply. Mitochondria lack a de novo dNTP synthesis pathway and rely on small, asymmetric salvage pools whose depletion alone causes mtDNA loss (29, 31, 32). A helicase capable of running on an rNTP such as UTP, which Pol γ cannot in- corporate, would separate the energetic cost of unwinding from the pool of building blocks required for DNA synthesis, echoing the T7 primase–helicase, whose primase consumes ATP and CTP while its helicase uses neither (13).

However, physiological fuel abundance sharply qualifies this hy- pothesis. In matched measurements from rat heart and skeletal mus- cle, mitochondrial UTP sits near the detection limit whereas ATP and GTP are present at millimolar concentrations (29); UTP is there- foreunlikelyto serveasan abundant invivo fuel in thosetissues, and we use it here primarily as a biochemical tool to drive Twinkle inde- pendently of Pol γ. Every resolved nucleotide in Table 1 displays a half-maximal unwinding concentration between 0.64 and 1.55 mM, above the reported matrix concentration of most nucleotides (29). Twinklewouldthusoperatewell below saturation, ina regimewhere unwinding rate responds directly to local fuel supply rather than be- ing buffered against it.

Similarly, the fastest fuel in vitro is not necessarily the most avail- able in vivo. Although dGTP drove the fastest initial unwinding in our assays, most mitochondrial dGTP is tightly bound to complex I via NDUFA10 and unavailable as free nucleotide (27), creating the widest gap between total and bioavailable pools for our top-ranked kinetic fuel. Because organelle-wide pool measurements average across a dynamic, continuously remodeling mitochondrial network, we cannot yet identify which nucleotide occupies Twinkle at an ac- tive fork in vivo; local free Mg2+, competitor nucleotides, and hy- drolysis products all shape the driving force (28–30). What our ex- periments firmly establishisan intrinsic propertyof theenzyme: the efficiency with which Twinkle converts hydrolysis into strand sepa- ration depends strongly on nucleotide identity. Testing whether that property regulates replication in a reconstituted replisome, by titrat- ing UTP against fixed dNTP pools (3, 26), will directly bridge this biochemical property to fork biology.

Limitations Several experimental boundaries qualify our conclusions. First, our unwinding assays used a short 20-bp fork with pre-exposed single- stranded arms in the absence of Pol γ and mtSSB; this distinction between rapid short-fork unwinding and sustained genome replica- tion is particularly critical for ΔPrimase. In addition, WT and ΔPri- mase were assayed in separate titrations without a zero-UTP control for ΔPrimase, and because ΔPrimase was already highly active at 62.5 µM UTP, our data cannot resolve its activation midpoint or es- tablish whether deleting the primase-like domain alters nucleotide affinity directly. Neither filter binding nor mass photometry proves that Twinkle encircled a specific strand, nor did we measure loading- to-unwinding lag times or initiation at a native mitochondrial origin. Second, ensemble kinetics and separated assays limit mechanis- tic resolution. As Singh et al. demonstrated, even a well-resolved concentration curve leaves hidden steps in the catalytic cycle, such as binding rates and bound-state dwell times, unconstrained without single-molecule turnover distributions (33). Because we measured unwinding and hydrolysis in separate reactions at 600 and 300 nM Twinkle monomer, our 45-min average hydrolysis rates cannot es- tablish the exact stoichiometry of nucleotides hydrolyzed per base pair unwound.

Third, two design limits apply across the entire study: each con- struct was purified from a single protein preparation, so replicate wells represent technical replicates rather than biological variation across independent preparations. Establishing exact effect sizes be-

tween constructs will therefore require independent preparations.

Fourth, construct hydrolysis was measured with ATP (n = 2 runs per construct) whereas construct unwinding was measured with UTP, so cross-activity comparisons span two different nucleotides; matched single-nucleotide measurements are needed to state a true hydrolysis-to-unwinding ratio for any construct. Among the lowest- activity constructs, the two hydrolysis runs differed by up to twofold, leaving their internal rank order unresolved. (I need to get this data: repeat ΔPrimase hydrolysis, since one replicate gave no detectable signal and the other a clear one, and measure construct hydrolysis in UTP so the coupling ratio can be stated directly.)

Finally, mass photometry measures surface-landing events rather than solution concentrations directly, making distributions sensitive to landing probabilities, nominal concentrations, calibration, and replicate count (Supplementary Table S8). We recorded apo ΔPri- mase at 50, 100 and 200 nM hexamer equivalents, with two record- ings at 50 nM and one at each of the other two, and we recorded apo Δcap across 25 to 200 nM in a single session with one recording per concentration. Subunit assignments for the larger ΔZBD and ΔCTT assemblies remain provisional.

CONCLUSIONS

Bulk phosphate-release assays predict neither the rate nor the extent of DNA unwinding by human Twinkle, in either direction. Instead, how much chemical turnover becomes productive strand separation is governed by two independent axes that we dissected separately: nucleotide identity and C-terminal motor architecture. Within the C-terminus, the ten-residue cap (K623–P632) is essential for con- verting hydrolysis into UTP-dependent unwinding, whereas the dis- tal tail (633–684) restrains unwinding and increases unproductive turnover. Removing the N-terminal primase-like domain likewise unleashes high unwinding activity at low UTP. Together with our assembly and fork-binding data, these findings suggest that Twinkle regulates replication initiation at two sequential gates: ring assem- bly and DNA capture govern how many templates acquire a heli- case, and the response of the loaded motor to nucleotide then deter- mines how many of those encounters launch a moving replication fork. Whether the primase-like domain also tunes nucleotide selec- tivity at that activation gate remains an open question.

MATERIALS AND METHODS

DNA substrates

For the unwinding and hydrolysis assays, we used a model DNA fork containing a 20-base-pair (bp) duplex and two single-stranded arms (Figure 1). The top strand (Top\_Unwind\_T, 5′-TTTTTTTTT TTTTTTTTTTTTTTTTTTTTTCTTACGGTACCTGAATGCAG- 3′) carried a 30-nucleotide (nt) poly(dT) arm, and the bottom strand (Bottom\_Unwind\_T, 5′-CTGCATTCAGGTACCGTAAGGCTAG TCATGCATCGATCGCATGCTAGCATCGATAGCATG-3′) car- ried a 40-nt arm of mixed sequence. Cyanine 5 (Cy5) and Black HoleQuencher 2 (BHQ2) onopposingstrands allowed us to monitor strand separation continuously via the increase in Cy5 fluorescence. For double-filter DNA binding assays, we used fork DNA, single-stranded DNA (ssDNA), and blunt double-stranded DNA (dsDNA). The labeled strand of the fork carried the sequence of Top\_Unwind\_T, whereas the ssDNA substrate carried the sequence of Bottom\_Unwind\_T. We labeled all binding substrates at the 5′ end with 32P (Supplementary Figure S6).

Twinkle constructs, expression, and purification

We number residues according to the 684-residue human Twinkle sequence (UniProt Q96RR1). Wild-type Twinkle (WT) comprised residues 32–684, and the C-terminal truncation (ΔCTT) removed residues 623–684. To separate the two parts of this region, we deleted residues 623–632 (Δcap) or residues 633–684 (Δtail). The double substitution P631G/P632G (PPGG) retained the full cap,

15

Nucleic Acids Research Urbano et al.

while the zinc-binding domain deletion (ΔZBD) comprised residues 171–684 (Figure 1 and Supplementary Table S1). (I need to add this information: exact residue boundaries for ΔPrimase and the defini- tion of ΔPP, which appears in the ATP hydrolysis dataset.)

We expressed each construct as a small ubiquitin-like modifier (SUMO) fusion in Escherichia coli BL21(DE3) using the Cham- pion pET SUMO vector. We grew fresh transformants overnight in lysogeny broth containing 1% glucose and used 20 ml of that cul- ture to inoculate 6 l of CircleGrow broth (40 g/l, MP Biomedicals, Santa Ana, CA, USA, catalog no. 3000152). At an optical density of approximately 1.8, we induced expression with 0.5 mM isopropyl β-D-1-thiogalactopyranoside (IPTG).

We lysed the cells by freeze–thaw treatment, lysozyme digestion and sonication. We clarified the lysate at 30,000 × g for 1 h at 4 °C and brought the supernatant to 32% ammonium sulfate saturation. After centrifugation at 30,000 × g for 30 min, we resuspended the pellet and dialyzed it against 50 mM Tris-HCl, 600 mM NaCl, 20 mM imidazole, and 10% glycerol.

We purified the fusion proteins by immobilized metal affin- ity chromatography, cleaved them with ubiquitin-like protease 1 (ULP1) to remove the SUMO tag and fractionated them by hydrox- yapatite chromatography. We dialyzed the fractions against 50 mM Tris-HCl, 300 mM NaCl, 5 mM dithiothreitol (DTT), and 10% glyc- erol prior to heparin chromatography. We determined protein con- centrations by the Bradford assay and report monomer equivalents throughout unless hexamer equivalents are specified for mass pho- tometry (Supplementary Figure S1).

Fluorescence assay for DNA unwinding

Unless otherwise indicated, we measured unwinding in reactions containing 600 nM Twinkle, 50 nM fork DNA, 500 nM trap oligonu- cleotide, 50 mM Tris-HCl (pH 7.5), 50 mM potassium glutamate, 0.1 mg/ml bovine serum albumin (BSA) and 10 mM MgCl2, at 37 °C. Because spontaneous reannealing competes with strand separa- tion, we included a trap oligonucleotide complementary to the dis- placed strand. To select the trap concentration, we titrated 16–1000 nM trap and fitted the fraction unwound at 107 min to Y = Bmax ⋅ x / (K + x), wherex is thetrap concentration(SupplementaryFigureS2). This fit yielded Bmax = 0.166 ± 0.005 and K = 32 ± 4 nM, reach- ing 90% and 95% of Bmax at 284 and 599 nM trap, respectively; we therefore selected 500 nM trap for all standard assays.

We titrated each of the eight nucleotides in twofold steps from 62.5 µM to 8 mM (recorded as 62 µM for the lowest concentration in the analysis tables), and we used the same dilution series to compare constructs with UTP. We took the endpoint for each replicate as the last observed fraction unwound (approximately 105 min), retaining the absolute fraction unwound for each series.

We fitted each time course to Equation 1, where A is the ampli- tude, k is the observed rate constant, and t is the reaction time (Sup- plementary Figure S3), giving an initial slope of Ak:

ð = ð´(1 − ð−ðð¡) (1)

Because A and k could not be resolved separately for traces that remained nearly linear over the observation period, we compared initial slopes (Ak) across nucleotides.

In a separate protein titration at 4 mM UTP, we assayed WT, ΔZBD, andΔCTT, determining initial rates by linear regression over 0, 10, and 20 min for each replicate and recording the fraction un- wound at 60 min. We fitted the mean response at each protein con- centration x to Equation 2 (Supplementary Figures S8 and S21; Sup- plementary Table S7):

ð = ðmax ð¥ð¾ + ð¥ (2)

Nucleotide hydrolysis We measured inorganic phosphate (Pi) release in reactions contain- ing 300 nM Twinkle, 50 nM fork DNA, 0–2 mM nucleotide, 50 mM Tris-HCl (pH 7.4), 50 mM potassium glutamate, 5 mM DTT, and 10 mM MgCl2. We quantified Pi usingmalachitegreenagainst a0–100 µM KH2PO4 standard curve and fitted blank-corrected absorbance at 620 nm by linear regression through the origin (Supplementary Figure S4). For each replicate, we subtracted the absorbance change in the matched no-nucleotide control from the change between 0 and 45 min, then divided by the standard curve slope and by 45 min to obtain the mean rate of Pi release (µM Pi min-1). Negative values after background subtraction were retained.

For construct ATP hydrolysis, wemeasured each construct in two independent runs (1 mM ATP, 600 nM Twinkle monomer, with or without 15 nM fork DNA, 10 µL, 15 min). We separated substrate from product and quantified both by densitometry. For the first run, the two available no-enzyme control fractions were averaged sep- arately for each DNA condition; for the second run, we used the control pair recorded in rows 12 and 13 of the analysis workbook. We subtracted the corresponding control fraction and multiplied the difference by the 10,000 pmol ATP supplied per reaction, retaining signed differences in the source data while reporting negative differ- ences as zero in endpoint plots. To compare constructs relative to WT, each run was normalized to WT in the matching DNA condi- tion before averaging; Table 3 reports means ± SD, and Figure 10 reports means ± SE.

Nucleotide concentration dependence

We fitted unwinding endpoints and initial rates as functions of nu- cleotide concentration S to the Hill equation (Equation 3) by un- weighted nonlinear least squares across all individual measurements from 62.5 µM to 8 mM, where Top and Bottom are the fitted asymp- totes, h is the Hill coefficient, and K1/2 is the midpoint:

ð = Bottom + (Top − Bottom) ð¾ 1/2 ℎðℎ

\+ ðℎ (3)

For CTP and dCTP, we display the mean across concentra- tions. Because nucleotide concentration approaches the 10 mM to- tal MgCl2 concentration at 8 mM, changes in free Mg2+ and high- nucleotide inhibition may contribute to departures from the Hill curves; accordingly, we treat these fitted parameters as descriptive estimates.

To compare nucleotide usage across assays, we expressed the fit- ted upper unwinding rate per Twinkle monomer by multiplying the fraction of fork unwound per minute by the fork-to-enzyme ratio (50/600) and dividing by 60 to obtain s-1. For hydrolysis, we di- vided the fitted upper hydrolysis rate (µM min-1) by 0.300 µM Twin- kle monomer and by 60. Dividing each per-monomer rate by its correspondinginitial-rate ent nucleotide usage index or (Mhydrolysis -1 s-1). These K1/2 (inM) indices yielded are normalized an appar-

to total monomer and serve as descriptive ratios of fitted parame- ters rather than measurements of catalytic efficiency or nucleotide cost per base pair (Supplementary Tables S9 and S10). Nucleotides with resolved unwinding responses were plotted in separate rNTP and dNTP panels, retaining hydrolysis point estimates while report- ing parameter uncertainties and fit limits separately (Supplementary Figure S19).

For the UTP construct comparison, the WT UTP titration from the eight-nucleotide series served as the common reference (Figures 2–4 and Table 1). We retained the separate WT control from the construct series in the source data because the laboratory notebook indicates a difference in assay concentration; consequently, cross- seriesendpoint comparisonsremain descriptive pending verification of which samples were affected. Responses for Δtail, PPGG, and ΔZBD over 62.5 µM to 8 mM UTP were fitted to Equation 4 (fixing

16

Nucleic Acids Research Urbano et al.

the lower asymptote at zero and h = 1), whereas Δcap and ΔCTT are shown as their means across the tested range:

ð = Top ð¾1/2 ð

\+ ð (4) We report absolute fractions unwound in the main text and ratios relative to the mean WT UTP endpoint at matching doses in the sup- plement.

In a separate UTP titration of the isolated helicase domain (ΔPri- mase), we divided the fluorescence change from the first reading by the measured maximum fluorescence (250,117 relative fluorescence units) and report the fraction unwound at 102 min 45 s. For Supple- mentary Figure S22, initial rates for both ΔPrimase and WT (using WT traces from the eight-nucleotide titration fitted to the Hill equa- tion with Bottom = 0) were estimated by linear regression with a free intercept over the first 20 min of each trace. Individual ΔPrimase measurements were fitted by unweighted least squares to Y = AS / (K + S + qS2) over 0.0625–8 mM UTP and to Y = AS / (K + S) over 0.0625–0.5 mM, where A scales the response, K is a concentration parameter, and q captures the downturn at high UTP. All 22 mea- surements, including one well with a negative fluorescence change (J7), were retained; Figure 4J and Supplementary Figure S22C dis- play the 0–500 µM region beginning at the lowest measured dose (62.5 µM), and sensitivity to excluding J7 is reported in Supplemen- tary Table S11.

For hydrolysis, we fitted Equation 5 and classified a fit as un- constrained ceeded the estimate:

whenever the standard error (SE) of K1/2 equaled or ex-

ð = ðmax ð

ð¾1/2 + ð (5) For UTP, we used the fit to unnormalized rates. For CTP and dTTP, fitted K1/2 reached the 20 mM upper bound, so we used straight lines to describe those responses and a constant for dCTP (Figure 5). These concentration scales describe assay responses rather thanequilibrium nucleotideaffinities. Wecomparedobserved rates at 2 mM without subtracting a fitted lower asymptote (Supple- mentary FigureS5), report absoluteunwinding endpointsat 62.5µM and 2 mM alongside the highest observed mean initial rates, and av- eraged the nine hydrolysis measurements at 0.5, 1, and 2 mM per nucleotide to reduce replicate scatter near the upper end of the titra- tion.

Double-filter DNA binding assay We prepared a separate 2× mixture for each DNA substrate and com- bined it with an equal volume of protein dilution to give final re- actions containing 1 nM labeled DNA, 50 mM Tris-HCl (pH 7.4), 50 mM potassium glutamate, 5 mM DTT, 0.01% NP-40, and 0.1 mg/ml BSA. Figure 6 displays the 0–400 nM Twinkle range, while the PPGG fork titration included additional measurements at 750– 3000 nM.

We captured protein–DNA complexes on nitrocellulose and free DNA on nylon, quantified both by phosphorimaging and expressed the result as the fraction bound, NC/(NC + NY), using background- corrected signals. After subtracting the zero-protein baseline for each titration and retaining signed responses, we fitted the curves to Equation6, whereS is theTwinkle monomer concentration, Bmax is the fitted amplitude, and Kd,app is the half-amplitude concentration:

ð = ðµmax ðℎ

ð¾d,app ℎ+ ðℎ (6) When saturation was unresolved, we used constant or linear fits anddid not assignanaffinity. Theprimary analysisincludedall valid titrations; for a sensitivity analysis, we selected up to three complete titrations per construct and substrate with the smallest root-mean- square deviation (RMSD) from the median at each concentration (Supplementary Figure S7 and Supplementary Table S2b).

Mass photometry

We recorded apo distributions for WT, PPGG, Δtail, ΔZBD, and ΔCTT at nominal concentrations of 25, 50, 100, and 200 nM hex- amer equivalents in the measurement drop (Supplementary Figure S9), aswell as Δcap andΔPrimase acrossthesame rangeandK623A at 50 nM hexamer equivalents (monomer concentrations recorded for WT and PPGG were divided by six). For the ligand series, WT, Δtail, ΔZBD, and ΔCTT were compared at 50 nM hexamer equiv- alents in the presence of 1 mM UTP, 600 nM fork DNA, or both (Supplementary Figures S11 and S14).

We classified events as binding or unbinding by contrast sign us- ing absolute calibrated masses. We excluded events within 8 pixels of the edge of the 150 × 58 pixel field or within 5 pixels of another event, retained binding events ≥ 60 kDa and unbinding events be- tween 60 and 200 kDa, subtracted unbinding from binding counts in each mass interval, and set negative counts to zero.

Mass calibration and recording selection

For each apo recording, we fitted a multiplicative mass correction to the oligomer peaks by nonnegative least squares using 4-kDa bins, Poisson weights, Gaussian peaks with standard deviation σ = 8 + 0.035m (m and σ in kDa), and a background component at 48 kDa. We divided each mass by the fitted correction and by the subunit mass to express the distributions in subunit equivalents, using sub- unit masses of 73.0 kDa (WT, PPGG, K623A), 68.0 kDa (Δtail), 58.7 kDa (ΔZBD), 67.9 kDa (ΔCTT), 71.9 kDa (Δcap), and 31.6 kDa (ΔPrimase).

For the concentration-series profiles in Figure 7A and Supple- mentary Figure S10, recordings required at least 150 net events above 100 kDa; we scanned 161 scale factors from 0.77 to 1.09 and required the best alternative scale \> 0.06 from the optimum to increase the weighted residual sum of squares by at least 10, then smoothed distributions with a Gaussian kernel (0.06 subunit per bin, σ = 1.2 bins). For the apo summaries in Figure 7B,C and Supple- mentary Tables S2a and S6, we also required instrument sharpness ≥ 4. While WT, PPGG, and Δtail required a resolved mass scale per recording, ΔZBD and ΔCTT oligomer peaks did not uniquely determine the scale and therefore used the median Δtail scale from the same session; this selection retained 44 of 57 apo recordings and 27 of 28 ligand recordings.

We counted particles within ±0.5 subunit of each integer for WT, PPGG andΔtail. For ΔZBD andΔCTT, welocated thelarger peakin the smoothed histogram and searched for the smaller peak between 0.38 and 0.62 times its position, marking half the larger peak po- sition as inferred when unresolved (Supplementary Table S6). For apo ΔPrimase, events were counted in fixed windows of 5.5–6.5 and 11.5–12.5 times the monomer mass (31.6 kDa), subtracting unbind- ing events within each window and normalizing by net counts ≥ 60 kDa; this fixed twelve-subunit window differs from the peak-based higher-mass class used for ΔZBD and ΔCTT. Representative cali- brated profiles and peak positions are shown in Figure 7A and 7D. For Δcap, K623A, and ΔPrimase, instrument calibration and the same six-subunit window were used, and concentration trends were fitted nM) when by bounded at least three linear concentrations regression against were logavailable. 2(concentration/25 For 50 nM apo replicate overlays, we used common instrument calibration, re- tained recordings with ≥ 150 net events above 100 kDa, removed identical exports, excluded one ΔZBD set with conflicting 25 and 50 nM labels pending confirmation, and kept the separate Δtail II series unpooled in the source data because its construct identity re- mains uncertain.

For ligand distributions in Supplementary Figure S11A–E, we applied a common calibration factor equal to the mean fitted scale of WT recordings with UTP from the same session against indepen- dently calibrated 50 nM apo controls. Because apo and ligand runs were not matched by day, we compared distributions qualitatively

17

Nucleic Acids Research Urbano et al.

without assigning ligand-dependent stabilization energies. For Sup- plementary Figure S20, we analyzed 39 event exports and seven ad- ditional calibrated instrument recordings (retaining events ≥ 8 pix- els from edges and ≥ 5 pixels from the nearest neighbor, excluding blanks and DNA-only controls, subtracting unbinding counts up to 200 kDa in 5kDa bins, normalizing over 60–2,000 kDa, andsmooth- ing with a 15 kDa Gaussian kernel). For the additional traces in Fig- ure 7A and Supplementary Figures S10 and S11F–H, apparent mass was divided by monomer mass (73.0 kDa for WT and PPGG; 31.6 kDa for ΔPrimase) and converted from percent per 5 kDa to percent per apparent subunit using the instrument calibration.

Sequence conservation Weused a profile hidden Markov model (HMM) (11) to identifySF4 helicase regions in InterPro entry IPR007694 (E ≤ 10-5), retaining 21,029 regions spanning match states 55 and 62 (corresponding to human F621 and F628). Phenylalanine, tryptophan, and tyrosine were scored as aromatic residues, and proline frequencies at F628 + 3 and F628 + 4 were compared across organism groups with equal weight per sequence (without redundancy correction).

For a separate alignment of Twinkle orthologs, we retained the longest UniProt entry per species, aligned sequences with Clustal Omega in the Bioconductor msa package, mapped columns to hu- man Twinkle, and built a neighbor-joining tree from amino acid distances (100 bootstrap replicates, non-animal outgroup). We as- signed clades using taxizedb and NCBI taxonomy according to the ordered rules in the sequence-analysis repository. Of 122 orthologs, 111 spanned human residues615–635. We excluded gapsfrom iden- tity counts and flagged sequences covering less than half of a scored region. ConSurf provided independent conservation grades from 150 sequences, and we computed Spearman rank correlations be- tween distance to the nucleotide and either sequence identity or Con- Surf grade across F621–P632.

Structural modeling and analysis of nucleotide contacts WegeneratedDNA-freehexamericmodelsof humanTwinklebound to GTP–Mg, guanosine diphosphate(GDP)–AlF4–Mg or GDP + Pi– MgwithAlphaFold3(12) acrossfour runsper condition(fivemodels per run, six nucleotide pockets per model). We verified construct sequences and ligand chemistry, excluded protein–DNA contacts shorter than 1.8 Å when screening DNA-containing predictions, and analyzed DNA-free models separately.

We superimposed the motor domain of each cis subunit onto chain A of the GTP reference model (run 1, model 0) using 220 Cα atoms from residues 360–610 (excluding residues 415–423, 441– 449, 513–518, and 604–610), with local heavy-atom RMSDs allow- ing symmetry-equivalent assignments. We measured the shortest heavy-atom distancesbetween eacharomatic ring and thenucleotide base, and between each cap side chain and the nucleotide (exclud- ing Mg, AlF4 and free Pi), and averaged them across pockets within models and models within runs before calculating means and SEs across runs.

For contact analysis, we extracted the ligand, Mg, and residues within 10 Å from the two adjacent subunits, assigned bond orders with Open Babel, verified the molecular formula, and identified contacts using the Protein–Ligand Interaction Profiler (PLIP) 3.0.1 via BindView 0.4.0. Aromatic ring geometry was measured inde- pendently from ring-centroid separation, interplanar angle between least-squares planes, and lateral centroid displacement. PDB entries 8E2L, 7T8B, and 7T8C were analyzed identically, using the ATP- bound Lates calcarifer E325Q structure (8E2L) as the experimen- tal reference for pocket geometry (5), with the constant 120-residue numbering offset verified bysequence alignment (E325 corresponds to human E445). We modeled five alanine variants (K623A, L626A, F628A, F621A/F628A and F617A/F621A/F628A) in four or five runs each and normalized their differences from WT in interface confidence, pLDDT, backbone RMSD and contact frequency by the

between-run SD of the WT predictions (Supplementary Figure S15).

Statistical analysis We used one protein preparation per construct. We measured each condition in the eight-nucleotide unwinding and hydrolysis assays in three technical replicates, and the UTP construct series used three replicates per concentration unless otherwise indicated. DNA bind- ing and mass photometry comprised one to five titrations or record- ings per condition (Supplementary Table S2a), with each mass pho- tometry recording representing an independent measurement drop. For pooled phosphate-release comparisons against zero, we used a two-sided one-sample t-test on the nine measurements at 0.5, 1, and 2 omitted mM. We error calculated bars for means single and observations. SEs (SD/√n) We across took replicates fit SEs from and

the square roots of the diagonal entries of the parameter covariance matrix. Pooled Pi release is reported as mean and 95% confidence interval (CI).

Software and data resources We performed nonlinear curve fitting (scipy.optimize.curve\_fit) and nonnegative least squares in SciPy and plotted the figures in R and Python (anal- ysis code and source files are listed in Data availability; Supplementary Figure S19 uses the unnormalized fits in Kinetic\_fit\_parameters\_all.csv, with point-by-point calcula- tions in the Nucleotide usage worksheet). We accessed se- quences, protein families, structures, conservation grades and taxonomy in 2026 from UniProt (https://www.uniprot.org), InterPro (https://www.ebi.ac.uk/interpro), the Pro- tein Data Bank (https://www.rcsb.org), ConSurf (https://consurf.tau.ac.il), and the NCBI Taxonomy database (https://www.ncbi.nlm.nih.gov/taxonomy).

DATA AVAILABILITY

(Ineedtoaddthisinformation: repositorylinksandaccessiondetails for analysis code and source data files.)

SUPPLEMENTARY DATA

We provide Supplementary Figures S1–S31 and Supplementary Ta- bles S1–S11 with this manuscript.

ACKNOWLEDGEMENTS

(I need to add this information: acknowledgements.)

FUNDING

(I need to add this information: funding statement and grant num- bers.)

CONFLICT OF INTEREST STATEMENT

None declared.

USE OF ARTIFICIAL INTELLIGENCE (AI) TOOLS

We used Claude (Anthropic) for coding assistance and QuillBot for grammar editing. The authors verified every reported measurement, derived value, and figure and take full responsibility for the content of this manuscript.

REFERENCES

1\. Spelbrink,J.N., Li,F.Y., Tiranti,V. et al. (2001) Human mito- chondrial DNA deletions associated with mutations in the gene encoding Twinkle, a phage T7 gene 4-like protein localized in mitochondria. Nat. Genet., 28, 223–231. doi:10.1038/90058.

2\. Korhonen,J.A., Gaspari,M. and Falkenberg,M. (2003) Twinkle has 5′→3′ DNA helicase activity and is specifically stimulated by mitochondrial single-stranded DNA-binding protein. J. Biol.

18

Nucleic Acids Research Urbano et al.

Chem., 278, 48627–48632. doi:10.1074/jbc.M306981200.

3\. Korhonen,J.A., Pham,X.H., Pellegrini,M. and Falkenberg,M. (2004) Reconstitution of a minimal mtDNA replisome in vitro. EMBO J., 23, 2423–2429. doi:10.1038/sj.emboj.7600257.

4\. Riccio,A.A., Bouvette,J., Perera,L. et al. (2022) Structural insight and characterization of human Twinkle helicase in mitochondrial disease. Proc. Natl Acad. Sci. USA, 119, e2207459119. doi:10.1073/pnas.2207459119.

5\. Li,Z., Kaur,P., Lo,C.Y., Chopra,N., Smith,J., Wang,H. and Gao,Y. (2022) Structural and dynamic basis of DNA capture and translocation by mitochondrial Twinkle helicase. Nucleic Acids Res., 50, 11965–11978. doi:10.1093/nar/gkac1089.

6\. Jemt,E., Farge,G., Bäckström,S., Holmlund,T., Gustafsson,C.M. and Falkenberg,M. (2011) The mitochondrial DNA helicase Twinkle can assemble on a closed circular template and support initiation of DNA synthesis. Nucleic Acids Res., 39, 9238–9249. doi:10.1093/nar/gkr653.

7\. Sen,D., Nandakumar,D., Tang,G.Q. and Patel,S.S. (2012) Hu- man mitochondrial DNA helicase Twinkle is both an unwinding and annealing helicase. J. Biol. Chem., 287, 14545–14556. doi:10.1074/jbc.M111.309468.

8\. Sun,B., Johnson,D.S., Patel,G., Smith,B.Y., Pandey,M., Pa- tel,S.S. and Wang,M.D. (2011) ATP-induced helicase slippage reveals highly coordinated subunits. Nature, 478, 132–135. doi:10.1038/nature10409.

9\. Matsushima,Y., Farr,C.L., Fan,L. and Kaguni,L.S. (2008) Physiological and biochemical defects in carboxyl-terminal mutants of mitochondrial DNA helicase. J. Biol. Chem., 283, 23964–23971. doi:10.1074/jbc.M803674200.

10\. Plaza-G A,I., Ortiz-Rodríguez,M., Buchanan,S.P. et al. (2025) Autoregulation of the real-time kinetics of the human mi- tochondrial replicative helicase. Nat. Commun., 16, 5460. doi:10.1038/s41467-025-60289-0.

11\. Eddy,S.R. (2011) Accelerated profile HMM searches. PLoS Comput. Biol., 7, e1002195. doi:10.1371/journal.pcbi.1002195.

12\. Abramson,J., Adler,J., Dunger,J. et al. (2024) Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature, 630, 493–500. doi:10.1038/s41586-024-07487-w.

13\. Lee,S.J. and Richardson,C.C. (2010) Molecular basis for recognition of nucleoside triphosphate by gene 4 helicase of bacteriophage T7. J. Biol. Chem., 285, 31462–31471. doi:10.1074/jbc.m110.156067.

14\. Singh,A., Johnson,L.C., Baruch-Torres,N., Yin,Y.W. and Pa- tel,S.S. (2026) Human mitochondrial helicase Twinkle has RNA binding, annealing, and strand-exchange activities. Nucleic Acids Res., 54, gkag008. doi:10.1093/nar/gkag008.

15\. Farge,G., Holmlund,T., Khvorostova,J., Rofougaran,R., Hofer,A. and Falkenberg,M. (2008) The N-terminal do- main of Twinkle contributes to single-stranded DNA binding and DNA helicase activities. Nucleic Acids Res., 36, 393–403. doi:10.1093/nar/gkm1025.

16\. Johnson,L.C., Singh,A. and Patel,S.S. (2023) The N-terminal domain of human mitochondrial helicase Twinkle has DNA- binding activity crucial for supporting processive DNA synthesis by polymerase γ. J. Biol. Chem., 299, 102797. doi:10.1016/j.jbc.2022.102797.

17\. Fernández-Millán,P., Lázaro,M., Cansız-Arda,Ş. et al. (2015) The hexameric structure of the human mitochondrial replica- tive helicase Twinkle. Nucleic Acids Res., 43, 4284–4295. doi:10.1093/nar/gkv189.

18\. Gao,Y., Cui,Y., Fox,T. et al. (2019) Structures and operat- ing principles of the replisome. Science, 363, eaav7003. doi:10.1126/science.aav7003.

19\. Itsathitphaisarn,O., Wing,R.A., Eliason,W.K., Wang,J. and Steitz,T.A. (2012) The hexameric helicase DnaB adopts a non- planar conformation during translocation. Cell, 151, 267–277. doi:10.1016/j.cell.2012.09.014.

20\. Meagher,M., Epling,L.B. and Enemark,E.J. (2019) DNA translocation mechanism of the MCM complex and impli- cations for replication initiation. Nat. Commun., 10, 3117. doi:10.1038/s41467-019-11074-3.

21\. Goffart,S., Cooper,H.M., Tyynismaa,H., Wanrooij,S., Suo- malainen,A. and Spelbrink,J.N. (2009) Twinkle mutations associated with autosomal dominant progressive external ophthalmoplegia lead to impaired helicase function and in vivo mtDNA replication stalling. Hum. Mol. Genet., 18, 328–340. doi:10.1093/hmg/ddn359.

22\. Milenkovic,D., Matic,S., Kühl,I. et al. (2013) TWINKLE is an essential mitochondrial helicase required for synthesis of nascent D-loop strands and complete mtDNA replication. Hum. Mol. Genet., 22, 1983–1993. doi:10.1093/hmg/ddt051.

23\. Jemt,E., Persson,Ö., Shi,Y. et al. (2015) Regulation of DNA replication at the end of the mitochondrial D-loop involves the helicase TWINKLE and a conserved sequence element. Nucleic Acids Res., 43, 9262–9275. doi:10.1093/nar/gkv804.

24\. Peeva,V., Blei,D., Trombly,G. et al. (2018) Linear mitochon- drial DNA is rapidly degraded by components of the replication machinery. Nat. Commun., 9, 1727. doi:10.1038/s41467-018- 04131-w.

25\. Wang,H.Y., Lee,Y.Y., Chien,P.J. et al. (2025) Single-molecule fluorescence reveals the DNA unwinding mechanism of mitochondrial helicase Twinkle and its interplay with single- stranded DNA-binding proteins. Nucleic Acids Res., 53, gkaf803. doi:10.1093/nar/gkaf803.

26\. Spinks,R.R., Lakic,A., Kelso,C. et al. (2026) ATP is dispensable for E. coli DNA replication and eukaryotic helicase activity. Nat. Commun., 17, 5358. doi:10.1038/s41467-026-73893-5.

27\. Molina-Granada,D., González-Vioque,E., Dibley,M.G. et al. (2022) Most mitochondrial dGTP is tightly bound to respira- tory complex I through the NDUFA10 subunit. Commun. Biol., 5, 620. doi:10.1038/s42003-022-03568-6.

28\. Guynn,R.W. and Veech,R.L. (1973) The equilibrium constants of the adenosine triphosphate hydrolysis and the adenosine triphosphate-citrate lyase reactions. J. Biol. Chem., 248, 6966–6972. PMID: 4355193.

19

Nucleic Acids Research Urbano et al.

29\. Wheeler,L.J. and Mathews,C.K. (2011) Nucleoside triphosphate pool asymmetry in mammalian mitochondria. J. Biol. Chem., 286, 16992–16996. doi:10.1074/jbc.m111.236968.

30\. Veech,R.L., Lawson,J.W., Cornell,N.W. and Krebs,H.A. (1979) Cytosolic phosphorylation potential. J. Biol. Chem., 254, 6538–6547. PMID: 36399.

31\. Bourdon,A., Minai,L., Serre,V. et al. (2007) Mutation of RRM2B, encoding p53-controlled ribonucleotide reductase (p53R2), causes severe mitochondrial DNA depletion. Nat. Genet., 39, 776–780. doi:10.1038/ng2040.

32\. Awoyomi,O.F., Gorospe,C.M., Das,B. et al. (2025) RRM2B deficiency causes dATP and dGTP depletion through enhanced degradation and slower synthesis. Proc. Natl Acad. Sci. USA, 122, e2503531122. doi:10.1073/pnas.2503531122.

33\. Singh,D., Robin,T., Urbakh,M. and Reuveni,S. (2025) High- order Michaelis-Menten equations allow inference of hidden ki- netic paramet