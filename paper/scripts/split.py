#!/usr/bin/env python3
"""Which part of the one paper goes to which of the two, and the prose that the split needs.

Paper 1 keeps the coupling story: the nucleotide series, the construct unwinding and hydrolysis,
the nucleotide pocket and the conservation of the cap. Paper 2 takes assembly and DNA gating:
mass photometry, fork binding, ring geometry and the loading model. Indices address the body
items of the two clean documents, paper/manuscript/TWINKLE_manuscript_reorganized_clean.docx and
TWINKLE_supplement_matched_clean.docx, as build_split.py reads them.

Nothing here invents a measurement: every sentence below is either carried over from the one paper
or states what one paper now takes from the other."""

r = lambda a, z: list(range(a, z + 1))

# ---------------------------------------------------------------- main document
# 0-13 front matter and introduction | 14-74 methods | 75-148 results | 149-201 discussion
# 202-209 back matter | 210-230 figure legends | 231-233 AI note and references head | 234-266 references
KEEP = {
 1: ([i for i in r(0, 43) if i != 17]                      # title, abstract, introduction, methods through concentration dependence
   + r(58, 66) + [68] + r(69, 74)  # conservation, structural modelling (less the ring-surface paragraph), statistics
   + [75] + r(76, 109)             # nucleotide series, construct unwinding and hydrolysis, Tables 1-3
   + r(123, 137) + r(143, 148)     # pocket geometry, Table 4, conservation, the cap-less prediction, the MD placeholder
   + [149] + r(150, 152) + r(154, 169) + r(187, 198) + [200, 201]
   + r(202, 210) + [211, 212, 213, 214, 215, 216, 217, 218, 219, 220, 223, 224, 227, 228]
   + r(231, 266)),
 2: (r(0, 11) + [14] + r(15, 22) + r(44, 57) + [62, 63, 64, 67] + r(69, 74)
   + [75] + r(110, 122) + r(138, 142)
   + [149, 153] + r(171, 186) + [194, 197, 199, 200, 201]
   + r(202, 210) + [221, 222, 225, 226, 229, 230]
   + r(231, 266)),
}
# old main figure and table number -> new one. Everything not listed is not in that paper.
FIG = {1: {1: 1, 2: 2, 3: 3, 4: 4, 5: 5, 7: 6, 9: 7}, 2: {6: 1, 8: 4, 10: 5}}
# supplementary figures that become main figures of that paper: old supplementary number -> new main number.
# They are cut from the supplement and their legend, images and cross-references follow them.
PROMOTE = {1: {}, 2: {17: 2, 7: 3}}
PROMOTE_AFTER = {1: None, 2: 222}      # the main item their legends are placed after (the first figure's legend)
TAB = {1: {1: 1, 2: 2, 3: 3, 4: 4}, 2: {}}

# ---------------------------------------------------------------- supplement
SFIG = {1: {1: 1, 2: 2, 3: 3, 4: 4, 5: 5, 8: 6, 9: 7, 10: 8, 22: 9, 23: 10, 24: 11, 25: 12, 26: 13, 27: 14, 28: 15, 29: 16},
        2: {1: 1, 6: 2, 11: 3, 12: 4, 13: 5, 14: 6, 15: 7, 16: 8, 18: 9, 19: 10, 20: 11, 21: 12}}
STAB = {1: {1: 1, 2: 2, 5: 3, 8: 4, 10: 5, 11: 6, 12: 7, 13: 8, 14: 9},
        2: {1: 1, 2: 2, 3: 3, 4: 4, 6: 5, 7: 6, 9: 7, 14: 8}}
SKEEP_FRONT = {1: [0, 1, 2, 3, 4, 5, 6, 7, 8, 10], 2: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]}   # paper 1 drops the assembly conventions

TITLE = {1: "Nucleotide hydrolysis does not predict DNA unwinding: the C-terminal cap and distal tail set the output of human Twinkle",
         2: "Ring assembly and fork capture gate the activation of human Twinkle"}
# the companion citation, appended to each reference list under the next free old number
COMPANION_N = 34
COMPANION = {1: ("Urbano,S., Putnam,C., Hart,C. et al. (2027) Ring assembly and fork capture gate the activation of "
                 "human Twinkle. Companion manuscript. [Journal, volume and pages to be supplied.]"),
             2: ("Urbano,S., Putnam,C., Hart,C. et al. (2027) Nucleotide hydrolysis does not predict DNA unwinding: the "
                 "C-terminal cap and distal tail set the output of human Twinkle. Companion manuscript. [Journal, volume "
                 "and pages to be supplied.]")}

# ---------------------------------------------------------------- replacement prose, by body index
# *italic* marks an italic run. Supplementary and figure numbers here are the OLD ones: the builder renumbers them.
REPLACE = {1: {}, 2: {}}
INSERT = {1: {}, 2: {}}            # after index -> [(template index whose style to copy, text), ...]

REPLACE[1][5] = (
 "Twinkle is the replicative helicase of human mitochondrial DNA (mtDNA). It unwinds the DNA duplex ahead of DNA "
 "polymerase \u03b3 (Pol \u03b3), which incorporates deoxyribonucleotides, whereas Twinkle itself hydrolyzes both "
 "ribonucleoside triphosphates (rNTPs) and deoxyribonucleoside triphosphates (dNTPs). Because hydrolysis and strand "
 "separation are not strictly coupled, we asked what determines how much nucleotide hydrolysis is converted into "
 "productive unwinding. Using a model DNA fork in vitro, we measured both activities across all four rNTPs and all "
 "four dNTPs, and we then held the nucleotide constant and mutated the C-terminus to pinpoint the elements that "
 "couple hydrolysis to unwinding. Nucleotide identity separated the two activities in opposite directions: Twinkle "
 "hydrolyzed cytidine triphosphate (CTP) without unwinding DNA, whereas deoxyguanosine triphosphate (dGTP) supported "
 "the fastest initial unwinding with hydrolysis at background, and uridine triphosphate (UTP) yielded the greatest "
 "overall extent of unwinding. Mutagenesis identified two C-terminal elements that govern this coupling: the cap, the "
 "ten ordered residues K623 to P632 that lie across the nucleotide pocket, and the distal tail, residues 633 to 684. "
 "Deleting the cap abolished detectable UTP-dependent unwinding while leaving ATP hydrolysis at or above the "
 "wild-type (WT) level, placing the defect in the conversion of hydrolysis into strand separation rather than in "
 "catalysis itself. Deleting the distal tail did the opposite, raising the fitted plateau from 44% of the fork in the "
 "WT nucleotide series to 72% in the construct series while lowering hydrolysis, and replacing the cap proline pair "
 "cut the plateau to 19%. The isolated helicase domain, from a single protein preparation, unwound 75% of the fork at "
 "the lowest UTP concentration tested, where WT unwound 3%, and became slower as UTP rose. AlphaFold3 modeling places "
 "F621 stacked on the nucleotide base and F628 against its edge, geometries that the ATP-bound structure 8E2L "
 "reproduces. A phosphate-release assay therefore reports neither the rate nor the extent of DNA unwinding, and both "
 "the fuel and the C-terminal architecture govern how efficiently human Twinkle converts chemical turnover into fork "
 "progression. A companion manuscript reports how the same constructs assemble and bind DNA (34).")

REPLACE[1][13] = (
 "We examined the two variables independently, testing the nucleotide series on wild-type (WT) Twinkle and the "
 "C-terminal constructs at a single nucleotide. A companion manuscript reports how the same constructs assemble into "
 "rings and engage fork DNA (34); here we ask what each nucleotide and each C-terminal element contribute to the "
 "conversion of hydrolysis into strand separation.")

REPLACE[1][201] = (
 "Bulk phosphate release predicts neither the rate nor the extent of DNA unwinding by human Twinkle, in either "
 "direction. How much chemical turnover becomes productive strand separation is governed instead by two variables "
 "that we examined separately: nucleotide identity and C-terminal motor architecture. Within the C-terminus, the "
 "ten-residue cap, K623 to P632, is required to convert hydrolysis into UTP-dependent unwinding, whereas the distal "
 "tail, residues 633 to 684, restrains unwinding and adds unproductive turnover. Removing the N-terminal primase-like "
 "domain likewise unleashes rapid unwinding at low UTP. The cap sits between the nucleotide pocket and the subunit "
 "interface: it stacks on the base through F621, meets its edge through F628, and reaches across the interface "
 "through K623, the three positions that the ortholog alignments conserve most strictly. Whether the same elements "
 "also set how many templates acquire a helicase is the subject of the companion manuscript (34).")

REPLACE[2][0] = TITLE[2]
REPLACE[2][5] = (
 "Human Twinkle, the replicative helicase of mitochondrial DNA (mtDNA), must assemble into a ring and capture a "
 "replication fork before it can separate strands. Whether its terminal regions act on those steps, and whether "
 "assembly limits how many templates acquire a helicase, is not established. Here we profile seven Twinkle constructs "
 "by mass photometry and double-filter DNA binding, and we relate the distributions to the ring geometry of predicted "
 "and experimental structures. Without added ligand, wild-type (WT) Twinkle and a construct lacking the distal tail "
 "(\u0394tail) populate the six-subunit window similarly, whereas substituting the two cap-edge prolines (PPGG) "
 "lowers that population and deleting the zinc-binding domain (\u0394ZBD) or the whole C-terminal region "
 "(\u0394CTT) moves roughly half of all particles into a class at twice the mass of the smaller peak. Ligands "
 "separate the constructs further: fork DNA and uridine triphosphate (UTP) each enrich WT particles near the hexamer, "
 "fork DNA collapses the \u0394tail hexamer fraction from 49% to 8%, and the isolated helicase domain, which barely "
 "populates the window on its own, shifts to a larger species in the presence of fork DNA. \u0394ZBD and \u0394CTT "
 "bind fork DNA poorly and show no measurable binding to single-stranded or blunt duplex DNA. Modeling shows that the "
 "two deletions remove little of the subunit interface and lie on opposite faces of the ring, and that the ring "
 "geometry constrains which larger assemblies a deletion could form. Read together with the activity phenotypes of "
 "the companion manuscript (34), these data place a gate of ring assembly and fork capture upstream of motor "
 "activation.")
REPLACE[2][6] = ("Keywords: Twinkle; mtDNA replication; mass photometry; ring assembly; DNA binding; helicase loading")

REPLACE[2][8] = (
 "Mitochondrial DNA (mtDNA) encodes core subunits of the respiratory chain. Three proteins are essential for its "
 "replication: the replicative helicase Twinkle, DNA polymerase \u03b3 (Pol \u03b3) and the mitochondrial "
 "single-stranded DNA-binding protein (mtSSB), which together support extended DNA synthesis in a minimal "
 "reconstituted replisome (1). Twinkle unwinds the DNA duplex 5\u2032 to 3\u2032 and is stimulated by mtSSB (2). "
 "Mutations in the gene encoding Twinkle (*TWNK*) cause mitochondrial disorders accompanied by mtDNA deletions or "
 "depletion (3).")
REPLACE[2][9] = (
 "Twinkle belongs to helicase superfamily 4 (SF4) and works as a ring. Structures of the human protein resolve "
 "hexamers and heptamers, and larger stacked species have been described by electron microscopy (4,5,16). A ring "
 "helicase must encircle one strand of its substrate before it can translocate, and Twinkle can encircle circular "
 "single-stranded DNA without added nucleotide and then support primer extension by Pol \u03b3 into a duplex once "
 "nucleotide is supplied (10). The N-terminal primase-like domain, which retains no primase activity in the human "
 "protein, contributes to DNA binding and to processive synthesis (6,7), and contacts between the zinc-binding "
 "domain (ZBD) and DNA induce pausing that mtSSB can relieve (13).")
REPLACE[2][10] = (
 "The C-terminal region has been studied mostly through activity. Mutating aromatic residues near the nucleotide "
 "pocket impairs hydrolysis and causes mtDNA depletion (12), and the companion manuscript shows that a ten-residue "
 "cap, K623 to P632, is required to convert hydrolysis into strand separation while the distal tail, residues 633 to "
 "684, restrains it (34). What is not established is whether these elements also act before the motor starts: "
 "whether they set how many rings form, and how many of those rings capture a fork. Assembly and loading are usually "
 "inferred from activity, yet an enzyme that cannot unwind may have failed at either step.")
REPLACE[2][11] = (
 "Here we separate those steps from catalysis. We profiled seven constructs by mass photometry, which counts single "
 "particles and reports their mass without a matrix or a label, in the absence of ligand and in the presence of fork "
 "DNA or UTP, and we measured equilibrium binding to fork DNA, single-stranded DNA and blunt duplex DNA by double-"
 "filter binding. We then asked what each deletion removes from the ring, using predicted and experimental structures "
 "to measure buried interface area and the rotation between adjacent subunits. The constructs, the preparations and "
 "the assays are those of the companion manuscript (34), so the two sets of observations describe the same proteins.")

INSERT[2][75] = [(111,
 "We profiled seven constructs: WT, PPGG, \u0394tail, \u0394cap, \u0394CTT, \u0394ZBD and the isolated helicase "
 "domain (\u0394Primase). Their boundaries are listed in Supplementary Table S1 and their purity is shown in "
 "Supplementary Figure S1. Their unwinding and hydrolysis phenotypes are reported in the companion manuscript (34); "
 "here we ask how each construct assembles and how it engages DNA.")]

REPLACE[2][153] = (
 "The companion manuscript sorts the same constructs into three activity classes (34): removing the distal tail "
 "preserves DNA-dependent hydrolysis while raising strand separation, removing the cap preserves hydrolysis and its "
 "response to DNA while removing the output, and removing the whole C-terminal region or the ZBD raises hydrolysis "
 "and abolishes its dependence on DNA. PPGG falls between the first and the last, with no detectable turnover without "
 "DNA and weak unwinding. The distributions and binding curves reported here give those classes a structural "
 "counterpart.")

INSERT[2][149] = [(110, "What assembly and binding add to the activity phenotypes")]

INSERT[2][199] = [(112,
 "We measured neither unwinding nor hydrolysis here. The activity phenotypes we refer to throughout are those of the "
 "companion manuscript (34), measured on the same protein preparations. We did not assay a separated higher-order "
 "fraction, so the association between oligomeric state and DNA-independent hydrolysis is a hypothesis rather than a "
 "demonstration, and no measurement here shows that DNA passes through the central channel of any particle.")]

REPLACE[2][201] = (
 "Twinkle constructs that differ in a few C-terminal residues differ in the particles they form and in the DNA they "
 "bind. The cap prolines lower the hexamer population and leave fork binding unsaturated; the distal tail is "
 "dispensable for assembly without ligand, yet its removal reverses how the distribution responds to fork DNA; and "
 "removing the ZBD or the whole C-terminal region moves roughly half of the population into species of about twice "
 "the mass, which bind fork DNA poorly and show no measurable binding to single-stranded or blunt duplex DNA. "
 "Modeling places those two deletions on opposite faces of the ring and shows that neither removes much of the "
 "subunit interface, so the larger species they favor need not be equivalent. Read with the activity phenotypes of "
 "the companion manuscript (34), these observations place a gate of ring assembly and fork capture upstream of motor "
 "activation: how many templates acquire a helicase is settled before the loaded ring determines whether unwinding "
 "begins.")

# ---------------------------------------------------------------- supplement front matter
SREPLACE = {1: {1: TITLE[1],
                2: "Supplementary Figures S1\u2013S16 and Supplementary Tables S1\u2013S9. Every label, axis and note is black; the figures keep the design colours of the main text."},
            2: {1: TITLE[2],
                2: "Supplementary Figures S1\u2013S12 and Supplementary Tables S1\u2013S8. Every label, axis and note is black; the figures keep the design colours of the main text."}}


# ---------------------------------------------------------------- literal patches, applied before renumbering
# (index, old text, new text). Numbers written here are the OLD ones: the builder renumbers them afterwards.
SUB = {1: [(107, "(Supplementary Table S7)", "(companion manuscript (34))"),
           (107, "in opposite directions (see below)", "in opposite directions (34)"),
           (195, "neither filter binding nor mass photometry establishes that Twinkle encircled a particular strand",
                 "no assay reported here or in the companion manuscript (34) establishes that Twinkle encircled a particular strand"),
           (22, " unless we specify hexamer equivalents for mass photometry", ""),
           (70, " Binding and mass photometry measurements comprised one to five titrations or recordings per condition (Supplementary Table S2). Each mass photometry recording represented a separate measurement drop.", ""),
           (71, "across replicate reactions, binding titrations or recordings", "across replicate reactions")],
       2: [(16, "For the unwinding and hydrolysis assays, we used a fork with a 20-base-pair (bp) duplex and two single-stranded arms (Figure 1).",
                "The fork substrate is the one used for unwinding and hydrolysis in the companion manuscript (34): a 20-base-pair (bp) duplex with two single-stranded arms."),
           (16, " Cyanine 5 (Cy5) and Black Hole Quencher 2 (BHQ2) on opposing strands allowed us to monitor strand separation by the increase in Cy5 fluorescence.", ""),
           (64, " We measured the shortest heavy-atom distances between each aromatic ring and the nucleotide base and between each cap side chain and the nucleotide, excluding Mg, AlF4 and free Pi.", ""),
           (67, " The \u0394cap hexamer was predicted with AlphaFold3 from the deletion sequence with six UTP or six GTP and six Mg2+, five models per job, and compared with wild-type predictions carrying the same ligands; pocket contacts use a 4.0 \u00c5 heavy-atom cutoff over all thirty sites of each job, and nucleotide exposure is the solvent-accessible area of the bound nucleotide as a percentage of the same nucleotide alone.", ""),
           (73, " The Nucleotide usage worksheet gives the calculation for each point.", ""),
           (111, "Because loss of unwinding could equally follow from a failure to form rings, we profiled",
                 "Because a construct that cannot unwind may have failed to form rings in the first place, we profiled"),
           (115, "more fork DNA than WT, we next tested", "more fork DNA than WT (34), we next tested"),
           (47, "equation 6", "equation 1"),
           (120, "in both titration series", "in both titration series (Supplementary Figure S7)"),
           (48, "(6)", "(1)"),
           (70, "We measured each condition in the eight-nucleotide unwinding and hydrolysis assays in three technical replicates. For the UTP construct series we used three replicates per concentration unless otherwise indicated. Binding",
                "Binding"),
           (70, " For the pooled phosphate-release comparisons against zero we used a two-sided one-sample t-test on the nine measurements at 0.5, 1 and 2 mM.", ""),
           (71, " For pooled Pi release, we report the mean and 95% confidence interval (CI).", ""),
           (19, "(Figure 1 and Supplementary Table S1)", "(Supplementary Table S1)"),
           (67, "assigned to the regions of Figure 1A", "assigned to the regions listed in Supplementary Table S1"),
           (73, " Supplementary Figure S25 uses the unnormalized fits in Kinetic_fit_parameters_all.csv.", ""),
           (178, "(Figures 4 and 6)", "(Figure 6; the plateaus are those of the companion manuscript (34))"),
           (179, "(Figure 7F,G)", "(34)"),
           (122, "Read together, hydrolysis, assembly and DNA binding sort the constructs into three classes.",
                  "Read together with the hydrolysis measurements of the companion manuscript (34), assembly and DNA binding sort the constructs into three classes."),
           (230, "ATP hydrolysis with fork DNA relative to WT (Table 3) and the UTP unwinding plateau (Table 2)",
                 "ATP hydrolysis with fork DNA relative to WT and the UTP unwinding plateau, both from the companion manuscript (34)")]}

# paragraphs already written with this paper's final numbers: the renumbering pass leaves them alone
REPLACE[1][204] = "We provide Supplementary Figures S1\u2013S16 and Supplementary Tables S1\u2013S9 with this manuscript."
REPLACE[2][204] = "We provide Supplementary Figures S1\u2013S12 and Supplementary Tables S1\u2013S8 with this manuscript."
FINAL = {1: {204}, 2: {204}}
SFINAL = {1: {2}, 2: {2}}

REPLACE[2][62] = "Structural modeling and ring geometry"
# index -> an index whose paragraph style it should take (a sentence that reads as a heading, and is one here)
RESTYLE = {1: {}, 2: {138: 110}}

REPLACE[2][121] = "Assembly, binding and the reported hydrolysis sort the constructs into three groups"
