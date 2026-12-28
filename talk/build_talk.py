#!/usr/bin/env python3
"""A 20-minute version of the talk, with animations. Keeps your slides, their art and their notes; nothing is deleted.
Slides not in the short talk are moved to the back and hidden, so they stay available as backup.
Usage: build_talk.py [in.pptx] [out.pptx]"""
import sys, copy; from pathlib import Path
import pptx; from pptx.util import Inches as I, Pt; from pptx.dml.color import RGBColor as RGB
from pptx.enum.shapes import MSO_SHAPE; from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.oxml.ns import qn; from lxml import etree
sys.path.insert(0, str(Path(__file__).parent)); from anim import Anim, transition
HERE = Path(__file__).resolve().parent; FIG = HERE/"figures"
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE/"twinkle_talk_source.pptx"; OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE/"twinkle_talk_20min.pptx"
NAVY, WHITE, ICE, SKY, GREEN, CORAL = "141B41", "FFFFFF", "CFD6E5", "8ECAE6", "96E5BF", "E48A7A"
TITLE_F, BODY_F = "Open Sauce Bold", "Arial"
prs = pptx.Presentation(str(SRC)); W, H = prs.slide_width, prs.slide_height; S = list(prs.slides)
BLANK = next(l for l in prs.slide_layouts if l.name == "Blank")
def rgb(h): return RGB.from_string(h)
def bg(sl, color=NAVY):
    cs = sl._element.find(qn("p:cSld")); b = etree.SubElement(cs, qn("p:bg")); p = etree.SubElement(b, qn("p:bgPr")); f = etree.SubElement(p, qn("a:solidFill")); c = etree.SubElement(f, qn("a:srgbClr")); c.set("val", color)
    etree.SubElement(p, qn("a:effectLst")); cs.remove(b); cs.insert(0, b)
def tb(sl, x, y, w, h, text, size=18, color=WHITE, font=BODY_F, bold=False, align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP, space=1.0, italic=False):
    s = sl.shapes.add_textbox(I(x), I(y), I(w), I(h)); f = s.text_frame; f.word_wrap = True; f.vertical_anchor = anchor; f.margin_left = f.margin_right = f.margin_top = f.margin_bottom = 0
    for i, line in enumerate(text.split("\n")):
        p = f.paragraphs[0] if i == 0 else f.add_paragraph(); p.alignment = align; p.line_spacing = space
        r = p.add_run(); r.text = line; r.font.size = Pt(size); r.font.bold = bold; r.font.italic = italic; r.font.name = font; r.font.color.rgb = rgb(color)
    return s
def card(sl, x, y, w, h, color=WHITE):
    s = sl.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, I(x), I(y), I(w), I(h)); s.adjustments[0] = .025; s.fill.solid(); s.fill.fore_color.rgb = rgb(color); s.line.fill.background(); s.shadow.inherit = False; return s
def pic(sl, path, x, y, w=None, h=None):
    p = sl.shapes.add_picture(str(path), I(x), I(y), I(w) if w else None, I(h) if h else None); return p
def slide(title, page, cite=None):
    sl = prs.slides.add_slide(BLANK); bg(sl)
    if title: tb(sl, .73, .5, 18.5, 1.1, title, 32, WHITE, TITLE_F, True, PP_ALIGN.CENTER, space=.95)
    tb(sl, 18.75, 10.55, .6, .42, str(page), 15, WHITE, BODY_F, align=PP_ALIGN.RIGHT)
    if cite: tb(sl, .78, 10.68, 17.7, .32, cite, 11, ICE)
    return sl
def notes(sl, text): sl.notes_slide.notes_text_frame.text = text
def fit(path, x, y, w, h):
    """box that keeps the image's aspect ratio"""
    from PIL import Image; iw, ih = Image.open(path).size; s = min(w/iw, h/ih); return x+(w-iw*s)/2, y+(h-ih*s)/2, iw*s, ih*s
def figure_slide(title, stem, page, take, cite=None, split=True):
    sl = slide(title, page, cite); c = card(sl, .73, 1.85, 18.54, 7.3)
    if split:
        a = pic(sl, FIG/f"{stem}_A.png", *fit(FIG/f"{stem}_A.png", 1.1, 2.1, 9.3, 6.8)); b = pic(sl, FIG/f"{stem}_B.png", *fit(FIG/f"{stem}_B.png", 10.1, 2.1, 8.8, 6.8)); parts = [a, b]
    else: parts = [pic(sl, FIG/f"{stem}.png", *fit(FIG/f"{stem}.png", 1.1, 2.1, 17.8, 6.8))]
    t = tb(sl, .73, 9.4, 18.5, .9, take, 20, SKY, TITLE_F, True, PP_ALIGN.CENTER)
    A = Anim(sl); [A.step([p.shape_id], "fade", 450) for p in parts]; A.step([t.shape_id], "wipe", 500); A.write(); transition(sl, "fade"); return sl, parts, t
def bullets(sl, x, y, w, rows, size=19, gap=.92, color=WHITE, mark=SKY):
    out = []
    for i, (head, body) in enumerate(rows):
        yy = y+i*gap*(1.9 if body else 1.0); d = sl.shapes.add_shape(MSO_SHAPE.OVAL, I(x), I(yy+.12), I(.22), I(.22)); d.fill.solid(); d.fill.fore_color.rgb = rgb(mark); d.line.fill.background(); d.shadow.inherit = False
        t = tb(sl, x+.5, yy, w-.5, gap*1.6, head+("\n"+body if body else ""), size, color, TITLE_F if body else BODY_F, bool(body))
        if body:
            for p in t.text_frame.paragraphs[1:]:
                for r in p.runs: r.font.size = Pt(size-3); r.font.bold = False; r.font.name = BODY_F; r.font.color.rgb = rgb(ICE)
        out.append((d, t))
    return out
# ---------------------------------------------------------------- the 20-minute order
KEEP = [1, 30, 34, 44, 62, 65, 67, 71, 83, None, None, None, 123, None, None, None, None, 139, None, None, None, 145]
NEW = {}; page = {}
def P(i): return i+1
order = []; n_new = 0
for i, k in enumerate(KEEP): pass
# build the new slides in the order they appear
def new_slides():
    out = {}
    s, parts, t = figure_slide("Twinkle unwinds DNA with some nucleotides and not others", "T1_nucleotides", 10,
        "UTP is the best fuel. Cytosine gives no unwinding at any concentration, in either sugar series.",
        "600 nM Twinkle monomer, 50 nM fork, 37 °C, 45 min. Small symbols are replicates; large symbols are mean ± SE.")
    notes(s, "[9:00] Eight nucleotides, same assay, same enzyme.\n\nUTP saturates first and highest. ATP, GTP and the deoxy pair are behind it and still climbing at 4 mM. dTTP is weak but real.\n\nCTP and dCTP sit on the no-nucleotide baseline at every concentration. That is not slow unwinding. That is none.\n\nRight panel: extent and speed do not rank the same way either. dGTP is the fastest and middling in extent."); out["T1"] = s
    s, parts, t = figure_slide("Hydrolysis accepts every nucleotide, including the ones that do not unwind", "T2_hydrolysis", 11,
        "Chemistry is permissive. Selection happens after hydrolysis.",
        "Phosphate release at 0.5–2 mM pooled, mean and 95% CI; unwinding rate from the same reactions, mean ± SE.")
    notes(s, "[11:00] Same reaction, phosphate readout.\n\nEvery nucleotide is hydrolyzed, cytosine included, and CTP is near the top.\n\nRight: plot one against the other. CTP hydrolyzes and does not unwind. dGTP is the fastest unwinder from middling hydrolysis.\n\nSo nothing is rejected at the chemistry step. Whatever selects, selects downstream."); out["T2"] = s
    s = slide("Hydrolysis is permissive. Unwinding is not.", 12); transition(s, "push")
    r = bullets(s, 1.5, 3.1, 17, [("Every nucleotide is hydrolyzed", "including CTP and dCTP, which unwind nothing"), ("The two activities rank the eight nucleotides differently", "so one does not predict the other"), ("Hydrolysis saturates well below unwinding", "the productive step lies after the chemistry")], 24, 1.05)
    A = Anim(s); [A.step([d.shape_id, t.shape_id], "fly", 450, "left") for d, t in r]; A.write()
    notes(s, "[12:30] One line: the enzyme finishes the chemistry on fuels that never move DNA.\n\nSay the caveat out loud: hydrolysis was measured to 2 mM and unwinding to 8 mM, so the saturation comparison is bounded by the lower titration.\n\nNext question: which part of the protein performs the step after hydrolysis?"); out["M1"] = s
    s, parts, t = figure_slide("The cap and the distal tail have opposite effects on unwinding", "T3_constructs", 14,
        "Removing the tail raises unwinding above WT. Removing the cap removes the UTP response.",
        "UTP titration, 600 nM monomer. Curves are Hill fits with a floor; n_H is the Hill coefficient ± fit SE.")
    notes(s, "[14:30] Same assay, same fuel, different protein.\n\nΔtail, which removes only the disordered tail, is the highest curve on the plot: plateau 72 ± 4 % against 44 % for WT, and it is cooperative, n_H 2.6.\n\nΔcap and ΔCTT, the two that lose F628, are flat. No dose response at all.\n\nΔZBD steps up between the two lowest doses and then stays flat, so I do not quote a K-half for it.\n\nCaveat: the WT Hill coefficient is loosely constrained, so I can say Δtail is cooperative, not that it is more cooperative than WT."); out["T3"] = s
    s, parts, t = figure_slide("The constructs that hydrolyze most unwind least", "T4_both_activities", 15,
        "ΔCTT hydrolyzes twice as much ATP as WT and unwinds nothing.",
        "ATP hydrolysis: 1 mM ATP, 15 min, 600 nM monomer, ± 15 nM fork DNA; two independent runs. Unwinding plateau from the UTP titration.")
    notes(s, "[16:00] Hydrolysis with fork DNA, per construct.\n\nΔCTT is at 1048 pmol, roughly twice wild type. Δcap is 127 % of WT. Both unwind nothing.\n\nΔtail is the mirror image: a third of WT hydrolysis and the highest unwinding.\n\nRight panel is the whole argument in one plot: the axis that matters for unwinding is not the hydrolysis axis.\n\nSay plainly: the prolines reduce both, they do not abolish either."); out["T4"] = s
    s, parts, t = figure_slide("The cap deletions still assemble, and they still bind DNA poorly", "T5_assembly_binding", 16,
        "The defect is not a failure to form a ring.",
        "Mass photometry, apo, 50 nM hexamer equivalents. Binding by fluorescence anisotropy with fork DNA.")
    notes(s, "[18:00] I expected ΔCTT to fall apart. It does not.\n\nΔCTT populates a species near eleven subunits; ΔZBD near thirteen. Neither goes below a hexamer.\n\nΔtail is largely monomeric in apo yet unwinds best, so the apo distribution does not predict unwinding either.\n\nBinding: only the full-length enzyme binds fork DNA appreciably. That is a real limit on how far I can push the coupling claim, and I will say so."); out["T5"] = s
    s = slide("Three phenotypes, one region", 17); transition(s, "push")
    rows = [("Lose the cap (Δcap, ΔCTT)", "hydrolysis at or above WT, no unwinding, larger-than-hexamer species"), ("Lose the tail (Δtail)", "less hydrolysis, more unwinding than WT, cooperative in UTP"), ("Lose the prolines (PPGG)", "both activities reduced, not abolished")]
    r = bullets(s, 1.5, 3.1, 17, rows, 24, 1.1)
    A = Anim(s); [A.step([d.shape_id, t.shape_id], "fly", 450, "left") for d, t in r]; A.write()
    notes(s, "[19:00] Three groups, and they separate inside ten residues.\n\nThe cap and the tail are adjacent in sequence and opposite in effect, which is the reason I think this is a local mechanism and not general destabilisation."); out["M2"] = s
    s = slide("F621 stacks on the base; F628 meets its edge and reaches the Walker A helix", 19, "AlphaFold3 models of human Twinkle and cryo-EM structure 8E2L (Lates calcarifer). Predictions, not experimental conformations.")
    c = card(s, .73, 1.85, 18.54, 7.5); p = pic(s, FIG/"Fig_pocket_main.png", *fit(FIG/"Fig_pocket_main.png", 1.0, 2.0, 18, 7.2))
    t = tb(s, .73, 9.5, 18.5, .7, "The two aromatics hold different geometries in every ligand state.", 20, SKY, TITLE_F, True, PP_ALIGN.CENTER)
    A = Anim(s); A.step([p.shape_id], "fade", 500); A.step([t.shape_id], "wipe", 500); A.write(); transition(s, "fade")
    notes(s, "[20:30] What the two aromatics do, from the structures.\n\nF621 lies flat on the base, 3.5 Å, 17°. F628 meets the edge at 6 Å and 57°, and it is the one inside the cap.\n\nK623 reaches D613 of the neighbouring subunit in the predictions and D611 in the experimental structure.\n\nTwo honest limits: R601 overlaps the base in the predictions, so I do not interpret its contacts; and the predicted ring is flat where the experimental ring is a staircase."); out["POCKET"] = s
    s = slide("A gate at the exit of the motor", 20, "Steps 1 and 3 are a working model; they were not observed directly. Hydrolysis measured with ATP, unwinding with UTP.")
    c = card(s, .73, 1.75, 18.54, 7.75); p = pic(s, FIG/"Fig8_model.png", *fit(FIG/"Fig8_model.png", 1.0, 1.9, 18, 7.45))
    k1 = tb(s, .9, 9.75, 5.8, .6, "Chemistry is open to every fuel", 18, SKY, TITLE_F, True, PP_ALIGN.CENTER)
    k2 = tb(s, 7.1, 9.75, 5.8, .6, "The cap decides what reaches the DNA", 18, SKY, TITLE_F, True, PP_ALIGN.CENTER)
    k3 = tb(s, 13.3, 9.75, 5.8, .6, "The tail limits how far it gets", 18, SKY, TITLE_F, True, PP_ALIGN.CENTER)
    A = Anim(s); A.step([p.shape_id], "fade", 600); [A.step([x.shape_id], "fly", 400, "up") for x in (k1, k2, k3)]; A.write(); transition(s, "fade")
    notes(s, "[21:30] Where I have ended up.\n\nOne branch point after hydrolysis. Three things bias it: fuel identity, the cap with F628, and the partners at the fork.\n\nThis is a model. The arrows for loading and translocation were not observed here."); out["MODEL"] = s
    s = slide("What is next", 21); transition(s, "push")
    rows = [("A no-UTP control for Δtail", "its floor is 17 % where WT is 3 %; that number needs its own control"), ("Hydrolysis titrations to 8 mM", "so both activities span the same range"), ("Does CTP inhibit UTP-driven unwinding?", "turns futile fuel from an inference into a measurement"), ("Molecular dynamics of the pocket, five nucleotide states", "systems are built and validated; production needs a GPU and is not run yet")]
    r = bullets(s, 1.4, 2.9, 17.2, rows, 22, 1.05)
    A = Anim(s); [A.step([d.shape_id, t.shape_id], "fly", 420, "left") for d, t in r]; A.write()
    notes(s, "[22:30] Four experiments, in the order I would do them.\n\nThe simulations are set up: five matched systems, 522,000 atoms each, same protein coordinates, only the nucleotide differs. Nothing has been produced yet, so there are no simulation results in this talk."); out["NEXT"] = s
    return out
N = new_slides(); PLAN = [(1, None), (30, None), (34, None), (44, None), (62, None), (65, None), (67, None), (71, None), (83, None), (None, "T1"), (None, "T2"), (None, "M1"), (123, None), (None, "T3"), (None, "T4"), (None, "T5"), (None, "M2"), (139, None), (None, "POCKET"), (None, "MODEL"), (None, "NEXT"), (145, None)]
lst = prs.slides._sldIdLst; ids = {id(s._element): e for s, e in zip(list(prs.slides), list(lst))}; by_e = {id(e): s for s, e in zip(list(prs.slides), list(lst))}
front = []
DARK = {65: "CFD6E5"}
for num, key in PLAN:
    sl = S[num-1] if num else N[key]; front.append(ids[id(sl._element)]); sl._element.set("show", "1")
    if num in DARK:
        for sh in sl.shapes:
            if sh.has_text_frame:
                for pp in sh.text_frame.paragraphs:
                    for r in pp.runs:
                        try: c = str(r.font.color.rgb)
                        except Exception: continue
                        if sum(int(c[i:i+2], 16) for i in (0, 2, 4))/3 < 110: r.font.color.rgb = rgb(DARK[num])
rest = [e for e in list(lst) if e not in front]
for e in list(lst): lst.remove(e)
for e in front+rest: lst.append(e)
used = {id(e) for e in front}
for e in rest: by_e[id(e)]._element.set("show", "0")
def auto_anim(sl, steps=3):
    """kept slides have no animation of their own: bring in their content left to right, in up to `steps` clicks"""
    if sl._element.find(qn("p:timing")) is not None: return
    body = [sh for sh in sl.shapes if not (sh.has_text_frame and sh.text_frame.text.strip().isdigit()) and sh.height < H*.95]
    body = [sh for sh in body if not (sh.top is not None and sh.top > I(10.4))]
    ttl = min(body, key=lambda s: s.top) if body else None; body = [s for s in body if s is not ttl and (s.top or 0) > I(1.3)]
    if len(body) < 2: return
    body.sort(key=lambda s: ((s.left or 0)//I(1.5), s.top or 0)); k = max(1, -(-len(body)//steps)); A = Anim(sl)
    for j in range(0, len(body), k): A.step([s.shape_id for s in body[j:j+k]], "fade", 400, stagger=60 if k > 6 else 120)
    A.write()
for i, e in enumerate(front):      # page numbers and a fade on every slide of the short talk
    sl = by_e[id(e)]
    if sl._element.find(qn("p:transition")) is None: transition(sl, "fade")
    auto_anim(sl)
    for sh in sl.shapes:
        if sh.has_text_frame and sh.text_frame.text.strip().isdigit() and sh.width < I(1.2) and sh.top > I(9.8):
            for p in sh.text_frame.paragraphs:
                for r in p.runs: r.text = str(i+1) if r.text.strip() else r.text
prs.save(str(OUT)); print(OUT, len(front), "slides in the talk,", len(rest), "hidden backup")
