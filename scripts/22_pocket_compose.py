#!/usr/bin/env python3
"""Assemble pocket figures: ray-traced panels + live vector text. Exports SVG, PDF and 600-dpi PNG (178 mm = NAR double column)."""
import json, sys, re
from pathlib import Path
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt, pandas as pd
from matplotlib.patches import Rectangle, Circle
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); from config.project import *
PN, OUT = ROOT/"figures/pocket/panels", ROOT/"figures/pocket"
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "svg.fonttype": "none", "pdf.fonttype": 42, "font.size": 7, "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic", "mathtext.bf": "Liberation Sans:bold", "mathtext.default": "rm"})
INK, SUB, CAPT, TRT, WAT = "#192D3C", "#5A6873", "#6B8210", "#857C68", "#A5832B"
PK = pd.read_csv(ROOT/"analysis/validation/pockets.csv")
TITLE = {"GTP": ("GTP", "AlphaFold3 model, human"), "ATP": ("ATP", "cryo-EM 8E2L, $\\it{Lates}$, 3.5 Å"), "UTP": ("UTP", "AlphaFold3 model, human"), "CTP": ("CTP", "AlphaFold3 model, human"), "GTPalt": ("GTP", "AlphaFold3 model 0, human"), "dGTP": ("dGTP", "modelled: GTP pocket without 2′-OH")}

# label: (x, y, ha) in panel fractions; leader runs from the label to the projected atom
CAP = {"K623": (.17, .815, "right"), "L626": (.415, .725, "right"), "F621": (.385, .672, "right"), "F628": (.87, .585, "left"), "D613": (.03, .585, "left"), "R609": (.385, .35, "left"), "K607": (.50, .05, "left"), "K421": (.80, .325, "left"), "Mg": (.86, .43, "left")}
PHOS = {"T422": (.565, .872, "left"), "Mg": (.215, .605, "right"), "K421": (.20, .47, "right"), "E445": (.735, .60, "left"), "R609": (.90, .47, "left"), "K607": (.63, .15, "right")}
T = lambda x, y: (.5+(x-.5)*.944, .5+(y-.5)*.944-.044)      # label positions were set on a slightly tighter camera
CAP = {k: (*T(x, y), ha) for k, (x, y, ha) in CAP.items()} | {"P631": (.865, .80, "left"), "P632": (.90, .95, "left")}
CAP_ATP = {"P631": (.885, .815, "left"), "P632": (.725, .955, "left")}
PP = {"F621": (.155, .385, "right"), "F628": (.375, .325, "right"), "P631": (.715, .535, "left"), "P632": (.865, .74, "left"), "E620": (.455, .635, "center"), "P618": (.80, .375, "left")}
TRANS = ("K607", "R609", "D613")

def text(ax, x, y, s, **k): return ax.text(x, y, s, transform=ax.transAxes, **{**dict(va="center", color=INK, fontsize=6.6), **k})

def panel(fig, W, H, x, y, w, view, tag, over=None, dist=None):
    j = json.load(open(PN/f"{view}_{tag}.json")); h = w/j["aspect"]
    ax = fig.add_axes([x/W, y/H, w/W, h/H]); ax.imshow(plt.imread(PN/f"{view}_{tag}.png"), extent=(0, 1, 0, 1), aspect="auto", interpolation="lanczos"); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    lab = {**{"cap": CAP, "phos": PHOS, "pp": PP}[view], **(CAP_ATP if view == "cap" and tag == "ATP" else {}), **(over or {})}
    for k, v in lab.items():
        if v is None: continue
        X, Y, ha = v; a = j["anchors"][k]
        s = "Mg$^{2{+}}$" if k == "Mg" else (k+"′" if k in TRANS else k)
        if tag == "ATP": s = {"E445": "Q445", "P632": "I632", "E620": "D620"}.get(k, s)      # residues that differ in 8E2L
        col = CAPT if k in ("K623", "L626", "F621", "F628", "P631", "P632") else TRT if k in TRANS else INK
        t = text(ax, X, Y, s, ha=ha, color=col, fontweight="bold" if k in ("F621", "F628", "K623", "P631", "P632") else "normal")
        bb = t.get_window_extent(fig.canvas.get_renderer()).transformed(ax.transAxes.inverted())
        # start the leader at the point of the text box closest to the atom, with a small gap, so it never crosses the text
        sx = min(max(a[0], bb.x0), bb.x1); sy = min(max(a[1], bb.y0), bb.y1); dx, dy = a[0]-sx, a[1]-sy; L = (dx*dx+dy*dy)**.5
        if L > .035 and 0 < a[1] < 1: ax.plot([sx+dx/L*.012, a[0]-dx/L*.004], [sy+dy/L*.012, a[1]-dy/L*.004], color=col, lw=.55, solid_capstyle="round", clip_on=False)
    for k, (dx, dy, ha) in (dist or {}).items():
        m = j["measured"][k]; text(ax, m["xy"][0]+dx, m["xy"][1]+dy, f"{m['d']:.1f} Å", ha=ha, fontsize=6, color=INK)
    return ax, j, h

def head(fig, W, H, x, y, letter, tag, sub=None):
    n, s = TITLE[tag]; s = sub or s; fig.text(x/W, y/H, letter, fontsize=10, fontweight="bold", color=INK, va="baseline"); t = fig.text((x+5)/W, y/H, n, fontsize=8, fontweight="bold", color=COLORS[tag.replace("alt", "")], va="baseline")
    x1 = t.get_window_extent(fig.canvas.get_renderer()).x1/fig.dpi*25.4; fig.text((x1+1.6)/W, y/H, s, fontsize=6.6, color=SUB, va="baseline")

def geom(ax, j):
    r = PK[(PK.model == j["model"]) & (PK.cis == j["cis"])].iloc[0]
    text(ax, .5, -.035, f"F621–base {r.F621_centroid:.1f} Å, {r.F621_angle:.0f}°    F628–base {r.F628_centroid:.1f} Å, {r.F628_angle:.0f}°", ha="center", fontsize=6.2, color=SUB)

def save(fig, name):
    for e in ("svg", "pdf", "png"): fig.savefig(OUT/f"{name}.{e}", dpi=600)      # an absolute name overrides OUT
    p = OUT/f"{name}.svg"; p.write_text(p.read_text().replace("'Liberation Sans'", "Arial, Helvetica, 'Liberation Sans'")); plt.close(fig)

def key(fig, W, H, x, y, rows):
    ax = fig.add_axes([x/W, y/H, 50/W, (len(rows)*4.1)/H]); ax.set_xlim(0, 50); ax.set_ylim(len(rows)*4.1, 0); ax.axis("off")
    for i, (c, s, kind) in enumerate(rows):
        yy = i*4.1+2
        ax.add_patch(Circle((2, yy), 1.2, fc=c, ec="none") if kind == "o" else Rectangle((.3, yy-1.2), 3.4, 2.4, fc=c, ec="none")); ax.text(5.6, yy, s, va="center", fontsize=6.6, color=INK)

def main_fig(paper=False):
    X = 66 if paper else 0; W, H, w = 178, 130+X, 62.5; fig = plt.figure(figsize=(W/25.4, H/25.4), facecolor="white")
    x1, x2 = 48.5, 114.5; ph = w/1.12; y1, y2 = H-5-ph-1.5, 2.5+X
    hj = json.load(open(PN/"hexamer.json")); s = 45; ax = fig.add_axes([0/W, (H-7.5-s)/H, s/W, s/H]); ax.imshow(plt.imread(PN/"hexamer.png"), extent=(0, 1, 0, 1), interpolation="lanczos"); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    px, py = hj["pocket"]; b = 25/hj["height_A"]; ax.add_patch(Rectangle((px-b/2, py-b/2), b, b, fill=False, ec=INK, lw=.9)); fig.text(1.5/W, (H-4.2)/H, "A", fontsize=10, fontweight="bold", color=INK); fig.text(6.5/W, (H-4.2)/H, "Hexamer", fontsize=8, fontweight="bold", color=INK); fig.text(20/W, (H-4.2)/H, "motor face", fontsize=6.6, color=SUB)
    L = {"L626": (.43, .660, "right")}; over = {"D613": (*T(.03, .425), "left")}
    a, j, _ = panel(fig, W, H, x1, y1, w, "cap", "GTP", over=L, dist={"K623-D613": (.025, 0, "left")}); geom(a, j); text(a, .505 if j["model"] == "8E2L" else .555, .90, "Cap", color=CAPT, fontweight="bold")
    a, j, _ = panel(fig, W, H, x2, y1, w, "cap", "ATP", over={**over, "L626": (.402, .680, "right")}, dist={"K623-D613": (-.02, .045, "right")}); geom(a, j); text(a, .505 if j["model"] == "8E2L" else .555, .90, "Cap", color=CAPT, fontweight="bold")
    d = {"K421-Pi": (0, -.04, "center"), "R609-Pg": (-.01, -.065, "center")}
    a, j, _ = panel(fig, W, H, x1, y2, w, "phos", "GTP", dist=d); text(a, .27, .075, "Walker A", color=WAT, ha="center")
    a, j, _ = panel(fig, W, H, x2, y2, w, "phos", "ATP", dist=d); text(a, .27, .075, "Walker A", color=WAT, ha="center")
    head(fig, W, H, x1, H-4.2, "B", "GTP"); head(fig, W, H, x2, H-4.2, "C", "ATP"); head(fig, W, H, x1, y2+ph+1.6, "D", "GTP"); head(fig, W, H, x2, y2+ph+1.6, "E", "ATP")
    key(fig, W, H, 3, 14+X, [(REGION_COLORS["ZBD"], "ZBD (32–170)", "r"), (REGION_COLORS["RPD"], "Primase-like domain (171–360)", "r"), (REGION_COLORS["linker"], "Linker (361–384)", "r"), (REGION_COLORS["helicase"], "Helicase domain (385–622)", "r"), (REGION_COLORS["cap"], "Cap (623–632) and F621", "r"), ("#CFC8B8", "Adjacent ($\\it{trans}$) subunit (′)", "r"), (COLORS["GTP"], "GTP", "o"), (COLORS["ATP"], "ATP", "o"), ("#4A4A4A", "Mg$^{2{+}}$", "o")])
    if paper: pro_row(fig, W, H, "FGH")
    save(fig, ROOT/"paper/figures/Fig7_pocket" if paper else "Fig_pocket_main")

def ntp_fig():
    W, H, w = 178, 171, 84; fig = plt.figure(figsize=(W/25.4, H/25.4), facecolor="white"); ph = w/1.12; xs, ys = (3, 92), (H-6-ph-1, 5)
    for i, t in enumerate(("ATP", "UTP", "CTP", "dGTP")):
        x, y = xs[i % 2], ys[i//2]; o = {"D613": (*T(.05, .43), "left")} if t == "ATP" else {}
        a, j, _ = panel(fig, W, H, x, y, w, "cap", t, over=o, dist={"K623-D613": (-.02, .045, "right") if t == "ATP" else (.02, 0, "left")}); geom(a, j); head(fig, W, H, x, y+ph+1.4, "ABCD"[i], t); text(a, .505 if j["model"] == "8E2L" else .555, .90, "Cap", color=CAPT, fontweight="bold")
    save(fig, "Fig_pocket_nucleotides")

def pro_row(fig, W, H, letters):
    w = 57.6; ph = w/1.12
    spec = [("GTP", "AlphaFold3 model 3, human", {}, {"P631-P618": (.03, .005, "left"), "P631-E620": (0, -.032, "center")}),
            ("ATP", None, {"P631": (.80, .56, "left"), "P632": (.515, .745, "center"), "E620": (.42, .635, "right"), "P618": (.80, .355, "left"), "F628": (.36, .315, "right"), "F621": (.145, .39, "right")}, {"P631-P618": (.035, 0, "left")}),
            ("GTPalt", None, {"P631": (.39, .87, "right"), "P632": (.665, .955, "left"), "E620": (.42, .645, "right"), "F628": (.335, .315, "right"), "F621": (.125, .375, "right"), "P618": (.77, .39, "left")}, {})]
    for i, (t, sub, o, d) in enumerate(spec):
        x = 1+i*60; a, j, _ = panel(fig, W, H, x, 5, w, "pp", t, over=o, dist=d); m = j["measured"]; head(fig, W, H, x, 5+ph+1.6, letters[i], t, sub)
        text(a, .5, -.045, f"P631–P618 {m['P631-P618']['d']:.1f} Å    P631–{'D' if t == 'ATP' else 'E'}620 {m['P631-E620']['d']:.1f} Å", ha="center", fontsize=6.2, color=SUB)

def pro_fig():
    W, H = 178, 57.6/1.12+11.5; fig = plt.figure(figsize=(W/25.4, H/25.4), facecolor="white"); pro_row(fig, W, H, "ABC"); save(fig, "Fig_pocket_prolines")

if __name__ == "__main__":
    F = {"main": main_fig, "paper": lambda: main_fig(True), "nucleotides": ntp_fig, "prolines": pro_fig}
    for k in (sys.argv[1:] or F): F[k]()
