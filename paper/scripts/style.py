"""One look for every figure in the paper: sizes, type, colors, helpers. Nucleotides carry hue; constructs carry the color of the domain they change."""
import sys; from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl; mpl.use("Agg"); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D; from matplotlib.patches import Rectangle, FancyBboxPatch, PathPatch, Circle, Ellipse, Polygon; from matplotlib.path import Path as MP
ROOT = Path(__file__).resolve().parents[2]; DATA = ROOT/"inputs/paper_archive/Data"; OUT = ROOT/"paper/figures"; OUT.mkdir(parents=True, exist_ok=True)
INK, SUB, GRID, WTREF = "#192D3C", "#5C6B77", "none", "#A3AEB7"   # GRID is transparent: no panel grids anywhere (asked for 26 Dec 2026)
RULE = "#D7DEE3"   # for a deliberate separator or reference band, which is not a grid
tint = lambda c, t: mpl.colors.to_hex(np.array(mpl.colors.to_rgb(c))*(1-t)+t); dark = lambda c, t=.35: mpl.colors.to_hex(np.array(mpl.colors.to_rgb(c))*(1-t))
NT = ["ATP", "dATP", "GTP", "dGTP", "UTP", "dTTP", "CTP", "dCTP"]; PAIRS = [("ATP", "dATP"), ("GTP", "dGTP"), ("UTP", "dTTP"), ("CTP", "dCTP")]
C = {k: tint(["#1266AF", "#008569", "#BC4507", "#855597"][i//2], .45 if i % 2 else 0) for i, k in enumerate(NT)}
DOM = dict(ZBD="#77B6C8", RPD="#45778D", linker="#CAD4E0", helicase="#F5DF92", cap="#96B218", tail="#E48A7A")
CON = ["WT", "Δtail", "PPGG", "ΔPP", "Δcap", "ΔCTT", "ΔZBD", "ΔPrimase"]
C.update({"WT": "#25394B", "Δtail": "#D9705B", "PPGG": "#A9BF3F", "ΔPP": "#C9B037", "Δcap": "#6E8710", "ΔCTT": "#A3304F", "ΔZBD": "#5AA9D6", "ΔPrimase": "#0F6F9A", "K623A": "#7A7A7A"})
MK = {"WT": "o", "Δtail": "s", "PPGG": "^", "ΔPP": "<", "Δcap": "v", "ΔCTT": "P", "ΔZBD": "D", "ΔPrimase": "h", "K623A": "X"}
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.linewidth": .6, "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK, "xtick.major.size": 2.4, "ytick.major.size": 2.4, "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.pad": 2, "ytick.major.pad": 2, "axes.labelpad": 2.5, "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none", "pdf.fonttype": 42, "lines.solid_capstyle": "round", "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic", "mathtext.bf": "Liberation Sans:bold"})
MM = 1/25.4
class Fig:
    """Figure laid out in millimetres from the top-left corner."""
    def __init__(s, w, h): s.w, s.h = w, h; s.f = plt.figure(figsize=(w*MM, h*MM))
    def ax(s, x, y, w, h, **k): return s.f.add_axes([x/s.w, 1-(y+h)/s.h, w/s.w, h/s.h], **k)
    def text(s, x, y, t, **k): return s.f.text(x/s.w, 1-y/s.h, t, **{**dict(va="baseline"), **k})
    def letter(s, x, y, l): s.text(x, y, l, fontsize=9, fontweight="bold")
    def head(s, x, y, l, t, c=INK): s.letter(x, y, l); s.text(x+4.6, y, t, fontsize=7.6, fontweight="bold", color=c)
    def save(s, name, dpi=600):
        for e in ("svg", "pdf", "png"): s.f.savefig(OUT/f"{name}.{e}", dpi=dpi)
        p = OUT/f"{name}.svg"; p.write_text(p.read_text().replace("'Liberation Sans'", "Arial, Helvetica, 'Liberation Sans'")); plt.close(s.f); print(name)
sem = lambda v: np.std(v, ddof=1)/np.sqrt(len(v)) if len(v) > 1 else np.nan
def shades(c, n):
    """solid replicate shades of one color: dark, mid, light"""
    return [dark(c, .38), tint(c, .28), tint(c, .55), tint(c, .1)][:max(n, 1)]
def series(ax, x, y, c, open_=False, mk="o", ms=3.4, raw=True):
    """replicates as small faint dots, mean +/- SE on top"""
    d = pd.DataFrame(dict(x=x, y=y)); g = d.groupby("x").y
    for i, z in d.groupby(d.groupby("x").cumcount()): ax.plot(z.x, z.y, ls="", marker="o", ms=2.3, mfc="white" if open_ else shades(c, 4)[i % 4], mec=shades(c, 4)[i % 4], mew=.55 if open_ else 0, zorder=3.5, clip_on=False)
    ax.errorbar(g.mean().index, g.mean(), yerr=g.agg(sem).fillna(0), ls="", marker=mk, ms=ms, mfc="white" if open_ else c, mec=c, mew=.8, ecolor=c, elinewidth=.8, capsize=1.6, capthick=.7, zorder=4, clip_on=False)
def dose_axis(ax, lab=True, ticks=(0, 2, 4, 6, 8), hi=8):
    """plain linear concentration axis from zero"""
    ax.set_xlim(-hi*.04, hi*1.04); ax.set_xticks(list(ticks), [f"{t:g}" for t in ticks])
    if not lab: ax.set_xticklabels([])
def strip(ax, vals, colors, labels, se=True, w=.62, horiz=True):
    """thin bars with every replicate shown"""
    for i, (v, c) in enumerate(zip(vals, colors)):
        ax.barh(i, np.mean(v), w, color=tint(c, .12), lw=0, zorder=2); ax.errorbar(np.mean(v), i, xerr=sem(v), color=dark(c), lw=.8, capsize=1.7, capthick=.7, zorder=4); ax.scatter(v, i+np.linspace(-.19, .19, len(v)), s=9, fc=shades(c, len(v)), ec="white", lw=.45, zorder=5, clip_on=False)
    ax.set_yticks(range(len(vals)), labels); ax.set_ylim(len(vals)-.4, -.6); ax.tick_params(axis="y", length=0); ax.grid(axis="x", color=GRID, lw=.5, zorder=0); ax.set_axisbelow(True)
SEG = [("ZBD", 32, 171), ("RPD", 171, 361), ("linker", 361, 385), ("helicase", 385, 623), ("cap", 623, 633), ("tail", 633, 685)]
LOST = {"WT": [], "Δtail": [(633, 685)], "PPGG": [], "ΔPP": [], "Δcap": [(623, 633)], "ΔCTT": [(623, 685)], "ΔZBD": [(32, 171)], "ΔPrimase": [(32, 385)]}
def glyph(ax, k, x0=0, y0=0, w=1., h=1., lw=.35, capmin=26):
    """mini domain map; the cap is widened so it stays visible"""
    seg = [(n, a, b, max(b-a, capmin) if n == "cap" else b-a) for n, a, b in SEG]; T = sum(s[3] for s in seg); x = x0
    for n, a, b, l in seg:
        lost = any(p <= a and b <= q for p, q in LOST[k]); W = l/T*w; ax.add_patch(Rectangle((x, y0), W, h, fc="white" if lost else DOM[n], ec=INK if not lost else SUB, lw=lw, ls=(0, (2, 1.5)) if lost else "-", zorder=3 if not lost else 2, clip_on=False)); 
        if n == "cap" and k in ("PPGG", "ΔPP"): ax.plot([x+W*.7]*2, [y0-h*.35, y0+h*1.35], color=INK, lw=1., zorder=5, clip_on=False)
        x += W
