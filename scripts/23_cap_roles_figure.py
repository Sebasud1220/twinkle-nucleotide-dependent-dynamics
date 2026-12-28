#!/usr/bin/env python3
"""Residue roles in the static pocket: closest side-chain distance to nucleotide / own subunit / adjacent subunit, and burial. Every site is a dot."""
import sys; from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl; mpl.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); from config.project import *
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "svg.fonttype": "none", "pdf.fonttype": 42, "font.size": 7, "axes.linewidth": .6})
INK, SUB = "#192D3C", "#5A6873"; r = pd.read_csv(ROOT/"analysis/validation/cap_roles.csv")
A, B = r[r.model.str.startswith("GTP_m")], r[r.model == "8E2L"]
order = [(445, "E445"), (623, "K623"), (621, "F621"), (626, "L626"), (628, "F628"), (620, "E620"), (631, "P631"), (632, "P632")]
cols = [("nucleotide", "Nucleotide", "Closest distance (Å)"), ("own", "Same subunit", "Closest distance (Å)"), ("adjacent", "Adjacent subunit", "Closest distance (Å)"), ("buried", "Side chain buried", "Buried (%)")]
fig, ax = plt.subplots(1, 4, figsize=(178/25.4, 74/25.4), sharey=True); rng = np.random.default_rng(0)
for a, (c, t, xl) in zip(ax, cols):
    a.set_title(t, fontsize=7.6, fontweight="bold", color=INK, loc="left", pad=5); k = 100 if c == "buried" else 1
    if k == 1: a.axvspan(0, 4.5, color="#EEF0F0", lw=0, zorder=0)
    a.axhspan(5.5, 7.5, color="#F1F5E2", lw=0, zorder=-1)
    for i, (q, _) in enumerate(order):
        for d, off, col, mk, fc in ((A, -.17, COLORS["GTP"], "o", COLORS["GTP"]), (B, .19, COLORS["ATP"], "D", "white")):
            v = d[d.res == q][c].dropna().values*k
            if len(v): a.scatter(v, i+off+rng.uniform(-.07, .07, len(v)), s=9, marker=mk, facecolor=fc, edgecolor=col, linewidth=.7, alpha=.75, zorder=3); a.plot([np.median(v)]*2, [i+off-.17, i+off+.17], color=INK, lw=1.1, zorder=4)
    a.set_xlim((0, 24) if k == 1 else (-2, 102)); a.set_xticks([0, 5, 10, 15, 20] if k == 1 else [0, 25, 50, 75, 100]); a.set_xlabel(xl, color=INK, labelpad=2); a.grid(axis="x", color="#E3E6E6", lw=.5); a.set_axisbelow(True)
    for s in ("top", "right", "left"): a.spines[s].set_visible(False)
    a.tick_params(length=2.5, width=.6, colors=INK); a.tick_params(axis="y", length=0)
ax[0].set_yticks(range(8), [n for _, n in order]); ax[0].set_ylim(7.6, -.6)
for t, (q, _) in zip(ax[0].get_yticklabels(), order): t.set_fontweight("bold" if q in (631, 632) else "normal"); t.set_fontsize(7.4)
h = [plt.Line2D([], [], ls="", marker="o", ms=3.6, color=COLORS["GTP"]), plt.Line2D([], [], ls="", marker="D", ms=3.4, mfc="white", mec=COLORS["ATP"], mew=.8), plt.Line2D([], [], color=INK, lw=1.1, marker="|", ls="", ms=7, mew=1.1), plt.Rectangle((0, 0), 1, 1, fc="#EEF0F0")]
fig.legend(h, [f"AlphaFold3, GTP ({len(A[A.res == 621])} sites, 5 models)", f"cryo-EM 8E2L, ATP hexamer ({len(B[B.res == 621])} subunits)", "median", "contact (≤ 4.5 Å)"], loc="lower center", ncol=4, frameon=False, fontsize=7, handletextpad=.4, columnspacing=1.8)
fig.subplots_adjust(left=.062, right=.99, top=.915, bottom=.215, wspace=.13)
for e in ("svg", "pdf", "png"): fig.savefig(ROOT/f"figures/pocket/Fig_cap_residue_roles.{e}", dpi=600)
p = ROOT/"figures/pocket/Fig_cap_residue_roles.svg"; p.write_text(p.read_text().replace("'Liberation Sans'", "Arial, Helvetica, 'Liberation Sans'"))
