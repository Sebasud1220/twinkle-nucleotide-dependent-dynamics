#!/usr/bin/env python3
"""One figure for the deletion analysis: what each deletion removes, what the extra mass photometry species can be,
where the regions sit on the ring, and how much AlphaFold3 disagrees about the tail. Reads analysis/variants/*.csv only."""
import sys; from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT/"paper/scripts")); sys.path.insert(0, str(ROOT))
from style import *      # noqa: paper look
import style
style.OUT = ROOT/"figures/variants"; style.OUT.mkdir(parents=True, exist_ok=True)
from config.project import VARIANTS, REGIONS
A = ROOT/"analysis/variants"
def grid(ax, axis="y"): ax.set_axisbelow(True); ax.grid(axis=axis, color=GRID, lw=.5); [ax.spines[s].set_visible(False) for s in ("top", "right")]

F = Fig(178, 126)
# ---- A: the interface, by region, and what each deletion takes out of it
d = pd.read_csv(A/"interface_by_region.csv"); tot = d.groupby("interface").buried_A2.sum().mean()
s = d.groupby(["region", "role"]).buried_A2.mean().unstack(fill_value=0)
order = [r for r in ("helicase", "linker", "RPD", "ZBD", "tail", "cap") if r in s.index]
a = F.ax(14, 12, 68, 33); y = np.arange(len(order))
a.barh(y, [s.loc[r].get("cis", 0) for r in order], .62, color=[DOM.get(r, SUB) for r in order], edgecolor="white", lw=.4, label="cis face")
a.barh(y, [s.loc[r].get("trans", 0) for r in order], .62, left=[s.loc[r].get("cis", 0) for r in order], color=[tint(DOM.get(r, SUB), .5) for r in order], edgecolor="white", lw=.4, label="trans face")
for i, r in enumerate(order):
    v = s.loc[r].sum(); a.text(v+40, i, f"{100*v/tot:.0f}%", va="center", fontsize=6.3, color=SUB)
a.set(yticks=y, yticklabels=order, xlabel="buried surface per subunit pair (Å$^2$)", xlim=(0, 4200)); a.invert_yaxis(); grid(a, "x")
a.legend(frameon=False, fontsize=6.2, loc="lower right", handlelength=1.1)
F.head(4, 9, "A", "What the subunit–subunit interface is made of")
F.text(14, 58, "ΔZBD removes 3.0 %, Δcap 1.3 %, Δtail 3.3 % and ΔCTT 4.6 % of this interface.", fontsize=6.4, color=SUB)

# ---- B: the extra mass photometry species is twice the ring, not a bigger ring
r = pd.read_csv(A/"mass_peak_ratios.csv"); r = r[r.ratio_to_main.notna()]
a = F.ax(100, 12, 64, 33)
pk = pd.read_csv(ROOT/"inputs/paper_archive/Data/Peaks.csv")
cons = ["WT", "Δtail", "Δcap", "ΔZBD", "ΔCTT"]
for i, c in enumerate(cons):
    g = pk[pk["sample"] == c].sort_values("subunits")
    a.scatter(g.subunits, [i]*len(g), s=18+g.height*.9, color=C.get(c, SUB), zorder=3, edgecolor="white", lw=.5)
    for _, q in g.iterrows(): a.annotate(f"{q.subunits:.1f}", (q.subunits, i), xytext=(0, 7.5), textcoords="offset points", fontsize=6, color=SUB, ha="center")
    if len(g) > 2:
        lo, hi = g.iloc[1].subunits, g.iloc[-1].subunits
        a.annotate("", (hi, i), (lo, i), arrowprops=dict(arrowstyle="-", lw=.7, color=C.get(c, SUB)))
        a.annotate(f"×{hi/lo:.2f}", (hi, i), xytext=(9, -1.5), textcoords="offset points", fontsize=6.4, color=C.get(c, SUB), ha="left", fontweight="bold")
a.set(yticks=range(len(cons)), yticklabels=cons, xlabel="apparent subunits per particle", xlim=(0, 16.6), ylim=(len(cons)-.4, -.7)); grid(a, "x")
F.head(90, 9, "B", "The extra species is twice the ring")
F.text(100, 58, "A ring of 11 or 13 subunits would need 32° or 27° between subunits.\nBoth structures give 59–60°.", fontsize=6.4, color=SUB, linespacing=1.5)

# ---- C: where the regions sit on the ring
d = pd.read_csv(A/"channel_radius.csv"); d = d[d.structure.str.startswith("AF3")]
a = F.ax(14, 72, 68, 30)
for reg in ("helicase", "linker", "RPD", "ZBD", "cap", "tail"):
    g = d[d.region == reg]
    if not len(g): continue
    a.scatter(g.radius_A, g.axial_A, s=1.6, color=DOM.get(reg, SUB), alpha=.55, lw=0)
    a.annotate(reg, (g.radius_A.median(), g.axial_A.median()), fontsize=6.4, fontweight="bold", color=dark(DOM.get(reg, SUB), .25), ha="center",
               path_effects=[pe.withStroke(linewidth=1.6, foreground="white")] if "pe" in dir() else None)
a.axvline(0, color=WTREF, lw=.6); a.set(xlabel="distance from the ring axis (Å)", ylabel="along the axis (Å)", xlim=(0, 95))
grid(a, "both"); F.head(4, 69, "C", "The cap and the tail sit on the face opposite the ZBD")
F.text(14, 117, "AlphaFold3 hexamer, Cα atoms. In this model the tail hangs\nbelow the C-terminal face, past the channel exit.", fontsize=6.4, color=SUB, linespacing=1.5)

# ---- D: AlphaFold3 does not agree with itself about the tail
t = pd.read_csv(A/"tail_position.csv"); t["sample"] = t.model.str.split("/").str[1]
a = F.ax(100, 72, 64, 30)
for i, (m, g) in enumerate(t.groupby("model")):
    a.scatter([i]*len(g), g.radius_A, s=1.3, color=tint(DOM["tail"], .45 if "fork" in m else .1), lw=0, alpha=.5)
    a.plot([i-.3, i+.3], [g.radius_A.median()]*2, color=dark(DOM["tail"], .3), lw=1.2, zorder=3)
a.set(xticks=range(t.model.nunique()), xticklabels=[m.split("/")[1] for m in sorted(t.model.unique())], ylabel="tail distance from axis (Å)", ylim=(0, 118))
a.set_xlabel("AlphaFold3 sample", labelpad=11)
for j, (job, lab) in enumerate((("wt_6ctp_6mg", "CTP job"), ("wt_6gtp_6mg", "GTP job"), ("wt_6utp_6mg_fork", "UTP + fork job"))):
    a.annotate(lab, (j*5+2, -19), xycoords=("data", "axes points"), ha="center", fontsize=6.2, color=SUB, annotation_clip=False)
    if j: a.axvline(j*5-.5, color=RULE, lw=.6)
grid(a)
F.head(90, 69, "D", "The tail has no settled position")
F.text(100, 117, "Samples 3 and 4 bring it near the axis; 0–2 fold it\noutward. pLDDT over this stretch is about 37.", fontsize=6.4, color=SUB, linespacing=1.5)
F.save("Fig_variants")
