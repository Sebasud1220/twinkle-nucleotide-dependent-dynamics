#!/usr/bin/env python3
"""One figure for the Δcap predictions: the ring, the uncovered site, and what changes against the matched
wild-type prediction. Reads analysis/variants/dcap_*.csv and the renders in figures/variants/dcap only."""
import sys; from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT/"paper/scripts")); sys.path.insert(0, str(ROOT))
from style import *      # noqa: paper look
import style
style.OUT = ROOT/"figures/variants"; style.OUT.mkdir(parents=True, exist_ok=True)
A = ROOT/"analysis/variants"; R = ROOT/"figures/variants/dcap"
WTC, DC = C["WT"], C["Δcap"]
def grid(ax, axis="y"): ax.set_axisbelow(True); ax.grid(axis=axis, color=GRID, lw=.5); [ax.spines[s].set_visible(False) for s in ("top", "right")]
def shot(ax, name, pad=6):
    from PIL import Image
    im = np.array(Image.open(R/name).convert("RGB")); m = (im < 247).any(2)
    ys, xs = np.where(m); im = im[max(ys.min()-pad, 0):ys.max()+pad, max(xs.min()-pad, 0):xs.max()+pad]
    ax.imshow(im); ax.set_axis_off()

F = Fig(178, 183)
# ---- A,B renders: the ring and one nucleotide site, wild type beside Δcap
F.head(4, 9, "A", "The predicted ring, with and without the cap")
for i, (tag, lab) in enumerate((("WT", "WT"), ("dcap", "Δcap"))):
    a = F.ax(10+i*45, 12, 43, 43); shot(a, f"ring_{tag}.png")
    F.text(31.5+i*45, 58.5, lab, ha="center", fontsize=7.4, fontweight="bold", color=WTC if i == 0 else DC)
F.text(10, 63.5, "AlphaFold3, 6 GTP + 6 Mg, down the ring axis. Residues 32–59 and the", fontsize=6.1, color=SUB)
F.text(10, 66.6, "distal tail are omitted; nucleotides are spheres.", fontsize=6.1, color=SUB)
F.head(104, 9, "B", "One nucleotide site")
for i, (tag, lab) in enumerate((("WT", "WT"), ("dcap", "Δcap"))):
    a = F.ax(102+i*37, 12, 36, 43); shot(a, f"pocket_{tag}.png")
    F.text(120+i*37, 58.5, lab, ha="center", fontsize=7.4, fontweight="bold", color=WTC if i == 0 else DC)
F.text(102, 63.5, "One camera, superposed on the cis subunit. The cap (green)", fontsize=6.1, color=SUB)
F.text(102, 66.6, "closes the site in WT; in Δcap the chain from 634 lies over it.", fontsize=6.1, color=SUB)

# ---- C ring geometry: every interface of every model, against the cryo-EM staircase
F.head(4, 76, "C", "Every predicted interface is a flat 60° step")
a = F.ax(16, 81, 44, 34)
g = pd.read_csv(A/"dcap_geometry.csv")
for k, c, m in (("WT", WTREF, "o"), ("Δcap", DC, "v")):
    z = g[g.job.str.startswith(k)]
    a.scatter(z.rotation_deg+np.linspace(-.06, .06, len(z)), z.rise_A, s=11, fc=tint(c, .35), ec=c, lw=.5, marker=m, label=f"{k} predictions", zorder=3)
e = pd.read_csv(A/"ring_geometry.csv"); e = e[e.structure.str.startswith("8E2L")]
a.scatter(e.rotation_deg, e.rise_A, s=16, fc="white", ec=INK, lw=.8, marker="s", label="8E2L (cryo-EM)", zorder=4)
a.axvline(60, color=WTREF, lw=.6, zorder=1)
a.set(xlabel="rotation between neighbours (°)", ylabel="rise along the axis (Å)", xlim=(57.5, 61.2), ylim=(-.3, 5.6))
a.legend(frameon=False, fontsize=6.1, loc="center right", handlelength=.9, borderpad=.1, labelspacing=.25)
grid(a)

# ---- D how far the prediction moves, against prediction-to-prediction noise
F.head(66, 76, "D", "Deviation from the matched WT prediction")
a = F.ax(86, 81, 36, 34)
r = pd.read_csv(A/"dcap_rmsd.csv"); base = r[r.job.str.startswith("WT")]
rows = [("Δcap UTP", r[r.job == "Δcap UTP"]), ("Δcap GTP", r[r.job == "Δcap GTP"])]
for j, (lab, z) in enumerate(rows):
    for k, (col, mk) in enumerate((("motor_core_rmsd_A", "o"), ("hexamer_core_rmsd_A", "D"))):
        y = 2*j+k; a.barh(y, z[col].mean(), .62, color=tint(DC, .15 if k == 0 else .45), lw=0, zorder=2)
        a.scatter(z[col], y+np.linspace(-.17, .17, len(z)), s=7, fc="white", ec=dark(DC), lw=.5, zorder=4, clip_on=False)
a.axvspan(base[["motor_core_rmsd_A", "hexamer_core_rmsd_A"]].values.min(), base[["motor_core_rmsd_A", "hexamer_core_rmsd_A"]].values.max(), color="#EAF1F4", zorder=1)
a.text(base[["motor_core_rmsd_A", "hexamer_core_rmsd_A"]].values.max()+.15, -.45, "WT against WT", fontsize=6, color=SUB, va="center")
a.set(yticks=range(4), yticklabels=["motor core", "hexamer core", "motor core", "hexamer core"], xlabel="Cα RMSD (Å)", xlim=(0, 5))
a.set_ylim(3.6, -.6); a.tick_params(axis="y", length=0); grid(a, "x")
for j, (lab, _) in enumerate(rows): F.text(69, 90+j*17.2, lab, fontsize=6.4, color=DC, rotation=90, va="center", ha="center")

# ---- E what the subunit-subunit interface is made of
F.head(128, 76, "E", "Interface by region")
a = F.ax(142, 81, 32, 34)
i = pd.read_csv(A/"dcap_interface.csv"); per = i.groupby(["job", "region"]).buried_A2.sum()/(6*i.model.nunique())
order = ["helicase", "linker", "RPD", "ZBD", "tail", "cap"]; y = np.arange(len(order))
for k, (job, c, off) in enumerate((("WT GTP", WTC, -.19), ("Δcap GTP", DC, .19))):
    v = [per.get((job, r), 0) for r in order]
    a.barh(y+off, v, .36, color=tint(c, .25 if k else .35), ec=c, lw=.5, label=job, zorder=3)
a.set(yticks=y, yticklabels=order, xlabel="buried per subunit pair (Å$^2$)", xlim=(0, 4100))
a.set_ylim(len(order)-.45, -.55); a.tick_params(axis="y", length=0)
a.legend(frameon=False, fontsize=6.1, loc="lower right", handlelength=.9, borderpad=.1, labelspacing=.25); grid(a, "x")

# ---- F which residues touch the nucleotide
F.head(4, 128, "F", "The residues that touch the nucleotide, over all 30 sites")
a = F.ax(20, 133, 64, 38)
p = pd.read_csv(A/"dcap_pocket_contacts.csv")
w = p[p.job == "WT GTP"].set_index(["role", "residue"]).pct_of_sites
d = p[p.job == "Δcap GTP"].set_index(["role", "residue"]).pct_of_sites
t = pd.concat([w.rename("WT"), d.rename("Δcap")], axis=1).fillna(0)
t = t[t.max(axis=1) >= 20].reset_index()
t["key"] = [f"{'' if r == 'cis' else '′'}{n}" for r, n in zip(t.role, t.residue)]
t = t.sort_values(["role", "residue"], ascending=[True, False])
y = np.arange(len(t))
a.barh(y-.19, t.WT, .36, color=tint(WTC, .3), ec=WTC, lw=.45, label="WT", zorder=3)
a.barh(y+.19, t["Δcap"], .36, color=tint(DC, .25), ec=DC, lw=.45, label="Δcap", zorder=3)
for i2, (k, r, n) in enumerate(zip(t.key, t.role, t.residue)):
    col = DOM["cap"] if 623 <= n <= 632 else (DOM["tail"] if n >= 633 else INK)
    a.text(-2.5, i2, k, ha="right", va="center", fontsize=5.6, color=col, fontweight="bold" if col != INK else "normal")
a.set(yticks=[], xlabel="sites with a heavy-atom contact under 4.0 Å (%)", xlim=(0, 104)); a.set_ylim(len(t)-.5, -.5)
a.legend(frameon=False, fontsize=6.1, loc="center right", handlelength=.9, borderpad=.1, labelspacing=.25); grid(a, "x")
F.text(8.6, 152, "cis", fontsize=6.2, color=SUB, rotation=90, va="center")
F.text(8.6, 168, "trans", fontsize=6.2, color=SUB, rotation=90, va="center")

# ---- G the contacts that carry catalysis, and how exposed the nucleotide is
F.head(92, 128, "G", "Distances in the site, per nucleotide")
a = F.ax(126, 133, 44, 38)
s = pd.read_csv(A/"dcap_sites.csv")
keys = [("K421–phosphate", "K421_NZ-phosphate"), ("R609′–γ", "R609t-gamma"), ("K607′–γ", "K607t-gamma"),
        ("E445–Pγ", "E445-PG"), ("D516–Mg", "D516-Mg"), ("F621–base", "F621-base"), ("F628–base", "F628-base"), ("K623–D613′", "K623-D613t")]
for j, (lab, col) in enumerate(keys):
    for k, (job, c) in enumerate((("WT GTP", WTC), ("Δcap GTP", DC))):
        v = s[s.job == job][col].dropna().values; y = j+(-.18 if k == 0 else .18)
        if not len(v):
            a.text(2.3, y, "removed", fontsize=5.9, color=DC, va="center", style="italic"); continue
        a.scatter(v, np.full(len(v), y), s=6, fc=tint(c, .45), ec=c, lw=.35, zorder=3, clip_on=False)
        a.plot([v.mean()]*2, [y-.16, y+.16], color=dark(c), lw=1.1, zorder=4)
a.set(yticks=range(len(keys)), yticklabels=[k for k, _ in keys], xlabel="minimum heavy-atom distance (Å)", xlim=(2, 5))
a.set_ylim(len(keys)-.5, -.5); a.tick_params(axis="y", length=0); grid(a, "x")
for j, (lab, c) in enumerate((("WT", WTC), ("Δcap", DC))):
    F.text(148+j*12, 131.5, lab, fontsize=6.3, color=c, fontweight="bold")
F.text(4, 181, "Predictions, not experimental structures: five models per job, six sites each. The hexamer is six-fold because six chains were supplied, so these models cannot speak to ring size.", fontsize=6.1, color=SUB)
F.save("Fig_dcap")
