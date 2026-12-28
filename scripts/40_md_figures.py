#!/usr/bin/env python3
"""Phase 4 figures from analysis/md (after 30_analyze.py replica ... and pool). Points are replicas; bars are means of three replicas.
Writes figures/md/FigMD_{A-F}.{svg,pdf,png} plus supplement panels. Refuses to run without 15 finished production runs."""
from metrics import *; require_production(); import json, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
matplotlib.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42, "font.family": "Arial", "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .6})
A, O = ROOT/"analysis/md", ROOT/"figures/md"; O.mkdir(parents=True, exist_ok=True); CO = CFG["conditions"]; K = ["Apo", "ATP", "UTP", "CTP", "dGTP"]; INK = "#192D3C"
Z = {(c, r): np.load(A/f"{c}_{r}.npz") for c in CO for r in (1, 2, 3)}; D = pd.read_csv(A/"summary.csv"); R = pd.concat(pd.read_csv(f) for f in A.glob("*_metrics.csv")).groupby(["condition", "metric", "replica"])["mean"].mean()
def shade(h, k): c = np.array([int(h[i:i+2], 16) for i in (1, 3, 5)])/255; return c+(1-c)*(.0, .3, .5)[k-1]
def save(f, n): [f.savefig(O/f"{n}.{e}", dpi=600, facecolor="white", bbox_inches="tight") for e in ("svg", "pdf", "png")]; plt.close(f)
def dots(ax, m, label, ref=None):
    """one metric: replica points and mean +/- SE"""
    for i, c in enumerate(CO):
        if (c, m) not in R.index.droplevel(2): continue
        v = R[c, m].values
        if np.isnan(v).all(): continue
        [ax.plot(i+(r-2)*.16, y, "o", ms=3, color=shade(COLORS[c], r), mec="none") for r, y in zip((1, 2, 3), v)]; ax.errorbar(i, v.mean(), v.std(ddof=1)/len(v)**.5, fmt="_", ms=14, color=COLORS[c], lw=1, mew=1.4)
    if ref is not None: ax.axhline(ref, lw=.6, ls=":", color=INK)
    ax.set_xticks(range(len(CO)), CO); ax.set_ylabel(label); ax.set_xlim(-.6, len(CO)-.4)
f, ax = plt.subplots(1, 2, figsize=(7, 2.2)); res = np.arange(NUM0, NUM1+1)
for (c, r), z in Z.items(): ax[0].plot(np.arange(len(z["rmsd"]))*float(z["dt"])+20, z["rmsd"], lw=.5, color=shade(COLORS[c], r)); ax[1].plot(res, z["rmsf"].mean(0), lw=.6, color=shade(COLORS[c], r))
ax[0].set(xlabel="Time (ns)", ylabel="Core Cα RMSD (Å)"); ax[1].set(xlabel="Residue", ylabel="Cα RMSF (Å)", xlim=(NUM0, NUM1)); ax[1].axvspan(623, 632, color=REGION_COLORS["cap"], alpha=.25, lw=0); save(f, "FigMD_A_flexibility")
P = {"B_nucleotide": [("Mg_coordination", "O atoms around Mg²⁺", 6), ("K421_phos", "K421–phosphate (Å)", None), ("R609t_gamma", "R609′–γ-phosphate (Å)", None), ("H558_gamma", "H558–γ-phosphate (Å)", None)],
     "D_cap": [("F621_base_stacked", "F621 stacked (fraction)", None), ("F621_base_dist", "F621–base (Å)", None), ("F628_base_dist", "F628–base (Å)", None), ("cap_Ploop_dist", "Cap–P-loop (Å)", None)],
     "E_K623": [("K623_D613t", "K623–D613′ (Å)", 4), ("K623_D611t", "K623–D611′ (Å)", 4), ("F621_F628_dist", "F621–F628 (Å)", None)], "F_prolines": [("P631_anchor", "P631–618/620 (Å)", 4.5), ("P632_own", "P632–own chain (Å)", 4.5), ("P631_trans", "P631–adjacent subunit (Å)", 4.5)]}
for n, ms in P.items():
    f, ax = plt.subplots(1, len(ms), figsize=(1.8*len(ms), 2)); [dots(a, *m) for a, m in zip(ax, ms)]; f.tight_layout(); save(f, "FigMD_"+n)
f, ax = plt.subplots(1, 5, figsize=(7.2, 1.7), sharey=True)
for a, c in zip(ax, CO): im = a.imshow(np.mean([Z[c, r]["dccm"] for r in (1, 2, 3)], 0), cmap="RdBu_r", vmin=-1, vmax=1, origin="lower", rasterized=True); a.set_title(c, fontsize=7); a.set_xticks([]); a.set_yticks([])
f.colorbar(im, ax=ax, shrink=.8, label="Correlation"); save(f, "FigMD_Supp_DCCM")
f, ax = plt.subplots(1, 4, figsize=(7.2, 3), sharey=True)
for a, c in zip(ax, CO[1:]): im = a.imshow(np.nanmean([np.nanmean(Z[c, r]["occupancy"], 0) for r in (1, 2, 3)], 0), cmap="Blues", vmin=0, vmax=1, aspect="auto"); a.set_title(c, fontsize=7); a.set_xticks(range(3), ["Base", "Sugar", "PPP"])
ax[0].set_yticks(range(len(POCKET+POCKET_T)), [*map(str, POCKET), *(f"{k}′" for k in POCKET_T)], fontsize=5); f.colorbar(im, ax=ax, label="Fraction of frames"); save(f, "FigMD_B2_contacts")
f, ax = plt.subplots(2, 5, figsize=(7.2, 3), sharex=True, sharey=True)
for i, q in enumerate((631, 632)):
    for a, c in zip(ax[i], CO): [a.plot(Z[c, r][f"m_P{q}_phi"].ravel()[::20], Z[c, r][f"m_P{q}_psi"].ravel()[::20], ".", ms=.8, color=shade(COLORS[c], r), rasterized=True) for r in (1, 2, 3)]; a.set(xlim=(-180, 180), ylim=(-180, 180), xticks=(-180, 0, 180), yticks=(-180, 0, 180)); a.set_title(f"{c} P{q}", fontsize=6)
save(f, "FigMD_Supp_proline_torsions"); J = json.load(open(A/"pca.json")); p = pd.read_csv(A/"pca.csv"); f, a = plt.subplots(figsize=(3, 2.6))
for (c, r) in Z: q = p[p.run == f"{c}_{r}"]; a.plot(q.PC1, q.PC2, ".", ms=1, color=shade(COLORS[c], r))
a.set(xlabel=f"PC1 ({J['explained'][0]*100:.0f}%)", ylabel=f"PC2 ({J['explained'][1]*100:.0f}%)", title="Shared-basis projection"+("" if J["landscapes_supported"] else "; sampling does not support a free-energy surface")); save(f, "FigMD_C_PCA")
