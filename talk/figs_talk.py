#!/usr/bin/env python3
"""Slide figures: the same data and colours as the paper, drawn larger for a projector. White cards on the deck's navy.
Usage: figs_talk.py [name ...]   ->  talk/figures/T*.png (300 dpi) and .pdf"""
import sys; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"paper/scripts"))
from style import *; import figs_main as M
OUT = Path(__file__).resolve().parent/"figures"; OUT.mkdir(exist_ok=True)
mpl.rcParams.update({"font.size": 11, "axes.labelsize": 11.5, "xtick.labelsize": 10.5, "ytick.labelsize": 10.5, "axes.linewidth": .9, "xtick.major.width": .9, "ytick.major.width": .9})
class T(Fig):
    def save(s, name):
        for e in ("png", "pdf"): s.f.savefig(OUT/f"{name}.{e}", dpi=300, transparent=True)
        plt.close(s.f); print(name)
    def head(s, x, y, l, t, c=INK): s.text(x, y, l, fontsize=15, fontweight="bold"); s.text(x+7, y, t, fontsize=13, fontweight="bold", color=c)
hill, X, nuc, pi, var, NT_ = M.hill, M.X, M.nuc, M.pi, M.var, NT
def nucleotides():
    F = T(250, 105); a = F.ax(22, 14, 92, 78)
    for n in NT_:
        d = nuc[nuc.name == n]; k = (n, "endpoint")
        if k in M.nf.index: f = M.nf.loc[k]; a.plot(X, hill(X, f.bottom, f.top, f.K_mM, f.h)*100, color=C[n], lw=2, zorder=3)
        else: a.plot([.0625, 8], [d.endpoint.mean()]*2, color=C[n], lw=2, zorder=3)
        series(a, d.mM, d.endpoint, C[n], n[0] == "d", ms=5, raw=False)
        yy = dict(UTP=44, GTP=35, dGTP=30, ATP=25.5, dATP=20.5, dTTP=10.5, CTP=2.2)
        if n != "dCTP": a.annotate(n if n != "CTP" else "CTP, dCTP", (8.4, yy[n]), fontsize=11, color=C[n], va="center", fontweight="bold", annotation_clip=False)
    dose_axis(a); a.set(ylim=(-3, 62), xlabel="Nucleotide (mM)", ylabel="Fork unwound (%)"); a.grid(axis="y", color=GRID, lw=.7); a.set_axisbelow(True); F.head(6, 9, "A", "Unwinding, 45 min")
    F.head(150, 9, "B", "Extent and speed at 2 mM"); a = F.ax(166, 14, 68, 78); off = dict(UTP=(-6, 8, "right"), dGTP=(8, 2, "left"), dATP=(8, 3, "left"), GTP=(8, -8, "left"), ATP=(-6, 4, "right"), dTTP=(9, 2, "left"), CTP=(8, -2, "left"), dCTP=(0, 0, None))
    for n in NT_:
        e, r = M.two(n, "endpoint"), M.two(n, "ratep"); a.errorbar(e.mean(), r.mean(), xerr=sem(e), yerr=sem(r), marker="o", ms=8, mfc="white" if n[0] == "d" else C[n], mec=C[n], mew=1.4, ecolor=tint(C[n], .3), elinewidth=1.1, zorder=4, clip_on=False)
        if n != "dCTP": a.annotate(n if n != "CTP" else "CTP, dCTP", (e.mean(), r.mean()), xytext=off[n][:2], textcoords="offset points", ha=off[n][2], fontsize=10.5, zorder=6)
    a.set(xlim=(0, 52), ylim=(-.1, 1.65), xlabel="Fork unwound (%)", ylabel="Initial rate (% per min)"); a.grid(color=GRID, lw=.7); a.set_axisbelow(True); F.save("T1_nucleotides")
def hydrolysis():
    F = T(250, 105); F.head(6, 9, "A", "Phosphate release, 0.5–2 mM pooled"); a = F.ax(30, 14, 82, 78); a.axvline(0, color=WTREF, lw=1)
    for i, n in enumerate(NT_):
        v, m, ci = M.pooled(n); a.scatter(v, i+np.linspace(-.22, .22, len(v)), s=16, fc=tint(C[n], .45), ec="none", zorder=2, clip_on=False); a.errorbar(m, i, xerr=ci, marker="o", ms=8, mfc="white" if n[0] == "d" else C[n], mec=C[n], mew=1.3, ecolor=C[n], elinewidth=1.3, capsize=3, zorder=4)
    a.set_yticks(range(8), NT_); a.set_ylim(7.6, -.6); a.set_xlim(-.45, 1.4); a.tick_params(axis="y", length=0); a.grid(axis="x", color=GRID, lw=.7); a.set_axisbelow(True); a.set_xlabel("Phosphate release (µM min$^{-1}$), 95% CI")
    F.head(132, 9, "B", "Hydrolysis does not predict unwinding"); a = F.ax(152, 14, 82, 78); a.axvline(0, color=WTREF, lw=1); a.grid(color=GRID, lw=.7); a.set_axisbelow(True); lab = dict(ATP=(8, 5, "left"), dATP=(8, 5, "left"), GTP=(-7, 5, "right"), dGTP=(9, 3, "left"), UTP=(9, 5, "left"), dTTP=(-7, 5, "right"), CTP=(16, -5, "left"), dCTP=(-6, -13, "right"))
    for n in NT_:
        _, m, ci = M.pooled(n); r = M.two(n, "ratep"); a.errorbar(m, r.mean(), xerr=ci, yerr=sem(r), marker="o", ms=9, mfc="white" if n[0] == "d" else C[n], mec=C[n], mew=1.5, ecolor=tint(C[n], .35), elinewidth=1.1, zorder=4, clip_on=False); a.annotate(n, (m, r.mean()), xytext=lab[n][:2], textcoords="offset points", ha=lab[n][2], fontsize=11, fontweight="bold" if n in ("CTP", "dGTP") else "normal")
    a.set(xlim=(-.1, .82), ylim=(-.08, 1.65), xlabel="Phosphate release (µM min$^{-1}$)", ylabel="Initial unwinding rate (% per min)"); F.save("T2_hydrolysis")
def constructs():
    F = T(250, 105); ks = ["WT", "Δtail", "PPGG", "ΔZBD", "Δcap", "ΔCTT"]; a = F.ax(22, 14, 100, 78); w0 = M.nf.loc[("UTP", "endpoint")]
    for k in ks:
        if k == "WT": a.plot(X, hill(X, w0.bottom, w0.top, w0.K_mM, w0.h)*100, color=C[k], lw=2.4, zorder=3); d = nuc[nuc.name == "UTP"]; series(a, d.mM, d.endpoint, C[k], ms=5, raw=False)
        else:
            d = var[var.construct == k].dropna(subset=["pct"])
            if k in ("Δtail", "PPGG"): f = M.rf.loc[(k, "endpoint")]; a.plot(X, hill(X, f.base, f.top, f.K, f.h), color=C[k], lw=2.4, zorder=3)
            elif k == "ΔZBD": a.plot([.0625, .125], [d[d.mM < .1].pct.mean(), M.Z.mean()], color=C[k], lw=1.4, ls=(0, (2, 1.5))); a.plot([.125, 8], [M.Z.mean()]*2, color=C[k], lw=2.4, zorder=3)
            else: a.plot([.0625, 8], [d.pct.mean()]*2, color=C[k], lw=2.4, ls=(0, (4, 2)), zorder=3)
            series(a, d.mM, d.pct, C[k], mk=MK[k], ms=5, raw=False)
        yy = {"WT": 44, "Δtail": 72, "PPGG": 19, "ΔZBD": 28.4, "Δcap": 10, "ΔCTT": 1}[k]; a.annotate(k, (8.5, yy), fontsize=11.5, fontweight="bold", color=C[k], va="center", annotation_clip=False)
    dose_axis(a); a.set(ylim=(-3, 88), xlabel="UTP (mM)", ylabel="Fork unwound (%)"); a.grid(axis="y", color=GRID, lw=.7); a.set_axisbelow(True); F.head(6, 9, "A", "UTP titration, all constructs")
    F.head(150, 9, "B", "Plateau and cooperativity"); a = F.ax(166, 14, 60, 78); P = M.PLAT
    for i, k in enumerate(ks):
        v = P[k][0] if k in P else var[var.construct == k].pct.mean(); e = (P[k][2]-P[k][1])/2 if k in P else sem(var[var.construct == k].pct.dropna())
        a.barh(i, v, .62, color=tint(C[k], .25), lw=0); a.errorbar(v, i, xerr=e, color=dark(C[k]), lw=1.2, capsize=3, zorder=4)
        n = {"WT": "n$_H$ 2.6 ± 1.1", "Δtail": "n$_H$ 2.6 ± 0.7", "PPGG": "n$_H$ 4.3 ± 1.3", "ΔZBD": "no K$_{1/2}$", "Δcap": "no UTP response", "ΔCTT": "no UTP response"}[k]; a.text(v+e+2, i, n, va="center", fontsize=10, color=SUB)
    a.set_yticks(range(len(ks)), ks); a.set_ylim(len(ks)-.4, -.6); a.set_xlim(0, 100); a.tick_params(axis="y", length=0); a.set_xlabel("Plateau, fork unwound (%)"); a.grid(axis="x", color=GRID, lw=.7); a.set_axisbelow(True); F.save("T3_constructs")
def both():
    F = T(250, 105); ks = CON; F.head(6, 9, "A", "ATP hydrolyzed in 15 min"); a = F.ax(24, 14, 102, 78); runs = lambda k, s: M.at.loc[(k, s), ["V1 pmol", "V2 pmol"]].values.astype(float)
    for i, k in enumerate(ks):
        for s, o in (("-", -.2), ("+", .2)):
            v = runs(k, s); a.bar(i+o, v.mean(), .36, color=tint(C[k], .55) if s == "-" else C[k], lw=0, zorder=2)
            if v.any(): a.errorbar(i+o, v.mean(), yerr=sem(v), color=dark(C[k]), lw=1, capsize=2.6, zorder=4)
            else: a.text(i+o, 25, "n.d.", ha="center", fontsize=9, color=SUB)
    a.set_xticks(range(len(ks)), ks, rotation=30, ha="right"); a.set_xlim(-.6, 7.6); a.set_ylim(0, 1350); a.set_ylabel("ATP hydrolyzed (pmol)"); a.tick_params(axis="x", length=0); a.grid(axis="y", color=GRID, lw=.7); a.set_axisbelow(True)
    a.add_patch(Rectangle((.1, 1230), .3, 70, fc=tint(C["WT"], .55), lw=0)); a.text(.55, 1265, "no DNA", va="center", fontsize=10.5); a.add_patch(Rectangle((2.1, 1230), .3, 70, fc=C["WT"], lw=0)); a.text(2.55, 1265, "+ fork DNA", va="center", fontsize=10.5)
    F.head(146, 9, "B", "Hydrolysis against unwinding"); a = F.ax(166, 14, 68, 78); a.grid(color=GRID, lw=.7); a.set_axisbelow(True); pos = {"WT": (10, 6, "left"), "Δtail": (10, 5, "left"), "PPGG": (10, 5, "left"), "ΔZBD": (10, 6, "left"), "Δcap": (0, 11, "center"), "ΔCTT": (0, 11, "center")}
    for k in pos:
        v = runs(k, "+"); ok = k in M.PLAT; y = M.PLAT[k][0] if ok else var[var.construct == k].pct.mean(); e = [[y-M.PLAT[k][1]], [M.PLAT[k][2]-y]] if ok else None
        a.errorbar(v.mean(), y, xerr=sem(v), yerr=e, marker=MK[k], ms=10, mfc=C[k] if ok else "white", mec=C[k], mew=1.6, ecolor=tint(C[k], .3), elinewidth=1.2, zorder=4); a.annotate(k, (v.mean(), y), xytext=pos[k][:2], textcoords="offset points", ha=pos[k][2], fontsize=11, fontweight="bold", color=C[k])
    a.set(xlim=(0, 1300), ylim=(0, 100), xlabel="ATP hydrolyzed with fork DNA (pmol)", ylabel="UTP unwinding plateau (%)"); a.text(1280, 96, "open: no plateau; mean shown", ha="right", va="top", fontsize=9.5, color=SUB); F.save("T4_both_activities")
def assembly():
    F = T(250, 105); pr = M.profiles(); pk = pd.read_csv(DATA/"Peaks.csv"); ks = ["WT", "Δtail", "Δcap", "ΔCTT", "ΔZBD"]; F.head(6, 9, "A", "Apo mass distributions, 50 nM hexamer equivalents"); H = 17.5
    for i, k in enumerate(ks):
        a = F.ax(26, 14+i*H, 86, H-2.5); x, y, e = pr[k]; m = x <= 15.5; x, y, e = x[m], y[m], e[m]
        for v in (1, 2, 6, 12): a.axvline(v, color=GRID, lw=.8, zorder=0)
        a.axvspan(5.5, 6.5, color="#EAF1F4", lw=0, zorder=-1); a.fill_between(x, 0, y, color=tint(C[k], .72), lw=0); a.plot(x, y, color=C[k], lw=1.6); a.set(xlim=(0, 15.5), ylim=(0, (y+e).max()*1.3)); a.set_yticks([]); a.spines["left"].set_visible(False)
        a.set_xticks([1, 2, 4, 6, 8, 10, 12, 14]); a.tick_params(axis="x", length=2.5 if i == len(ks)-1 else 0, labelbottom=i == len(ks)-1); F.text(24, 14+i*H+H*.5, k, ha="right", fontsize=11.5, fontweight="bold", color=C[k])
        for _, q in pk[(pk["sample"] == k) & (pk.subunits > 3)].iterrows(): a.annotate(f"{q.subunits:.1f}", (q.subunits, max(np.interp(q.subunits, x, y), y.max()*.12)), xytext=(0, 3), textcoords="offset points", fontsize=9.5, ha="center", va="bottom")
        if i == len(ks)-1: a.set_xlabel("Apparent subunits per particle")
    F.head(132, 9, "B", "Fork DNA binding"); a = F.ax(152, 14, 82, 78); b = pd.read_csv(ROOT/"paper/data/binding_points.csv"); b = b[b.row == "full"]; cv = pd.read_csv(ROOT/"paper/data/binding_curves.csv")
    for k in ("WT", "PPGG", "ΔCTT", "ΔZBD"):
        d = b[(b.substrate == "fork") & (b.construct == k)].sort_values("nM"); q = cv[(cv.substrate == "fork") & (cv.construct == k)]
        if not len(d): continue
        a.plot(q.nM, q.bound, color=C[k], lw=2, zorder=3); a.errorbar(d.nM, d.bound, yerr=d.se.fillna(0), ls="", marker=MK[k], ms=6, color=C[k], elinewidth=.9, capsize=2, zorder=4, clip_on=False); a.annotate(k, (405, d.bound.iloc[-1]), fontsize=11, fontweight="bold", color=C[k], va="center", annotation_clip=False)
    a.axhline(0, color=WTREF, lw=.9); a.set(xlim=(-8, 405), ylim=(-.25, 1.05), xlabel="Twinkle (nM monomer)", ylabel="Fraction bound"); a.grid(axis="y", color=GRID, lw=.7); a.set_axisbelow(True); F.save("T5_assembly_binding")
if __name__ == "__main__":
    for k in sys.argv[1:] or ["nucleotides", "hydrolysis", "constructs", "both", "assembly"]: globals()[k]()
