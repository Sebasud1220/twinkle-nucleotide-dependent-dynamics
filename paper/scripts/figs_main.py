#!/usr/bin/env python3
"""Main data figures, redrawn from the archive tables. Usage: figs_main.py [2 3 4 5 6]"""
from style import *
from scipy import stats
hill = lambda x, b, t, k, h: b+(t-b)*x**h/(k**h+x**h); X = np.linspace(.0625, 8, 400); X0 = np.linspace(0, .5, 300)   # X spans the measured range; curves are not extrapolated below it
nuc = pd.read_csv(DATA/"Nucleotides.csv"); nuc["mM"] = nuc.uM.replace(62, 62.5)/1000; nuc["ratep"] = nuc.rate; nf = pd.read_csv(DATA/"NucleotideFits.csv").set_index(["nucleotide", "response"])
pi = pd.read_csv(DATA/"Pi.csv"); pi["mM"] = pi.conc_um/1000; var = pd.read_csv(DATA/"variants.csv"); var["mM"] = var.utp_um/1000; var["pct"] = var.fraction_unwound*100; cf = pd.read_csv(DATA/"ConstructFits.csv"); pw = pd.read_csv(DATA/"Primase_wells.csv"); at = pd.read_csv(DATA/"ATPase.csv", encoding="utf-8-sig").set_index(["Variant", "Fork DNA"])
rf = pd.read_csv(ROOT/"paper/data/refits.csv").set_index(["name", "response"])      # baseline + Hill, individual replicates (refit.py)
RSall = pd.read_csv(ROOT/"paper/data/refit_comparison.csv").query("response == 'endpoint'"); RS = RSall.query("model == 'baseline+hill'").set_index("name"); H0 = RSall.query("model == 'hill'").set_index("name")   # Hill through the origin
Z = var[(var.construct == "ΔZBD") & (var.mM >= .125)].pct.dropna(); PLAT = {k: (RS.top[n], RS.top[n]-RS.top_se[n], RS.top[n]+RS.top_se[n]) for k, n in (("WT", "UTP"), ("Δtail", "Δtail"), ("PPGG", "PPGG"))}; PLAT["ΔZBD"] = (H0.top["ΔZBD"], H0.top["ΔZBD"]-H0.top_se["ΔZBD"], H0.top["ΔZBD"]+H0.top_se["ΔZBD"])      # estimate, -SE, +SE for every construct
two = lambda n, r: nuc[(nuc.name == n) & (nuc.mM == 2)][r].values
def pairlegend(F, x, y):
    for i, (t, o) in enumerate((("rNTP", False), ("dNTP", True))): a = F.ax(x+i*14, y-2.6, 3, 3); a.axis("off"); a.set(xlim=(0, 1), ylim=(0, 1)); a.plot(.5, .5, "o", ms=3.6, mfc="white" if o else INK, mec=INK, mew=.8); F.text(x+3.6+i*14, y, t, fontsize=7)
def fig2():
    F = Fig(178, 152); xs = [15, 57, 99, 141]; w, h = 35, 33
    for r, (resp, lab, top, tk, y0) in enumerate((("endpoint", "Fork unwound (%)", 68, [0, 20, 40, 60], 12), ("ratep", "Initial rate (% fork per min)", 2, [0, .5, 1, 1.5, 2], 55))):
        for i, (p, x) in enumerate(zip(PAIRS, xs)):
            a = F.ax(x, y0, w, h)
            for n, o in zip(p, (False, True)):
                d = nuc[nuc.name == n]; key = (n, "endpoint" if r == 0 else "rate")
                if key in nf.index:
                    f = nf.loc[key]; yy = hill(X, f.bottom, f.top, f.K_mM, f.h)*100; a.plot(X, yy, color=C[n], lw=1.3, zorder=3); a.plot([0, X[0]], [0, yy[0]], color=C[n], lw=.9, ls=(0, (1.5, 1.4)), zorder=3)
                else: a.plot([.0625, 8], [d[resp].mean()]*2, color=C[n], lw=1.3, zorder=3)
                series(a, d.mM, d[resp], C[n], o)
            a.set_ylim(0, top); a.set_yticks(tk); dose_axis(a, r == 1); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True)
            if i: a.set_yticklabels([])
            else: a.set_ylabel(lab)
            if r == 0: F.head(x-(9 if i == 0 else 3.5), 8, "ABCD"[i], " / ".join(p), C[p[0]])
            else: F.letter(x-(9 if i == 0 else 3.5), y0-1.5, "EFGH"[i]); a.set_xlabel("Nucleotide (mM)")
    pairlegend(F, 141, 3.2)
    y = 106; F.head(6, y, "I", "Extent at 2 mM"); a = F.ax(19, y+3, 40, 32); strip(a, [two(n, "endpoint") for n in NT], [C[n] for n in NT], NT); a.set_xlim(0, 60); a.set_xlabel("Fork unwound (%)")
    F.head(66, y, "J", "Speed at 2 mM"); a = F.ax(79, y+3, 40, 32); strip(a, [two(n, "ratep") for n in NT], [C[n] for n in NT], NT); a.set_xlim(0, 1.75); a.set_xlabel("Initial rate (% fork per min)")
    F.head(126, y, "K", "Extent and speed disagree"); a = F.ax(136, y+3, 39, 32); off = dict(UTP=(-3, 5, "right"), dGTP=(5, 2, "left"), dATP=(5, 3, "left"), GTP=(5, -5, "left"), ATP=(-4, 3, "right"), dTTP=(6, 2, "left"), CTP=(5, -2.4, "left"), dCTP=(0, 0, None))
    for n in NT:
        e, r_ = two(n, "endpoint"), two(n, "ratep"); a.errorbar(e.mean(), r_.mean(), xerr=sem(e), yerr=sem(r_), marker="o", ms=4.4, mfc="white" if n[0] == "d" else C[n], mec=C[n], mew=.9, ecolor=tint(C[n], .3), elinewidth=.8, zorder=4, clip_on=False)
        if n != "dCTP": a.annotate(n if n != "CTP" else "CTP, dCTP", (e.mean(), r_.mean()), xytext=off[n][:2], textcoords="offset points", ha=off[n][2], fontsize=6.6, zorder=6)
    a.set(xlim=(0, 50), ylim=(-.09, 1.6), xlabel="Fork unwound (%)", ylabel="Initial rate (% per min)"); a.set_yticks([0, .5, 1, 1.5]); a.grid(color=GRID, lw=.5); a.set_axisbelow(True); F.save("Fig2_nucleotide_extent_speed")
def pooled(n):
    v = pi[(pi.ntp == n) & pi.conc_um.isin([500, 1000, 2000])].pi_rate_um_per_min.values; return v, v.mean(), stats.t.ppf(.975, len(v)-1)*sem(v)
def fig3():
    F = Fig(178, 111); xs = [15, 57, 99, 141]; w, h = 35, 36; fits = {}
    for i, (p, x) in enumerate(zip(PAIRS, xs)):
        a = F.ax(x, 12, w, h); a.axhline(0, color=WTREF, lw=.7, zorder=1)
        for n, o in zip(p, (False, True)):
            d = pi[pi.ntp == n]; series(a, d.mM, d.pi_rate_um_per_min, C[n], o); g = d.groupby("mM").pi_rate_um_per_min.mean()
        a.set_ylim(-.32, 1.42); a.set_yticks([0, .5, 1]); a.set_xlim(-.06, 2.08); a.set_xticks([0, 1, 2], ["0", "1", "2"]); a.set_xticks([.5, 1.5], minor=True); a.set_xlabel("Nucleotide (mM)"); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True)
        if i: a.set_yticklabels([])
        else: a.set_ylabel("Phosphate release (µM min$^{-1}$)")
        F.head(x-(9 if i == 0 else 3.5), 8, "ABCD"[i], " / ".join(p), C[p[0]])
    pairlegend(F, 141, 3.2); y = 63; F.head(6, y, "E", "Hydrolysis, 0.5–2 mM pooled"); a = F.ax(19, y+3, 56, 36); a.axvline(0, color=WTREF, lw=.8)
    for i, n in enumerate(NT):
        v, m, ci = pooled(n); a.scatter(v, i+np.linspace(-.2, .2, len(v)), s=5, fc=tint(C[n], .45), ec="none", zorder=2, clip_on=False); a.errorbar(m, i, xerr=ci, marker="o", ms=4.4, mfc="white" if n[0] == "d" else C[n], mec=C[n], mew=.9, ecolor=C[n], elinewidth=1, capsize=2, capthick=.8, zorder=4)
    a.set_yticks(range(8), NT); a.set_ylim(7.6, -.6); a.set_xlim(-.45, 1.4); a.tick_params(axis="y", length=0); a.grid(axis="x", color=GRID, lw=.5); a.set_axisbelow(True); a.set_xlabel("Phosphate release (µM min$^{-1}$), mean and 95% CI")
    F.head(88, y, "F", "Phosphate release does not predict unwinding speed"); a = F.ax(101, y+3, 75, 36); a.axvline(0, color=WTREF, lw=.8); a.grid(color=GRID, lw=.5); a.set_axisbelow(True); lab = dict(ATP=(4, 4, "left"), dATP=(4, 4, "left"), GTP=(-4, 4, "right"), dGTP=(5, 3, "left"), UTP=(5, 4, "left"), dTTP=(-4, 4, "right"), CTP=(33, -2.2, "left"), dCTP=(-17, -2.2, "right"))
    for n in NT:
        _, m, ci = pooled(n); r = two(n, "ratep"); a.errorbar(m, r.mean(), xerr=ci, yerr=sem(r), marker="o", ms=5, mfc="white" if n[0] == "d" else C[n], mec=C[n], mew=1, ecolor=tint(C[n], .35), elinewidth=.8, zorder=4, clip_on=False); a.annotate(n, (m, r.mean()), xytext=lab[n][:2], textcoords="offset points", ha=lab[n][2], fontsize=7, fontweight="bold" if n in ("CTP", "dGTP") else "normal", zorder=6)
    a.set(xlim=(-.1, .8), ylim=(-.06, 1.6), xlabel="Phosphate release (µM min$^{-1}$), 95% CI", ylabel="Initial unwinding rate\n(% fork per min), ±SE"); a.set_yticks([0, .5, 1, 1.5]); F.save("Fig3_hydrolysis_vs_unwinding"); print({n: tuple(round(k, 2) for k in pooled(n)[1:]) for n in NT})
def fig4():
    F = Fig(178, 190); ks = ["WT", "Δtail", "PPGG", "ΔZBD", "Δcap", "ΔCTT", "ΔPrimase"]; xs = [15, 57, 99, 141]; w, h = 35, 30
    def curve(k):
        """the fitted response, as a function of UTP in mM"""
        if k in ("WT", "Δtail", "PPGG"): f = rf.loc[("UTP" if k == "WT" else k, "endpoint")]; return lambda x: hill(np.asarray(x, float), f.base, f.top, f.K, f.h)
        if k == "ΔZBD": g = H0.loc[k]; return lambda x: hill(np.asarray(x, float), 0, g.top, g.K, g.h)
        if k == "ΔPrimase": f = cf[(cf.construct == k) & (cf.response == "endpoint") & (cf.subset == "all")].iloc[0]; return lambda x: f.A*np.asarray(x, float)/(f.K_mM+np.asarray(x, float)*(1+np.asarray(x, float)*f.q_per_mM_or_Hill_n))
        m = var[var.construct == k].pct.dropna().mean(); return lambda x: np.full(np.shape(x), m)
    def draw(a, k, xx):
        """solid over the measured range, dotted from the origin to the first measured point"""
        y = curve(k)(xx); a.plot(xx, y, color=C[k], lw=1.4, zorder=3)
        if k not in ("Δcap", "ΔCTT"): a.plot([0, xx[0]], [0, y[0]], color=C[k], lw=1, ls=(0, (1.5, 1.4)), zorder=3)
    for i, k in enumerate(ks):
        r, c = divmod(i, 4); y0 = 14+r*45; a = F.ax(xs[c], y0, w, h); g = F.ax(xs[c]+14.5, y0-6.4, w-14.5, 2.2); g.axis("off"); g.set(xlim=(0, 1), ylim=(0, 1)); glyph(g, k)
        if k != "WT": a.plot(X, curve("WT")(X), color=WTREF, lw=1.1, zorder=1); a.plot([0, X[0]], [0, curve("WT")(X[0])], color=WTREF, lw=.9, ls=(0, (1.5, 1.4)), zorder=1)
        draw(a, k, X)
        if k == "WT": series(a, nuc[nuc.name == "UTP"].mM, nuc[nuc.name == "UTP"].endpoint, C[k], mk=MK[k])
        elif k == "ΔPrimase": series(a, pw.dose, pw.endpoint, C[k], mk=MK[k])
        else: d = var[var.construct == k]; series(a, d.mM, d.pct, C[k], mk=MK[k])
        if k in ("WT", "Δtail", "PPGG"): f = rf.loc[("UTP" if k == "WT" else k, "endpoint")]; a.text(.18, 97, f"$n_H$ = {f.h:.1f} ± {RS.h_se['UTP' if k == 'WT' else k]:.1f}", va="top", fontsize=6.4)
        if k == "ΔZBD": a.text(.18, 97, "$K_{1/2}$ < 62.5 µM,\nnot resolved", va="top", fontsize=6.4)
        a.set_ylim(-4, 100); a.set_yticks([0, 25, 50, 75, 100]); dose_axis(a); a.set_xlabel("UTP (mM)"); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True); F.head(xs[c]-(9 if c == 0 else 3.5), y0-4.2, "ABCDEFG"[i], k, C[k])
        if c: a.set_yticklabels([])
        else: a.set_ylabel("Fork unwound (%)")
    a = F.ax(141, 59, 35, 30); a.axis("off"); a.set(xlim=(0, 1), ylim=(0, 1))
    for i, (n, t) in enumerate((("ZBD", "Zinc-binding-like domain"), ("RPD", "Primase-like domain"), ("linker", "Linker"), ("helicase", "Helicase domain"), ("cap", "Cap (623–632)"), ("tail", "Distal tail (633–684)"))): a.add_patch(Rectangle((.02, .9-i*.145), .1, .085, fc=DOM[n], ec=INK, lw=.35)); a.text(.17, .943-i*.145, t, va="center", fontsize=6.8)
    a.plot([.02, .12], [.07, .07], color=WTREF, lw=1.1); a.text(.17, .07, "WT fit, for reference", va="center", fontsize=6.8)
    a.plot([.02, .12], [-.08, -.08], color=INK, lw=1, ls=(0, (1.5, 1.4))); a.text(.17, -.08, "not measured below\n62.5 µM UTP", va="center", fontsize=6.8)
    val = lambda k, m: nuc[(nuc.name == "UTP") & (nuc.mM == m)].endpoint.values if k == "WT" else pw[pw.dose == m].endpoint.clip(lower=0).values if k == "ΔPrimase" else var[(var.construct == k) & (var.mM == m)].pct.dropna().values
    for x, m, l, t in ((21, .0625, "H", "62.5 µM UTP"), (74, 2, "I", "2 mM UTP")):
        F.head(x-15, 105, l, t); a = F.ax(x, 108, 36, 29); strip(a, [val(k, m) for k in ks], [C[k] for k in ks], ks); a.set_xlim(0, 100); a.set_xlabel("Fork unwound (%)")
    F.head(118, 105, "J", "Speed of ΔPrimase and WT"); a = F.ax(131, 108, 45, 29); wr = pd.read_csv(DATA/"WT_rates.csv"); f = cf[(cf.construct == "ΔPrimase") & (cf.response == "rate") & (cf.subset == "all")].iloc[0]; g = cf[(cf.construct == "WT") & (cf.response == "rate")].iloc[0]
    rp = lambda x: f.A*x/(f.K_mM+x*(1+x*f.q_per_mM_or_Hill_n)); rw = lambda x: g.A*x**g.q_per_mM_or_Hill_n/(g.K_mM**g.q_per_mM_or_Hill_n+x**g.q_per_mM_or_Hill_n)
    a.plot(X, rp(X), color=C["ΔPrimase"], lw=1.4); a.plot([0, X[0]], [0, rp(X[0])], color=C["ΔPrimase"], lw=1, ls=(0, (1.5, 1.4)))
    a.plot(X, rw(X), color=C["WT"], lw=1.4); a.plot([0, X[0]], [0, rw(X[0])], color=C["WT"], lw=1, ls=(0, (1.5, 1.4)))
    series(a, pw.dose, pw.rate, C["ΔPrimase"], mk="h"); series(a, wr.dose, wr.rate, C["WT"]); dose_axis(a); a.set_ylim(-.22, 1.8); a.set_yticks([0, .5, 1, 1.5]); a.set_ylabel("Initial rate (% per min)"); a.set_xlabel("UTP (mM)"); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True); a.text(2.2, 1.66, "ΔPrimase", color=C["ΔPrimase"], fontsize=7); a.text(6.4, .62, "WT", fontsize=7, color=C["WT"])
    # the low-concentration end, where the doubling series puts four of its eight points
    F.head(6, 149, "K", "The same titrations below 500 µM UTP")
    a = F.ax(21, 152, 67, 31); lows = ["WT", "Δtail", "ΔZBD", "ΔPrimase"]
    for k in lows:
        xx = X0[X0 >= .0625]; a.plot(xx, curve(k)(xx), color=C[k], lw=1.4, zorder=3); a.plot([0, .0625], [0, curve(k)(.0625)], color=C[k], lw=1, ls=(0, (1.5, 1.4)), zorder=3)
        d = nuc[(nuc.name == "UTP") & (nuc.mM <= .5)] if k == "WT" else pw[pw.dose <= .5].rename(columns={"dose": "mM", "endpoint": "pct"}) if k == "ΔPrimase" else var[(var.construct == k) & (var.mM <= .5)]
        series(a, d.mM, d.endpoint if k == "WT" else d.pct, C[k], mk=MK[k])
    a.set_ylim(-4, 100); a.set_yticks([0, 25, 50, 75, 100]); a.set_xlim(-.02, .52); a.set_xticks([0, .1, .2, .3, .4, .5], ["0", "0.1", "0.2", "0.3", "0.4", "0.5"]); a.set_xlabel("UTP (mM)"); a.set_ylabel("Fork unwound (%)"); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True)
    for k, yo in (("ΔPrimase", 3), ("ΔZBD", 3), ("Δtail", 2), ("WT", -8)): a.annotate(k, (.5, curve(k)(.5)), xytext=(4, yo), textcoords="offset points", fontsize=6.8, color=C[k])
    for j, t in enumerate(("Four of the eight UTP concentrations lie below", "500 µM. ΔPrimase is already at its plateau at", "62.5 µM and ΔZBD reaches its own by 125 µM,", "so neither midpoint is resolved here. Δtail", "unwinds 17% of the fork at every concentration", "below 500 µM. The series has no zero-UTP", "control, so nothing between 0 and 62.5 µM was", "measured, in any construct.")): F.text(100, 157+j*4.2, t, fontsize=6.6, color=SUB)
    F.save("Fig4_constructs_unwinding")
def fig5():
    F = Fig(178, 75); ks = CON; F.head(3, 5, "A", "ATP hydrolyzed in 15 min"); a = F.ax(17, 9, 78, 47); runs = lambda k, s: at.loc[(k, s), ["V1 pmol", "V2 pmol"]].values.astype(float)
    for i, k in enumerate(ks):
        for s, o in (("-", -.2), ("+", .2)):
            v = runs(k, s); c = tint(C[k], .55) if s == "-" else C[k]; a.bar(i+o, v.mean(), .36, color=c, lw=0, zorder=2)
            if v.any(): a.errorbar(i+o, v.mean(), yerr=sem(v), color=dark(C[k]), lw=.8, capsize=1.8, capthick=.7, zorder=4); a.scatter([i+o-.07, i+o+.07], v, s=9, fc=shades(C[k], 2), ec="white", lw=.45, zorder=5)
            else: a.text(i+o, 14, "n.d.", ha="center", fontsize=5.8, color=SUB)
    a.set_xticks(range(len(ks)), ks); a.set_xlim(-.6, 7.6); a.set_ylim(0, 1350); a.set_yticks(range(0, 1251, 250)); a.set_ylabel("ATP hydrolyzed (pmol)"); a.tick_params(axis="x", length=0); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True)
    for i, k in enumerate(ks): g = F.ax(17+(i+.6-.36)*78/8.2, 60.6, .72*78/8.2, 1.7); g.axis("off"); g.set(xlim=(0, 1), ylim=(0, 1)); glyph(g, k, lw=.3, capmin=45)
    L = F.ax(24, 9.5, 44, 4); L.axis("off"); L.set(xlim=(0, 44), ylim=(0, 4)); L.add_patch(Rectangle((0, 1), 3, 2, fc=tint(C["WT"], .55), lw=0)); L.text(4, 2, "no DNA", va="center"); L.add_patch(Rectangle((16, 1), 3, 2, fc=C["WT"], lw=0)); L.text(20, 2, "+ fork DNA", va="center")
    F.head(103, 5, "B", "Same constructs, both activities"); a = F.ax(117, 9, 58, 47); ve = pd.read_csv(DATA/"Variant_errors.csv").set_index("name"); a.grid(color=GRID, lw=.5); a.set_axisbelow(True)
    pos = {"WT": (6, 5, "left"), "Δtail": (6, 4, "left"), "PPGG": (6, 4, "left"), "ΔZBD": (6, 5, "left"), "Δcap": (0, 7, "center"), "ΔCTT": (0, 7, "center")}
    for k in pos:
        v = runs(k, "+"); ok = k in PLAT; y = PLAT[k][0] if ok else var[var.construct == k].pct.mean(); e = [[y-PLAT[k][1]], [PLAT[k][2]-y]] if ok else sem(var[var.construct == k].pct.dropna())   # fitted plateau ± SE, or the mean ± SE where no plateau is resolved
        a.errorbar(v.mean(), y, xerr=sem(v), yerr=e, marker=MK[k], ms=5.4, mfc=C[k] if ok else "white", mec=C[k], mew=1, ecolor=dark(C[k], .15), elinewidth=.9, capsize=1.8, capthick=.8, zorder=4); a.annotate(k, (v.mean(), y), xytext=pos[k][:2], textcoords="offset points", ha=pos[k][2], fontsize=7)
    a.set(xlim=(0, 1300), ylim=(0, 100), xlabel="ATP hydrolyzed with fork DNA (pmol)", ylabel="UTP unwinding plateau (%)"); a.text(1290, 97, "open: no resolved plateau, mean shown", ha="right", va="top", fontsize=6.2, color=SUB); F.text(117, 64.8, "Hydrolysis with 1 mM ATP, unwinding with UTP.", fontsize=6.2, color=SUB); F.text(117, 68.3, "Bars are ± SE: across the two hydrolysis runs, and on", fontsize=6.2, color=SUB); F.text(117, 71.8, "the fitted plateau (or on the mean, for open symbols).", fontsize=6.2, color=SUB); F.save("Fig5_constructs_hydrolysis")
def profiles():
    p = pd.read_csv(DATA/"profiles.csv"); r = pd.read_csv(DATA/"legacy.csv"); s = pd.read_csv(DATA/"recordings.csv", dtype={"run": str}); out = {}
    for g, z in r[r.dose == 50].groupby("sample"): d = z.pivot(index="subunits", columns="file", values="density"); out[g] = (d.index.values, d.mean(axis=1).values, d.sem(axis=1).fillna(0).values)
    for g in ("Δcap", "K623A"): t = s[(s["sample"] == g) & (s.hexamer_nM == 50) & (s.run != "prior")].iloc[0]; out[g] = (p.kDa.values/t.monomer_kDa, p[t.run].values*t.monomer_kDa/5, np.zeros(len(p)))
    v = p[["014", "prior"]]*31.6/5; out["ΔPrimase"] = (p.kDa.values/31.6, v.mean(axis=1).values, v.sem(axis=1).values); return out
def fig6():
    F = Fig(178, 161); pr = profiles(); pk = pd.read_csv(DATA/"Peaks.csv"); ks = ["WT", "Δtail", "PPGG", "Δcap", "K623A", "ΔCTT", "ΔZBD", "ΔPrimase"]; F.head(3, 5, "A", "Apo mass distributions, 50 nM hexamer equivalents"); H = 10.4
    for i, k in enumerate(ks):
        a = F.ax(23, 12+i*H, 66, H-1.4); x, y, e = pr[k]; m = x <= 15.5; x, y, e = x[m], y[m], e[m]; top = (y+e).max()*1.32
        for v in (1, 2, 4, 6, 12): a.axvline(v, color=GRID, lw=.6, zorder=0)
        a.axvspan(5.5, 6.5, color="#EAF1F4", lw=0, zorder=-1); a.fill_between(x, 0, y, color=tint(C[k], .72), lw=0); a.fill_between(x, np.maximum(y-e, 0), y+e, color=C[k], alpha=.25, lw=0); a.plot(x, y, color=C[k], lw=1.1); a.set(xlim=(0, 15.5), ylim=(0, top)); a.set_yticks([])
        a.spines["left"].set_visible(False); a.set_xticks([1, 2, 4, 6, 8, 10, 12, 14]); a.tick_params(axis="x", length=2 if i == 7 else 0, labelbottom=i == 7); F.text(21, 12+i*H+H*.58, k, ha="right", fontsize=7.2, fontweight="bold")
        for _, q in pk[(pk["sample"] == k) & (pk.subunits > 3)].iterrows(): a.annotate(f"{q.subunits:.1f}", (q.subunits, np.interp(q.subunits, x, y+e)), xytext=(0, 2), textcoords="offset points", fontsize=6.4, ha="center", va="bottom", zorder=9)
        if i == 7: a.set_xlabel("Apparent subunits per particle")
    for v, t in ((1, "1"), (2, "2"), (4, "4"), (6, "hexamer"), (12, "12")): F.text(23+v/15.5*66, 10.6, t, ha="center", fontsize=6.2, color=SUB)
    ob = pd.read_csv(DATA/"observations.csv")
    def conc(a, win, ks):
        for k in ks: z = ob[(ob["sample"] == k) & (ob.window == win)].sort_values("dose"); a.errorbar(z.dose, z.pct, yerr=z.se.fillna(0), color=C[k], marker=MK[k], ms=3.6, lw=.9, elinewidth=.7, capsize=1.5, label=k, mec="white", mew=.3)
        a.set_xlim(0, 215); a.set_xticks([0, 50, 100, 150, 200]); a.set_xlabel("Twinkle (nM hexamer equivalents)"); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True); a.set_ylabel("Particles (%)")
    F.head(96, 5, "B", "Six-subunit window"); a = F.ax(107, 9, 43, 36); conc(a, "six", ["WT", "Δtail", "PPGG", "Δcap", "ΔCTT", "ΔZBD", "ΔPrimase"]); a.set_ylim(0, 65); a.legend(loc="upper left", bbox_to_anchor=(1.03, 1.02), frameon=False, fontsize=6.8, handlelength=1.4, labelspacing=.45, borderaxespad=0)
    F.head(96, 58, "C", "Larger size class"); a = F.ax(107, 62, 43, 28); conc(a, "higher", ["ΔCTT", "ΔZBD"]); a.set_ylim(0, 70); a.set_yticks([0, 20, 40, 60]); a.legend(loc="upper left", bbox_to_anchor=(1.03, 1.02), frameon=False, fontsize=6.8, handlelength=1.4, borderaxespad=0)
    b = pd.read_csv(ROOT/"paper/data/binding_points.csv"); b = b[b.row == "full"]; cv = pd.read_csv(ROOT/"paper/data/binding_curves.csv"); sch = [("fork", "Fork DNA"), ("ssDNA", "Single-stranded DNA"), ("dsDNA", "Blunt duplex DNA")]
    for i, (s, t) in enumerate(sch):
        x0 = 17+i*54; F.head(x0-(14 if i == 0 else 6), 111, "DEF"[i], t); a = F.ax(x0, 114, 46, 32); a.axhline(0, color=WTREF, lw=.7)
        for k in ("PPGG", "Δcap", "ΔCTT", "ΔZBD", "WT"):
            d = b[(b.substrate == s) & (b.construct == k)].sort_values("nM"); q = cv[(cv.substrate == s) & (cv.construct == k)]
            if not len(d): continue
            a.plot(q.nM, q.bound, color=C[k], lw=1.2, zorder=3); a.errorbar(d.nM, d.bound, yerr=d.se.fillna(0), ls="", marker=MK[k], ms=3.2, color=C[k], elinewidth=.6, capsize=1.2, capthick=.5, mec="white", mew=.25, zorder=4, clip_on=False)
        a.set(xlim=(-8, 405), ylim=(-.3, 1.05), xlabel="Twinkle (nM monomer)"); a.set_yticks([0, .5, 1]); a.set_xticks(range(0, 401, 100)); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True)
        if i: a.set_yticklabels([])
        else: a.set_ylabel("Fraction bound")
    F.f.legend([Line2D([], [], color=C[k], marker=MK[k], ms=3.8, lw=1.2, mec="white", mew=.3) for k in ("WT", "ΔZBD", "ΔCTT", "Δcap", "PPGG")], ["WT", "ΔZBD", "ΔCTT", "Δcap (not measured on fork)", "PPGG"], loc="lower center", bbox_to_anchor=(.52, 0), ncol=5, frameon=False, fontsize=6.8, handlelength=1.6, columnspacing=1.6); F.save("Fig6_assembly_binding")
if __name__ == "__main__":
    for k in sys.argv[1:] or "23456": globals()[f"fig{k}"]()
