#!/usr/bin/env python3
"""Supplementary figures rebuilt from tables, plus the two assay schematics. Usage: figs_supp.py [binding mass maximum relative assembly fits]"""
from illus import *; import refit
bv = pd.read_csv(DATA/"Bar_values.csv"); reps = lambda r: r[["rep1", "rep2", "rep3"]].dropna().values.astype(float); SUPP = "supp/"; (OUT/"supp").mkdir(exist_ok=True)
hexa_ = lambda a, x, y, R, **k: ring_top(a, x, y, R, **k)
def spots(a, x, y, w, sizes, t):
    a.add_patch(FancyBboxPatch((x, y-3.2), w, 6.4, boxstyle="round,pad=0,rounding_size=1", fc="#F7F5EF", ec=INK, lw=.6)); lab(a, x+w/2, y+5.2, t, fontweight="bold")
    for i, s in enumerate(sizes): a.add_patch(Circle((x+(i+.5)*w/len(sizes), y), .25+1.35*s, fc=dark("#6D8496", .55*s), ec="none", alpha=.25+.75*s))
def disk(a, x, y, rx, ry, fc, edge):
    a.add_patch(Ellipse((x, y-1.1), 2*rx, 2*ry, fc=edge, ec=INK, lw=.6, zorder=4)); a.add_patch(Ellipse((x, y), 2*rx, 2*ry, fc=fc, ec=INK, lw=.6, zorder=4.1))
def binding():
    F, a = canvas(178, 78); T = lambda y: 78-y; P32 = "#E4572E"; [lab(a, x, T(5), t, fontweight="bold", fontsize=7.8) for x, t in ((21, "DNA substrates"), (92, "Vacuum filtration"), (155, "Phosphorimaging"))]
    y = T(17); strand(a, np.r_[bez([(9, y+1.8), (24, y+1.8)]), bez([(24, y+1.8), (27, y+1.8), (30, y+5), (36, y+8)])], -1, DNA1, l=1.5); strand(a, np.r_[bez([(9, y-1.8), (24, y-1.8)]), bez([(24, y-1.8), (27, y-1.8), (30, y-5), (36, y-8)])], 1, DNA1, l=1.5); ball(a, 8, y+1.8, 1.4, P32); lab(a, 21, T(29.5), "Fork DNA")
    y = T(40); strand(a, bez([(9, y), (18, y+6), (26, y-6), (36, y+1)]), 1, DNA1, l=1.5); ball(a, 8, y-.1, 1.4, P32); lab(a, 21, T(47.5), "Single-stranded DNA"); y = T(58); strand(a, bez([(9, y+1.8), (36, y+1.8)]), -1, DNA1, l=1.5); strand(a, bez([(9, y-1.8), (36, y-1.8)]), 1, DNA1, l=1.5); ball(a, 8, y+1.8, 1.4, P32); lab(a, 21, T(65), "Blunt double-stranded DNA"); ball(a, 9, T(72), 1.2, P32); lab(a, 11.4, T(72), "5′ $^{32}$P label", ha="left", fontsize=6.4)
    ring_top(a, 53, T(30), 5.6); arrow(a, (43, T(41)), (63, T(41))); lab(a, 53, T(45), "+ Twinkle"); GL = "#EAF1F5"
    a.add_patch(Polygon([(74, T(14)), (110, T(14)), (110, T(51)), (98, T(62)), (98, T(69)), (86, T(69)), (86, T(62)), (74, T(51))], fc=GL, ec=INK, lw=.8, zorder=2, joinstyle="round")); a.add_patch(Ellipse((92, T(14)), 36, 7, fc="white", ec=INK, lw=.8, zorder=2.5)); a.add_patch(Polygon([(77, T(18)), (79.6, T(18.5)), (79.6, T(50)), (77, T(48))], fc="white", ec="none", alpha=.7, zorder=2.6))
    disk(a, 92, T(29), 17.2, 5.2, "#F6E3A8", "#E2C978"); disk(a, 92, T(47), 17.2, 5.2, "#D7E2EA", "#B4C6D3")
    for x, y in ((83, 28.6), (92, 31), (101, 28)): strand(a, bez([(x-5, T(y)-.6), (x+5, T(y)+.5)]), 1, DNA1, z=5, l=.9, lw=1.3, step=1.4); ring_top(a, x, T(y), 2.1, z=6); ball(a, x+5.4, T(y)+.6, .7, P32, z=7)
    for x, y in ((81, 46.6), (91, 49), (99, 45.6)): strand(a, bez([(x-3, T(y)), (x, T(y)+1.6), (x+2, T(y)-1.6), (x+5, T(y)+.4)]), 1, DNA1, z=5, l=.9, lw=1.3, step=1.4); ball(a, x-3.4, T(y), .7, P32, z=7)
    [arrow(a, (92+d, T(65.5)), (92+d*1.5, T(74)), lw=.9, ms=6) for d in (-3, 0, 3)]; lab(a, 103, T(72.5), "vacuum", ha="left"); [(lab(a, 114, T(y), t, ha="left", fontweight="bold"), lab(a, 114, T(y+3.6), s, ha="left", fontsize=6.4, color=SUB), a.plot([109.4, 113.2], [T(y), T(y)], color=INK, lw=.6, zorder=8)) for y, t, s in ((29, "Nitrocellulose", "keeps protein-bound DNA"), (47, "Nylon", "keeps free DNA"))]
    s = np.array([0, .04, .1, .25, .45, .68, .88, 1]); spots(a, 142+1, T(29), 32, s, "Bound"); spots(a, 143, T(47), 32, s[::-1], "Free"); arrow(a, (145, T(54)), (173, T(54)), lw=.8, ms=6); lab(a, 159, T(57.4), "[Twinkle]"); lab(a, 159, T(66), "fraction bound =\nbound / (bound + free)", fontsize=7, linespacing=1.3); F.save(SUPP+"FigS06_binding_assay")
def mass():
    F, a = canvas(178, 84); T = lambda y: 84-y; y0 = T(48); lab(a, 48, T(5), "Single oligomers land on glass", fontweight="bold", fontsize=7.8); lab(a, 136, T(5), "Each landing gives one mass", fontweight="bold", fontsize=7.8)
    q = bez([(14, y0), (14, y0+44), (82, y0+44), (82, y0)]); a.add_patch(Polygon(q, fc="#E3EEF4", ec=INK, lw=.8, zorder=2)); a.add_patch(Polygon(bez([(20, y0+9), (22, y0+27), (32, y0+31), (38, y0+31)])[:, :], fc="none", ec="white", lw=3, alpha=.8, zorder=2.5, closed=False)); a.add_patch(Rectangle((6, y0-4), 84, 4, fc="#F4F7F9", ec=INK, lw=.7, zorder=3)); lab(a, 8, y0-7.2, "glass coverslip", ha="left", fontsize=6.6)
    a.add_patch(Polygon([(48, y0), (38, y0-30), (58, y0-30)], fc=DOM["cap"], ec="none", alpha=.22, zorder=3.5)); a.add_patch(Polygon([(48, y0), (43.5, y0-30), (52.5, y0-30)], fc=DOM["cap"], ec="none", alpha=.35, zorder=3.6)); lab(a, 60, y0-24, "laser, from below", ha="left", fontsize=6.6); [a.add_patch(Circle((48, y0), r, fc="none", ec=SUB, lw=.5, ls=(0, (2, 1.6)), zorder=3.8)) for r in (6.6, 8.6, 10.6)]; lab(a, 60.4, y0-9.5, "scattered light\nscales with mass", ha="left", fontsize=6.6, linespacing=1.15)
    ring_top(a, 48, y0+4.3, 2.9, z=6); ring_top(a, 33, y0+18, 3.3, z=6); ring_top(a, 62, y0+22, 3.3, z=6)
    def mono(x, y, r=1.7): blob(a, x, y, r, r*1.1, 0, DOM["helicase"], 7, lw=.5); blob(a, x, y+r*1.55, r*.8, r*.65, 0, DOM["RPD"], 6.9, lw=.45); blob(a, x, y+r*2.55, r*.5, r*.45, 0, DOM["ZBD"], 6.8, lw=.4)
    mono(26, y0+4); mono(70, y0+7); mono(73.6, y0+7); mono(47, y0+24); arrow(a, (93, T(40)), (102, T(40))); x = np.linspace(0, 16, 500); X = lambda v: 110+v*3.95; g = lambda m, s, h: h*np.exp(-(x-m)**2/2/s**2); b = T(68)
    for m, s, h, c in ((1.6, .5, 11, DOM["helicase"]), (6, .62, 31, DOM["RPD"]), (12, .85, 17, DOM["tail"])): a.fill_between(X(x), b, b+g(m, s, h), color=tint(c, .3), lw=0, zorder=3); a.plot(X(x), b+g(m, s, h), color=INK, lw=.8, zorder=4)
    a.plot([110, 110, 174], [T(24), b, b], color=INK, lw=.8, zorder=5); [(a.plot([X(v)]*2, [b, b-1.2], color=INK, lw=.7), lab(a, X(v), b-3.6, str(v))) for v in (2, 6, 12)]; lab(a, 142, T(76.5), "Apparent subunits per particle"); lab(a, 106, T(46), "Particles", rotation=90); mono(X(1.2), b+14.5, 1.4); mono(X(2.1), b+14.5, 1.4); ring_top(a, X(6), b+39.4, 4.1, z=6); ring_side(a, X(12)-3, b+27, 5.2, ang=0, z=6, tail=False); ring_side(a, X(12)+3, b+27, 5.2, ang=180, z=6, tail=False)
    lab(a, X(6)+9.4, b+39, "hexamer", ha="left", fontsize=6.6); lab(a, X(12)+.5, b+36, "two rings", fontsize=6.6); lab(a, X(1.65), b+22.6, "monomer,\ndimer", fontsize=6.6, linespacing=1.1); lab(a, 142, T(81.5), "Peaks are drawn for illustration, not measured.", fontsize=6, color=SUB); F.save(SUPP+"FigS09_mass_photometry_assay")
def bars(F, x, y, w, h, rows, order, xl, xlim, line=None):
    a = F.ax(x, y, w, h); strip(a, [reps(rows.loc[k]) for k in order], [C[k] for k in order], order); a.set_xlim(*xlim); a.set_xlabel(xl); 
    if line: a.axvline(line, color=INK, lw=.7, zorder=6)
    return a
VO = ["WT", "Δtail", "PPGG", "ΔZBD", "Δcap", "ΔCTT", "ΔPrimase"]
def maximum():
    m = pd.read_csv(DATA/"Maximum.csv"); m["label"] = m.label.str.strip(); g = dict(list(m.groupby("series"))); F = Fig(178, 60)
    for (k, z), x, l, o, t in zip(sorted(g.items(), key=lambda q: "nucleotide" not in q[0]), (19, 109), "AB", (NT, VO), ("WT, each nucleotide", "Constructs with UTP")):
        z = z.set_index("label"); F.head(x-13, 6, l, t); a = bars(F, x, 10, 52, 38, z, [q for q in o if q in z.index], "Highest mean fork unwound (%)", (0, 100)); a.text(1.16, 1.03, "at (mM)", transform=a.transAxes, ha="right", fontsize=6.4, color=SUB); [a.text(1.12, i, f"{z.loc[q].mM:g}", transform=a.get_yaxis_transform(), ha="right", va="center", fontsize=6.6) for i, q in enumerate(q for q in o if q in z.index)]
    F.save(SUPP+"Supp_maximum")
def relative():
    print(bv.groupby(["response", "relative", "reference", "mM"]).group.apply(list).to_string()[:900]); r = bv[(bv.response == "endpoint") & bv.relative]; F = Fig(178, 112); i = 0
    for ref, o, y, t in (("ATP", NT, 12, "WT unwinding, % of ATP at the same dose"), ("WT", VO, 66, "Construct unwinding, % of WT at the same dose")):
        for dose, x in ((.0625, 19), (2., 109)):
            z = r[(r.reference == ref) & np.isclose(r.mM, dose, rtol=.02)].set_index("group"); q = [k for k in o if k in z.index]; F.head(x-13, y-4, "ABCD"[i], ("62.5 µM" if dose < 1 else "2 mM")+(", each nucleotide" if ref == "ATP" else " UTP, each construct")); v = np.concatenate([reps(z.loc[k]) for k in q]); log = v.max() > 1000; a = bars(F, x, y, 60, 36, z, q, f"Fork unwound (% of {ref})"+(", log scale" if log else ""), (30, 4000) if log else (0, v.max()*1.06), 100); i += 1
            if log:
                a.set_xscale("log"); a.clear(); a.set_xscale("log"); a.grid(axis="x", color=GRID, lw=.5); a.set_axisbelow(True); a.axvline(100, color=INK, lw=.7)
                for j, k in enumerate(q): w = reps(z.loc[k]); a.errorbar(w.mean(), j, xerr=sem(w), marker=MK[k], ms=4.4, color=C[k], elinewidth=.9, capsize=1.8, zorder=4); a.scatter(w, j+np.linspace(-.24, .24, len(w)), s=8, fc=shades(C[k], len(w)), ec="none", zorder=3)
                a.set_yticks(range(len(q)), q); a.set_ylim(len(q)-.4, -.6); a.tick_params(axis="y", length=0); a.set_xlim(20, 5000); a.set_xticks([100, 1000], ["100", "1000"]); a.set_xlabel(f"Fork unwound (% of {ref}), log scale")
    F.save(SUPP+"Supp_relative_unwinding")
def assembly():
    d = pd.read_csv(DATA/"assembly_unwinding.csv").set_index("construct"); rf = pd.read_csv(ROOT/"paper/data/refit_comparison.csv").query("model == 'baseline+hill' and response == 'endpoint'").set_index("name"); v = pd.read_csv(DATA/"variants.csv"); z = v[(v.construct == "ΔZBD") & (v.utp_um >= 125)].fraction_unwound.dropna()*100; pl = {**{k: (rf.top[n], rf.top_se[n], rf.top_se[n]) for k, n in (("WT", "UTP"), ("Δtail", "Δtail"), ("PPGG", "PPGG"))}, "ΔZBD": (z.mean(), sem(z), sem(z))}; F = Fig(178, 54)
    for i, (t, xl, x) in enumerate((("Six-subunit particles, no ligand", "Particles (%)", 19), ("0.5 mM UTP", "Fork unwound (%)", 75), ("Plateau with UTP", "Fork unwound (%)", 131))):
        F.head(x-13 if i == 0 else x-5, 6, "ABC"[i], t); a = F.ax(x, 10, 42, 33)
        for j, k in enumerate(VO):
            r = d.loc[k]; m, e = (r.apo6_pct, r.apo_SE) if i == 0 else (r.endpoint_500uM_pct, r.endpoint_SE) if i == 1 else (pl[k][0], np.array(pl[k][1:])[:, None]) if k in pl else (np.nan, 0)
            if np.isnan(m): a.text(2, j, "falls as UTP rises" if k == "ΔPrimase" else "no response to UTP", va="center", fontsize=6.4, color=SUB)
            else: a.errorbar(m, j, xerr=None if np.size(e) == 1 and np.isnan(e) else e, marker=MK[k], ms=4.6, color=C[k], elinewidth=.9, capsize=1.8, zorder=4)
        a.set_yticks(range(7), VO if i == 0 else [""]*7); a.set_ylim(6.5, -.5); a.set_xlim(0, 100 if i else 60); a.tick_params(axis="y", length=0); a.grid(color=GRID, lw=.5); a.set_axisbelow(True); a.set_xlabel(xl)
    F.save(SUPP+"Supp_assembly")
def fits():
    D = refit.data(); F = Fig(178, 62); X = np.geomspace(.0625, 8, 200); cmp = pd.read_csv(ROOT/"paper/data/refit_comparison.csv")
    for i, (k, x) in enumerate(zip(("UTP", "Δtail", "PPGG"), (15, 72, 129))):
        c = C["WT" if k == "UTP" else k]; xx, y = D[k, "endpoint"]; a = F.ax(x, 12, 46, 36); g = cmp[(cmp.name == k) & (cmp.response == "endpoint")].set_index("model"); d = g.dAICc["hyperbola"]-g.dAICc["baseline+hill"]
        for m, s, cc in (("hyperbola", (0, (3, 2)), SUB), ("baseline+hill", "-", c)): a.plot(X, refit.M[m][0](X, *refit.fit(m, xx, y)["p"]), color=cc, ls=s, lw=1.4, zorder=3 if s == "-" else 2)
        series(a, xx, y, c); dose_axis(a); a.set_ylim(0, 100 if k == "Δtail" else 70 if k == "UTP" else 30); a.set_xlabel("UTP (mM)"); a.set_ylabel("Fork unwound (%)" if i == 0 else ""); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True); F.head(x-9 if i == 0 else x-5, 7, "ABC"[i], "WT" if k == "UTP" else k, c)
        a.text(.03, .97, f"ΔAICc = {d:.1f}" if abs(d) > .05 else "", transform=a.transAxes, va="top", fontsize=6.6)
    a = F.ax(15, 55, 150, 5); a.axis("off"); a.set(xlim=(0, 150), ylim=(0, 5)); a.plot([0, 7], [2.5]*2, color=INK, lw=1.4); a.text(8.5, 2.5, "floor + Hill", va="center"); a.plot([32, 39], [2.5]*2, color=SUB, lw=1.4, ls=(0, (3, 2))); a.text(40.5, 2.5, "hyperbola from zero (previous fit for Δtail and PPGG)     ΔAICc > 0 favors floor + Hill", va="center"); F.save(SUPP+"Supp_fit_comparison")
def geometry():
    """old Fig. 8B,C: contact frequencies and ring geometry from the archive tables, nucleotide colors"""
    c = pd.read_csv(DATA/"Fig8_contacts.csv"); g = pd.read_csv(DATA/"ring_geometry.csv"); src = ((True, C["GTP"], "o", "GTP"), (False, C["ATP"], "D", "ATP")); cap = ("F621", "K623", "L626", "F628")
    c["row"] = c.residue+"  "+c.type; o = c.groupby("row").pct.agg(["max", "sum"]).sort_values(["max", "sum"], ascending=False).index.tolist(); F = Fig(178, 104); F.head(3, 6, "A", "Contacts found in each pocket"); a = F.ax(34, 10, 48, 84)
    for i, r in enumerate(o):
        if r.split()[0] in cap: a.axhspan(i-.5, i+.5, color=tint(DOM["cap"], .8), lw=0, zorder=0)
        for m, col, mk, _ in src:
            v = c[(c.row == r) & (c.model == m)].pct
            if len(v): a.plot(v.iloc[0], i+(-.16 if m else .16), marker=mk, ms=4 if m else 3.7, color=col, mec="white", mew=.4, zorder=4, clip_on=False)
    a.set_yticks(range(len(o)), o); a.set_ylim(len(o)-.4, -.6); a.set_xlim(-3, 103); a.set_xlabel("Pockets with the contact (%)"); a.tick_params(axis="y", length=0); a.grid(axis="x", color=GRID, lw=.5); a.set_axisbelow(True)
    F.head(96, 6, "B", "Ring position over the base"); a = F.ax(108, 10, 62, 56); a.axhspan(0, 30, color="#EEF2F4", lw=0, zorder=0); a.text(7.05, 1.5, "parallel stacking (< 30°)", ha="right", fontsize=6.2, color=SUB); a.grid(color=GRID, lw=.5); a.set_axisbelow(True)
    for m, col, mk, _ in src:
        z = g[g.source.str.startswith("AF3") == m]; a.plot(z.centroid_A, z.interplanar_deg, ls="", marker=mk, ms=4 if m else 3.7, color=col, mec="white", mew=.4, zorder=4 if m else 5)
    a.text(3.35, 46, "F621", fontweight="bold", color=dark(DOM["cap"], .3)); a.text(5.45, 46, "F628", fontweight="bold", color=dark(DOM["cap"], .3)); a.set(xlim=(3, 7.1), ylim=(0, 75), xlabel="Ring centroid to base centroid (Å)", ylabel="Angle between ring and base (°)")
    F.f.legend([Line2D([], [], ls="", marker=mk, ms=4, color=col) for _, col, mk, _ in src], ["GTP, AlphaFold3 (24 pockets, 4 runs)", "ATP, cryo-EM 8E2L (5 pockets)"], loc="lower left", bbox_to_anchor=(.595, .12), frameon=False, fontsize=6.8, handletextpad=.4); F.save(SUPP+"Supp_pocket_contacts")
if __name__ == "__main__":
    for k in sys.argv[1:] or "binding mass maximum relative assembly fits geometry".split(): globals()[k]()
