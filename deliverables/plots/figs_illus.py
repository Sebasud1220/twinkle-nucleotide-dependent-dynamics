#!/usr/bin/env python3
"""Fig. 1 (constructs, assays) and the proposed model, as vector art. Usage: figs_illus.py [1 8]"""
from illus import *
def fig1():
    F, a = canvas(178, 150); T = lambda y: 150-y; F.head(3, 5, "A", "Human Twinkle constructs"); X0, W = 47, 126; sx = lambda r: X0+(r-32)/653*W
    rows = [("WT", "32–684"), ("ΔZBD", "171–684"), ("ΔPrimase", "add boundaries"), ("Δtail", "32–632"), ("PPGG", "P631G/P632G"), ("ΔPP", "define construct"), ("Δcap", "Δ623–632"), ("ΔCTT", "32–622")]
    for t, x, y, h in (("Zinc-binding-like", 101.5, 0, "center"), ("Primase-like domain", 266, 0, "center"), ("Linker", 373, 0, "center"), ("Helicase domain", 500, 0, "center"), ("Cap", 624, 0, "right"), ("Distal tail", 660, 0, "center")): lab(a, sx(x), T(10.9), t, fontsize=6.8, ha=h)
    for i, (k, r) in enumerate(rows):
        y = T(18.6+i*6.4); q = "add" in r or "define" in r; lab(a, 27, y+1.75, k, ha="right", fontweight="bold", fontsize=7.4, color=C[k]); lab(a, 29, y+1.75, r, ha="left", fontsize=6.4, color="#B3261E" if q else SUB)
        for n, p, e in SEG:
            gone = any(u <= p and e <= v for u, v in LOST[k]); a.add_patch(Rectangle((sx(p), y), sx(e)-sx(p), 3.5, fc="white" if gone else DOM[n], ec=SUB if gone else INK, lw=.45, ls=(0, (2.5, 2)) if gone else "-", zorder=2 if gone else 3))
        if k in ("PPGG", "ΔPP"): a.plot([sx(632)]*2, [y-.7, y+4.2], color=INK, lw=1.1, zorder=6)
        if i == 0: [lab(a, sx(r_), T(13.6), str(r_), fontsize=5.8, color=SUB) for r_ in (32, 171, 361, 385)]; [lab(a, sx(r_)+d, T(13.6), str(r_), fontsize=5.8, color=SUB) for r_, d in ((623, -1.6), (633, 1.9), (684, 0))]
    F.head(3, 74.5, "B", "Cap region"); s = "FNKNSLTFSIPP"; note = {0: "stacks on\nthe base", 2: "reaches the next\nsubunit", 5: "ribose\nside", 7: "base\nedge", 10: "cap edge"}
    for i, l in enumerate(s):
        x = 9+i*6.6; hot = i in (0, 2, 5, 7, 10, 11); a.add_patch(Rectangle((x, T(85)), 6.6, 6.4, fc=DOM["cap"] if hot else "white", ec=INK, lw=.5, zorder=3)); lab(a, x+3.3, T(81.8), l, fontweight="bold", fontsize=8.4); lab(a, x+3.3, T(87), str(621+i), fontsize=5.8, color=SUB)
        if i in note: lab(a, x+3.3+(3.3 if i == 10 else 0), T(91.2), note[i], fontsize=5.8, linespacing=1.05, va="center")
    F.head(97, 74.5, "C", "How a ring is drawn in this paper"); ring_top(a, 115, T(90.3), 6.7)
    for (n, t), y in zip((("helicase", "Helicase domain"), ("RPD", "Primase-like domain"), ("ZBD", "Zinc-binding-like domain"), ("cap", "Cap, over each nucleotide site"), ("tail", "Distal tail")), np.arange(80.5, 99, 4.3)): a.add_patch(Rectangle((134, T(y)-1.1), 3.4, 2.2, fc=DOM[n], ec=INK, lw=.4)); lab(a, 139, T(y), t, ha="left", fontsize=6.8)
    # ---- D unwinding assay
    F.head(3, 107, "D", "Fork unwinding: Cy5 fluorescence"); y = T(127)
    def fork(x, y, L=24, arm=17, up=9.5, cu=DNA1, cd=DNA1): strand(a, np.r_[bez([(x, y+2), (x+L, y+2)]), bez([(x+L, y+2), (x+L+3, y+2), (x+L+arm*.5, y+up*.55+2), (x+L+arm, y+up+2)])], -1, cu, z=6); strand(a, np.r_[bez([(x, y-2), (x+L, y-2)]), bez([(x+L, y-2), (x+L+3, y-2), (x+L+arm*.5, y-up*.55-2), (x+L+arm, y-up-2)])], 1, cd, z=4)
    fork(10, y); ring_side(a, 45.4, y+6.6, 6.2, ang=30, z=5); ball(a, 8.6, y+2, 1.6, tint(CY5, .35)); ball(a, 8.6, y-2, 1.6, QUE); lab(a, 5.2, y+5.6, "Cy5", ha="left", fontsize=6.6); lab(a, 5.2, y-5.6, "BHQ2", ha="left", fontsize=6.6); lab(a, 5.2, y-8.6, "quenched", ha="left", fontsize=6.2, color=SUB); lab(a, 24, y-5.6, "20 bp duplex", fontsize=6.6); lab(a, 24, y+9.5, "5′ poly(dT) arm", fontsize=6.6); a.plot([32, 38], [y+8.8, y+5.4], color=SUB, lw=.5, zorder=9); lab(a, 45, y-11, "3′ arm", fontsize=6.6, ha="right")
    arrow(a, (58, y), (71, y)); lab(a, 64.5, y+2.6, "+ NTP, Mg$^{2+}$", fontsize=6.4); lab(a, 64.5, y-2.7, "+ trap strand", fontsize=6.4)
    strand(a, bez([(78, y+6), (88, y+3), (95, y+9), (106, y+7)]), -1, tint(CY5, .15), z=6); ball(a, 76.6, y+6.4, 1.6, CY5, glow=True); lab(a, 77, y+12.6, "Cy5 on", fontsize=6.6, fontweight="bold"); lab(a, 98, y+11.6, "released strand", fontsize=6.4)
    strand(a, bez([(78, y-6), (104, y-6)]), -1, DNA1, z=6); strand(a, bez([(78, y-10), (104, y-10)]), 1, "#B9C3CA", z=6); ball(a, 76.6, y-6, 1.6, QUE); lab(a, 91, y-13.6, "trap-annealed strand", fontsize=6.4)
    # ---- E hydrolysis assay
    F.head(114, 107, "E", "NTP hydrolysis: phosphate release"); ring_top(a, 128, y+.5, 5.9); arrow(a, (117.5, y+10.5), (146, y+6.6), rad=-.32); ball(a, 116.5, y+11, 1.5, "#F0B93A"); lab(a, 119, y+13.8, "NTP", fontsize=6.8); ball(a, 148.6, y+6.4, 1.5, "#C9CDD1"); lab(a, 151.4, y+6.4, "NDP", ha="left", fontsize=6.8); arrow(a, (140, y+9.3), (146.6, y+1.4), rad=-.25); ball(a, 148.3, y+.4, 1.15, "#8E44AD"); lab(a, 151.4, y+.4, r"P$_\mathrm{i}$", ha="left", fontsize=7)
    arrow(a, (149, y-2.4), (149, y-6.4)); lab(a, 151, y-4.4, "malachite green", ha="left", fontsize=6.4)
    for i, c in enumerate(("#E9E3A5", "#CBD98A", "#9CC27A", "#5FA878", "#2C8C7C")): a.add_patch(Circle((140.5+i*5.2, y-10.4), 2.2, fc=c, ec=INK, lw=.5, zorder=5)); a.add_patch(Circle((140.5+i*5.2, y-10.4), 1.55, fc="none", ec="white", lw=.4, alpha=.7, zorder=6))
    lab(a, 151, y-14.6, "absorbance at 620 nm", fontsize=6.4); F.save("Fig1_constructs_assays")
def fig8():
    F, a = canvas(178, 128); T = lambda y: 128-y; y = T(28)
    step(a, 6, T(5.5), 1, "Loading (proposed)"); step(a, 64, T(5.5), 2, "Nucleotide site under the cap"); step(a, 125, T(5.5), 3, "Unwinding (proposed)")
    strand(a, bez([(6, y+14), (18, y+9), (26, y+3), (36, y+1.8)]), -1, DNA1, z=6); strand(a, bez([(6, y-14), (18, y-9), (26, y-3), (36, y-1.8)]), 1, DNA1, z=4); strand(a, bez([(36, y+1.8), (54, y+1.8)]), -1, DNA1, z=6, l=1.6); strand(a, bez([(36, y-1.8), (54, y-1.8)]), 1, DNA1, z=4, l=1.6)
    ring_side(a, 18.5, y+8.6, 6.6, ang=-26, z=5); lab(a, 4, y+17.2, "5′", fontsize=6.8); lab(a, 4, y-16.4, "3′", fontsize=6.8); lab(a, 34, y+12.6, "ring encircles the\n5′ strand", ha="left", fontsize=6.6, linespacing=1.1); lab(a, 45, y-6.2, "mtDNA fork", fontsize=6.6); arrow(a, (59.5, y-9), (66, y-9))
    # pocket close-up
    cx, cy, R = 91, y-1, 19.5; clip = Circle((cx, cy), R, fc="#FBFAF5", ec=INK, lw=.9, zorder=1); a.add_patch(clip); n0 = len(a.patches)
    blob(a, cx-13, cy-10, 14, 13, 15, DOM["helicase"], 2, n=2.3); blob(a, cx+15.5, cy-6, 10.5, 16, -8, tint(DOM["RPD"], .55), 2, n=2.3); [p.set_clip_path(clip) for p in a.patches[n0:]]
    lab(a, cx-7.5, cy-12, "own\nsubunit", fontsize=6.4); lab(a, cx+12.2, cy-10.5, "next\nsubunit", fontsize=6.4, linespacing=1.05)
    cap = bez([(cx-14.5, cy+3), (cx-12, cy+17), (cx+5, cy+18), (cx+9.5, cy+5)]); a.plot(cap[:, 0], cap[:, 1], color=INK, lw=6.4, zorder=5, solid_capstyle="round"); a.plot(cap[:, 0], cap[:, 1], color=DOM["cap"], lw=5.2, zorder=5.1, solid_capstyle="round"); lab(a, cx-3.1, cy+14.05, "cap", fontsize=5.4, fontweight="bold", color="white")
    def hexa(x, y_, r, ang, fc, z=7): t = np.radians(ang+60*np.arange(6)); a.add_patch(Polygon(np.c_[x+r*np.cos(t), y_+r*np.sin(t)], fc=fc, ec=INK, lw=.8, zorder=z, joinstyle="round")); a.add_patch(Circle((x, y_), r*.55, fc="none", ec=INK, lw=.5, zorder=z+.1))
    def rail(x, y_, w, fc): a.add_patch(FancyBboxPatch((x-w/2, y_-1.35), w, 2.7, boxstyle="round,pad=0,rounding_size=.9", fc=fc, ec=INK, lw=.8, zorder=7))
    rail(cx-1.2, cy+3.2, 8.4, "#F0C75A"); lab(a, cx-1.2, cy+3.2, "base", fontsize=6, zorder=9); rail(cx-1.2, cy+7.9, 6.8, tint(DOM["cap"], .45)); a.plot([cx-1.2, cx-1.2], [cy+9.2, cy+11.4], color=INK, lw=.9, zorder=5.05); lab(a, cx-1.2, cy+7.85, "F621", fontsize=6, zorder=9)
    [a.plot([cx-1.2+d]*2, [cy+4.8, cy+6.3], color=SUB, lw=.7, ls=(0, (1.4, 1.2)), zorder=6) for d in (-1.8, 0, 1.8)]
    hexa(cx-9.4, cy+3.8, 1.9, 0, tint(DOM["cap"], .45)); a.plot([cx-10, cx-11], [cy+5.7, cy+8.2], color=INK, lw=.9, zorder=5.05); lab(a, cx-9.2, cy+.75, "F628", fontsize=6.2); a.plot([cx-7.3, cx-5.7], [cy+3.5, cy+3.3], color=SUB, lw=.7, ls=(0, (1.4, 1.2)), zorder=6)
    a.plot([cx+3, cx+4.6], [cy+2.7, cy+.6], color=INK, lw=1, zorder=6); a.add_patch(Polygon([(cx+4.6, cy+1.3), (cx+6.5, cy-.1), (cx+5.7, cy-2.2), (cx+3.6, cy-2.2), (cx+2.8, cy-.1)], fc="#F0C75A", ec=INK, lw=.7, zorder=7)); px = [cx+1.8, cx-1.8, cx-5.4]; a.plot([cx+3.4]+px, [cy-2.4]+[cy-5.2]*3, color=INK, lw=1, zorder=6); [ball(a, p, cy-5.2, 1.45, "#E88B2E", z=7) for p in px]; [lab(a, p, cy-7.9, g, fontsize=6) for p, g in zip(px, "αβγ")]; ball(a, cx-3.6, cy-1.9, 1.05, "#5E6A72", z=7); lab(a, cx-6.9, cy-2.4, "Mg$^{2+}$", fontsize=5.8)
    kx, ky = cap[-9]; a.plot([kx, cx+12.2], [ky, cy+2.2], color=INK, lw=1, zorder=5.05); ball(a, cx+12.2, cy+2.2, .95, "#3558B0", z=8); a.plot([cx+12.9, cx+14.8], [cy+1.4, cy-.7], color=SUB, lw=.8, ls=(0, (1.4, 1.2)), zorder=6); ball(a, cx+15.2, cy-1.2, .95, "#C93A32", z=8); lab(a, cx+22, y+9.2, "K623", ha="left", fontsize=6.4); a.plot([cx+21.6, cx+13], [y+9, cy+2.6], color=SUB, lw=.5, zorder=9); lab(a, cx+22, y-1.6, "D613′ or\nD611′", ha="left", fontsize=6.4, linespacing=1.05); a.plot([cx+21.6, cx+16.4], [y-1.8, cy-1.2], color=SUB, lw=.5, zorder=9)
    e = cap[2]; hexs = [(cx-14.7, cy+2.2)]; a.add_patch(Polygon([(e[0]-2.4, e[1]-1.6), (e[0]-.6, e[1]-1.3), (e[0]-.5, e[1]-3.2), (e[0]-2, e[1]-4), (e[0]-3.3, e[1]-2.9)], fc=tint(DOM["cap"], .45), ec=INK, lw=.7, zorder=7)); lab(a, 60.5, y+10, "P631 packs on\nF621 strand;\nP632 exposed", ha="left", fontsize=6, linespacing=1.1, va="bottom"); a.plot([68, e[0]-2.8], [y+9.4, e[1]-2], color=SUB, lw=.5, zorder=9)
    # unwinding
    arrow(a, (115, y-9), (121.5, y-9)); strand(a, bez([(127, y+14), (136, y+9), (139, y+3), (147, y+1.8)]), -1, DNA1, z=6); strand(a, bez([(127, y-14), (137, y-10), (143, y-6), (149, y-1.8)]), 1, DNA1, z=4); strand(a, bez([(147, y+1.8), (173, y+1.8)]), -1, DNA1, z=6, l=1.6); strand(a, bez([(149, y-1.8), (173, y-1.8)]), 1, DNA1, z=4, l=1.6); ring_side(a, 140.4, y+4.6, 6.8, ang=-22, z=5); arrow(a, (152, y+8), (168, y+8), c=DOM["cap"], lw=1.8, ms=10); lab(a, 160, y+11, "translocation", fontsize=6.6); lab(a, 159, y-7, "distal tail\nlimits unwinding", fontsize=6.6, linespacing=1.1)
    a.plot([3, 175], [T(52)]*2, color=RULE, lw=.8); lab(a, 4, T(57), "What each construct does", ha="left", fontweight="bold", fontsize=7.8)
    ks = ["WT", "Δtail", "PPGG", "Δcap", "ΔCTT", "ΔZBD", "ΔPrimase"]; at = pd.read_csv(DATA/"ATPase.csv", encoding="utf-8-sig"); at = at[at["Fork DNA"] == "+"].set_index("Variant")["Mean pmol"]; hyd = (at/at["WT"]*100).round(0); unw = {"WT": 44, "Δtail": 72, "PPGG": 19, "Δcap": None, "ΔCTT": None, "ΔZBD": 28, "ΔPrimase": None}; note = {"WT": "hydrolyzes and\nunwinds", "Δtail": "unwinds most,\nhydrolyzes less", "PPGG": "both reduced", "Δcap": "hydrolyzes,\ndoes not unwind", "ΔCTT": "hydrolyzes,\ndoes not unwind", "ΔZBD": "hydrolyzes,\nunwinds less", "ΔPrimase": "75–89% unwound\nbelow 1 mM UTP"}
    for i, k in enumerate(ks):
        x = 27+i*22.6; ry = T(74.2); lab(a, x, T(61.8), k, fontweight="bold", fontsize=7.4, color=C[k])
        if k in ("ΔCTT", "ΔZBD"): ring_side(a, x-3.2, ry, 5.8, ang=0, z=3, k=k); ring_side(a, x+3.2, ry, 5.8, ang=180, z=3, k=k)
        else: ring_top(a, x, ry, 5.5, k)
        lab(a, x, T(87), {"ΔCTT": "~11–12 subunits", "ΔZBD": "~7 and ~13 subunits", "ΔPrimase": "no apo hexamer peak"}.get(k, "hexamer present"), fontsize=5.8, color=SUB)
        for yy, v, c, m in ((T(94), hyd[k], SUB, 215), (T(103), unw[k], C[k], 100)):
            a.add_patch(Rectangle((x-9, yy-1.6), 18, 3.2, fc="#F1F4F5", ec="none", zorder=2))
            if v is not None: a.add_patch(Rectangle((x-9, yy-1.6), 18*min(v, m)/m, 3.2, fc=c, ec="none", zorder=3)); lab(a, x+9, yy+3.1, f"{v:.0f}%", ha="right", fontsize=6.4)
            else: lab(a, x, yy, "no UTP response" if k != "ΔPrimase" else "falls with UTP", fontsize=5.8, color=SUB)
        lab(a, x, T(110.5), note[k], fontsize=6.4, linespacing=1.1)
    lab(a, 15.5, T(94), "ATP hydrolysis\n(% of WT,\n+DNA)", ha="right", fontsize=6, linespacing=1.1); lab(a, 15.5, T(103), "Unwinding\nplateau (UTP)", ha="right", fontsize=6, linespacing=1.1)
    lab(a, 4, T(121), "Steps 1 and 3 are a working model; they were not observed directly. Paired rings for ΔCTT and ΔZBD are one reading of the mass data; their orientation is unknown.\nHydrolysis was measured with ATP, unwinding with UTP.", ha="left", fontsize=6, color=SUB, linespacing=1.3); F.save("Fig8_model")
if __name__ == "__main__":
    for k in sys.argv[1:] or "18": globals()[f"fig{k}"]()
