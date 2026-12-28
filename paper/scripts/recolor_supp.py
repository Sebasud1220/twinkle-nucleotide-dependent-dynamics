#!/usr/bin/env python3
"""Recolor archive SVGs to the paper palette. Geometry and data are untouched; only colors and replicate-dot opacity change.
Each old color is matched to 'base color + tint or shade', and the same tint or shade is applied to the new base."""
from style import *; from lxml import etree; import re, json
SRC = ROOT/"inputs/paper_archive/SVG"; rgb = lambda h: np.array(mpl.colors.to_rgb(h))
CONS = {"#25394b": "WT", "#008569": "Δtail", "#1266af": "PPGG", "#5ca4cf": "ΔZBD", "#db8700": "Δcap", "#bc4507": "ΔCTT", "#92548d": "ΔPrimase", "#55555a": "K623A"}; NUCS = {"#1266af": "ATP", "#008569": "GTP", "#bc4507": "UTP", "#855597": "CTP", "#92548d": "CTP"}
FILES = {**{k: CONS for k in ("FigS07", "FigS08", "FigS10", "FigS11", "FigS21", "FigS22", "Supp_Apo_25", "Supp_Apo_50", "Supp_Apo_100", "Supp_Apo_200", "Supp_Ligand_50", "Supp_Ligand_100")}, **{k: NUCS for k in ("FigS02", "FigS03", "FigS04", "FigS05", "FigS19")}, "S20_ligands": {"#25394b": "WT", "#1266af": "UTP", "#92548d": "ΔPrimase"}}
KEEP = {"#192d3c", "#ffffff", "#d2dce1", "#d5dfe3", "#c7d0d8", "#d5dfe3", "#abbac0"}
def match(c, M):
    """(base, kind, amount) that reproduces c, or None"""
    best = (9,)
    for b in M:
        B, X = rgb(b), rgb(c)
        for kind, end in (("tint", np.ones(3)), ("dark", np.zeros(3))):
            d = end-B; t = float(np.clip((X-B)@d/(d@d), 0, .92 if kind == "tint" else .6)); best = min(best, (float(np.abs(B+t*d-X).max()), b, kind, t))
    return best if best[0] < .014 else None
def new(c, M):
    if c in KEEP: return c
    m = match(c, M) if M else None
    if m is None: return c
    n = C[M[m[1]]]; return (tint if m[2] == "tint" else dark)(n, m[3])
def by_panel(r, log):
    """S10 and S11 mixed tints of several hues inside one panel: give each panel one construct color, keeping each line's strength"""
    import copy; T = []; num = lambda e, k: float(re.split(r"[ ,]+", re.search(r"matrix\(([^)]+)\)", e.get("transform"))[1].strip())[k])
    for e in r.iter("{*}text"):
        k = next((k for k in CON if "".join(e.itertext()).replace("\xa0", " ").strip().startswith(k)), None)
        if k and e.get("font-weight") == "bold": T.append((num(e, 5)+float(e.get("y")), k))
    T.sort(); H = float(r.get("viewBox").split()[3])
    for e in r.iter("{*}path", "{*}text"):
        if e.tag.endswith("text") and e.get("font-weight") != "bold": continue
        y = num(e, 5)+(float(e.get("y")) if e.tag.endswith("text") else 0); own = [k for q, k in T if q <= y+1]
        for a in ("fill", "stroke"):
            v = (e.get(a) or "").lower()
            if not re.fullmatch("#[0-9a-f]{6}", v) or v in KEEP or not own: continue
            m = match(v, {**CONS, "#192d3c": "WT"}); s = m[3] if m and m[2] == "tint" else (mpl.colors.rgb_to_hsv(rgb(v))[2] if m is None else 0); e.set(a, tint(C[own[-1]], min(s, .72))); log[v] = e.get(a)
def tidy(r):
    """rejoin words split by the old export ('T' + 'rap') and restore hyphens"""
    p = None
    for e in list(r.iter("{*}text")):
        s = "".join(e.itertext())
        if "\xad" in s: [c.clear() for c in list(e)]; e.text = s.replace("\xad", "-"); s = e.text
        if p is not None and p.get("y") == e.get("y") and re.fullmatch(r"\s*.*U?T", "".join(p.itertext())) and s[:1] in "rP" and len(s) > 1 and p.get("font-size") == e.get("font-size"): e.text = "".join(p.itertext())+s; [e.remove(c) for c in list(e)]; e.set("x", p.get("x")); p.getparent().remove(p)
        p = e
def run(name, M):
    t = etree.parse(str(SRC/f"{name}.svg")); r = t.getroot(); log = {}
    tidy(r)
    if name in ("FigS10", "FigS11"): by_panel(r, log); M = {}
    for e in r.iter():
        if not isinstance(e.tag, str): continue
        txt = "".join(e.itertext()).replace("\xa0", " ").strip() if e.tag.endswith("}text") else ""
        for a in ("fill", "stroke"):
            v = (e.get(a) or "").lower()
            if not re.fullmatch("#[0-9a-f]{6}", v): continue
            w = new(v, M)
            if name == "S20_ligands" and txt == "PPGG": w = C["PPGG"]
            if txt and w != v: w = w if mpl.colors.rgb_to_hsv(rgb(w))[2] < .62 or txt.startswith(tuple("ΔPW")) else dark(w, .15)
            e.set(a, w); log[v] = w
        if e.get("fill-opacity") == ".451004": e.set("fill", tint(e.get("fill"), .45)); del e.attrib["fill-opacity"]      # replicate dots: one solid lighter shade
    un = [k for k, v in log.items() if k == v and k not in KEEP]; o = {**{"FigS02": "FigS02_trap"}, "S20_ligands": "FigS20_ligands"}.get(name, name); t.write(str(OUT/"supp"/f"{o}.svg"), xml_declaration=True, encoding="utf-8"); print(f"{o:22s} changed {sum(k != v for k, v in log.items()):3d}  unmatched {un}")
if __name__ == "__main__":
    (OUT/"supp").mkdir(exist_ok=True); [run(k, M) for k, M in FILES.items()]
