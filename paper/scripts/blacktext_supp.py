#!/usr/bin/env python3
"""Black labels for every supplementary figure: all text goes to ink black, so the panels read the same.
Marks, lines and fills keep the paper palette; only text colour changes. Writes paper/figures/supp/btext/."""
from style import *
from lxml import etree
import re, subprocess
from recolor_supp import rgb
SUP = ROOT/"paper/figures/supp"; OUT_ = SUP/"btext"
def lum(c):
    r, g, b = rgb(c); return 0.2126*r+0.7152*g+0.0722*b
def run(name):
    t = etree.parse(str(SUP/f"{name}.svg")); r = t.getroot(); n = 0
    for e in r.iter():
        if not isinstance(e.tag, str): continue
        if not e.tag.endswith("}text"): continue
        def conv(v):
            v = v.lower()
            if not re.fullmatch("#[0-9a-f]{6}", v) or lum(v) > .8: return None     # a label on a dark mark stays legible
            return None if v == "#000000" else "#000000"
        for a in ("fill", "stroke", "stop-color", "flood-color"):
            w = conv(e.get(a) or "")
            if w: e.set(a, w); n += 1
        st = e.get("style")
        if st and "#" in st:
            def rep(m):
                nonlocal n; w = conv(m.group(0))
                if not w: return m.group(0)
                n += 1; return w
            e.set("style", re.sub(r"#[0-9a-fA-F]{6}", rep, st))
    OUT_.mkdir(exist_ok=True); t.write(str(OUT_/f"{name}.svg"), xml_declaration=True, encoding="utf-8"); return n
if __name__ == "__main__":
    names = sys.argv[1:] or sorted(p.stem for p in SUP.glob("*.svg"))
    tot = {k: run(k) for k in names}; print(" ".join(f"{k}:{v}" for k, v in tot.items()))
    subprocess.run(["node", str(Path(__file__).parent/"svg2pdf.js"), *[str(OUT_/f"{k}.svg") for k in names]], check=True)
    print(len(names), "figures with black labels written to", OUT_)
