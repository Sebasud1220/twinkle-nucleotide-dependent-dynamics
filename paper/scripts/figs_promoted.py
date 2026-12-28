#!/usr/bin/env python3
"""Main-figure renderings of the supplementary figures that the two-paper split promotes.

A supplementary figure is drawn for a supplementary page. These two are archive vectors on
canvases 280 and 318 mm wide carrying 10 pt labels, so the document scales them down and the
type lands near 6 pt, or under 5 pt for the tall one. Every figure drawn for this paper carries
7 pt labels (style.py), so this scales the type up by exactly what the document will scale the
canvas down, and renders from the colour version rather than the black-text one, because a main
figure keeps the paper's ink.

Scaling type in a converted vector moves text that was placed by hand: these files split a
legend row such as "UTP + ssDNA (1)" into three text elements at fixed x, and right-align the
y-axis numbers by their x. So each element's alignment is worked out first, from the file
itself, and kept: a row reflows from its left edge, a column of numbers keeps its right edge,
a centred label keeps its centre. Widths come from Liberation Sans, which is metrically the
same as the Arial these files ask for.

Writes paper/figures/promoted/<stem>.{svg,pdf,png} and sizes.json, which build_split.py reads
to embed each figure at the width it was scaled for. Usage: figs_promoted.py [--force]
"""
import json, re, subprocess, sys
from pathlib import Path
from lxml import etree
from PIL import ImageFont

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT/"paper/figures/supp"            # the colour renderings, before blacktext_supp.py
OUT = ROOT/"paper/figures/promoted"
PT = 7.0                                   # style.py: "font.size": 7 for every main figure
MAIN_W, PAGE_H = 178.0, 220.0              # the width a main figure uses, and the height one may fill
ROW_GAP = 18.0                             # pt: a wider gap than this starts a new row, not the same label
TOL = 1.5                                  # pt: how near two edges must be to count as one column

JOBS = {"FigS07": "Figure 3, from Supplementary Figure S7",
        "FigS11": "Figure 2, from Supplementary Figure S17"}
FONTS = {(0, 0): "LiberationSans-Regular", (1, 0): "LiberationSans-Bold",
         (0, 1): "LiberationSans-Italic", (1, 1): "LiberationSans-BoldItalic"}
FDIR = Path("/usr/share/fonts/truetype/liberation")
SVG = "{http://www.w3.org/2000/svg}"
mm = lambda pt: pt/72*25.4


def width(s, size, bold, italic):
    """advance width in pt; the font is loaded large and divided back for sub-point accuracy"""
    f = ImageFont.truetype(str(FDIR/f"{FONTS[(bold, italic)]}.ttf"), int(size*64))
    return f.getlength(s)/64


def anchors(els):
    """how each text element is aligned, inferred from the file: 'row', 'right', 'center' or 'left'"""
    rows, out = {}, {}
    for e in els:                                           # a row is one baseline, elements close together
        rows.setdefault((e["t"], round(e["y"], 1)), []).append(e)
    for key, row in rows.items():
        row.sort(key=lambda e: e["x"])
        run = [row[0]]
        for a, b in zip(row, row[1:]):
            if b["x"] - (a["x"] + a["w"]) <= ROW_GAP: run.append(b)
            else: run = [b]
            for e in run: e["run"] = run
        for e in row: e.setdefault("run", [e])
    singles = [e for e in els if len(e["run"]) == 1]
    for kind, edge in (("right", lambda e: e["x"] + e["w"]), ("center", lambda e: e["x"] + e["w"]/2)):
        col = {}
        for e in singles: col.setdefault(round(edge(e)/TOL), []).append(e)
        for group in col.values():                          # two or more sharing an edge, of differing width
            if len(group) > 1 and max(e["w"] for e in group) - min(e["w"] for e in group) > TOL:
                for e in group: out.setdefault(id(e), kind)
    for e in els:
        if len(e["run"]) > 1: out[id(e)] = "row"
        out.setdefault(id(e), "left")
    return out


def rescale(stem):
    """type scaled so it reads at PT once the document has scaled the canvas into the page"""
    tree = etree.parse(str(SRC/f"{stem}.svg")); root = tree.getroot()
    w, h = (float(root.get(a).rstrip("pt")) for a in ("width", "height"))
    scale = min(MAIN_W/mm(w), PAGE_H/mm(h))                 # how far the document shrinks this canvas
    els = []
    for e in root.iter(SVG+"text"):
        s = "".join(e.itertext()); size = float(e.get("font-size", 10))
        bold = int("bold" in (e.get("font-weight") or "")); italic = int("italic" in (e.get("font-style") or ""))
        els.append(dict(e=e, x=float(e.get("x", 0)), y=float(e.get("y", 0)), t=e.get("transform", ""),
                        size=size, w=width(s, size, bold, italic), bold=bold, italic=italic))
    k = PT/(max(e["size"] for e in els)*scale)              # the largest label sets it; the rest keep their ratio
    how = anchors(els); over = 0.0
    for e in els:
        a = how[id(e)]
        x = (e["run"][0]["x"] + k*(e["x"] - e["run"][0]["x"]) if a == "row" else
             e["x"] + e["w"] - k*e["w"] if a == "right" else
             e["x"] + (1-k)*e["w"]/2 if a == "center" else e["x"])
        e["e"].set("x", f"{x:.6g}"); e["e"].set("font-size", f"{e['size']*k:.4g}")
        over = max(over, x + k*e["w"] - w)
    OUT.mkdir(parents=True, exist_ok=True); tree.write(str(OUT/f"{stem}.svg"), xml_declaration=True, encoding="utf-8")
    return dict(width_mm=round(mm(w)*scale, 1), height_mm=round(mm(h)*scale, 1), type_pt=round(PT, 2),
                type_before_pt=round(max(e["size"] for e in els)*scale, 2),
                past_right_edge_pt=round(max(over, 0), 1), becomes=JOBS[stem])


def main():
    force = "--force" in sys.argv
    meta = json.loads((OUT/"sizes.json").read_text()) if (OUT/"sizes.json").exists() else {}
    todo = [k for k in JOBS if force or not (OUT/f"{k}.png").exists()]
    for stem in todo: meta[stem] = rescale(stem)
    if todo:
        subprocess.run(["node", str(Path(__file__).parent/"svg2pdf.js"), *[str(OUT/f"{k}.svg") for k in todo]], check=True)
        (OUT/"sizes.json").write_text(json.dumps(meta, indent=1, sort_keys=True)+"\n")
    for k, v in sorted(meta.items()):
        print(f"{k}: {v['width_mm']}x{v['height_mm']} mm, labels {v['type_before_pt']} -> {v['type_pt']} pt, "
              f"{v['past_right_edge_pt']} pt past the right edge  ({v['becomes']})")


if __name__ == "__main__":
    main()
