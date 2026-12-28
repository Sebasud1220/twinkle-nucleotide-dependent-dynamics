#!/usr/bin/env python3
"""Recover Fig. 6 (DNA binding) values from the vector figure; the archive has no table for it. Pixel->data uses the axis tick labels."""
import re, sys; from pathlib import Path; from lxml import etree as E; import numpy as np, pandas as pd
R = Path(__file__).resolve().parents[2]; f = R/"inputs/paper_archive/SVG/Fig06.svg"; root = E.parse(str(f)).getroot(); col = {"#192d3c": "WT", "#25394b": "WT", "#bc4507": "ΔCTT", "#5ca4cf": "ΔZBD", "#1266af": "PPGG", "#db8700": "Δcap"}
num = re.compile(r"-?\d*\.?\d+(?:e-?\d+)?"); items = []
for e in root:
    t = e.tag.split("}")[-1]
    if t == "path":
        m = list(map(float, num.findall(e.get("transform", "matrix(1,0,0,1,0,0)")))); d = e.get("d"); items.append((t, m, d, e.get("fill"), e.get("stroke"), e.get("stroke-width")))
    elif t == "text": items.append((t, e.get("transform"), "".join(e.itertext()), e.get("x"), e.get("y"), e.get("font-size")))
K = 1.3199999; XPX = 35.97790; PAN = {"fork": 85.3685, "ssDNA": 300.1495, "dsDNA": 514.9305}      # px per 100 nM; px of 0 nM per panel
UP, DOWN = (183.35407, 53.20128/0.4), (364.8, 54.41568/0.2)                                           # (px of 0, px per 1.0) for the full and the expanded row
def pts(d):
    """absolute points of an M/L/H/V path (as written by the exporter)"""
    out, x, y, c = [], 0, 0, None
    for tok in re.findall(r"[MLHVZ]|-?\d*\.?\d+(?:e-?\d+)?", d):
        if tok in "MLHVZ": c = tok; buf = []; continue
        buf.append(float(tok))
        if c == "H": x = buf.pop(); out.append((x, y))
        elif c == "V": y = buf.pop(); out.append((x, y))
        elif len(buf) == 2: x, y = buf; buf = []; out.append((x, y))
    return np.array(out)
def main():
    zero = [m[5] for t, m, d, fi, st, w in items if t == "path" and st == "#c7d0d8" and "H" in d]; zu, zd = min(zero), max(zero); rows, bars, curves = [], [], []
    for it in items:
        if it[0] != "path": continue
        _, m, d, fi, st, w = it; a, tx, ty = m[0], m[4], m[5]
        if fi in col and d.startswith("M0 0C0-.932-.756"): rows.append((col[fi], tx-1.688*a, ty))
        elif st in col and w == ".64" and re.fullmatch(r"M0(?: ?-?[\d.]+)?V[-\d. ]+Z?", d): p = pts(d); y = ty-p[:, 1]*a; bars.append((col[st], tx, y.min(), y.max()))
        elif st in col and w == "1.067": p = pts(d); curves.append((col[st], tx+p[:, 0]*a, ty-p[:, 1]*a))
    pan = lambda x: min(PAN, key=lambda k: 0 if -3 <= x-PAN[k] <= 150 else 1e9); out = []
    for s, x, y in rows:
        k = pan(x); up = y < 260; z, sc = (zu, UP[1]) if up else (zd, DOWN[1]); e = [(b[3]-b[2])/2/sc for b in bars if b[0] == s and abs(b[1]-x) < .25 and (b[2] < 260) == up and b[2]-.3 <= y <= b[3]+.3]
        nM = (x-PAN[k])/XPX*100
        if -.8 < nM < 405: out.append(dict(substrate=k, construct=s, row="full" if up else "expanded", nM=nM, bound=(z-y)/sc, se=max(e) if e else np.nan))
    d = pd.DataFrame(out); d.round(4).to_csv(R/"paper/data/binding_points.csv", index=False); c = []
    for s, x, y in curves:
        if y.min() < 260:
            k = pan(x[0]); c += [dict(substrate=k, construct=s, nM=(a-PAN[k])/XPX*100, bound=(zu-b)/UP[1]) for a, b in zip(x[::4], y[::4])]
    c = pd.DataFrame(c).sort_values(["substrate", "construct", "nM"]); c.round(4).to_csv(R/"paper/data/binding_curves.csv", index=False)
    u = d[d.row == "full"]; print(zu, zd, len(d), len(c)); print(u.pivot_table(index="nM", columns=["substrate", "construct"], values="bound").round(3).to_string()[:3500]); print("curve ends", c.groupby(["substrate", "construct"]).bound.last().round(3).to_dict())
main()
