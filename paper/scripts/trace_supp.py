#!/usr/bin/env python3
"""Image-only supplementary figures -> vector outlines in the paper palette. Shapes are traced, so label text becomes outlines; no data are re-estimated.
A true rebuild needs the source tables. Usage: trace_supp.py N"""
from style import *; from PIL import Image; import vtracer, tempfile, os
IMG = Path(sys.argv[2]); n = int(sys.argv[1]); OUTN = {12: "FigS12_equilibrium", 13: "FigS13_quotients", 14: "FigS14_ligands", 15: "FigS15_alanine", 16: "FigS16_profile", 17: "FigS17_distance", 18: "FigS17_conservation", 19: "FigS18_pocket_map"}[n]
im = Image.open(IMG/f"image{n}.png").convert("RGB")
if n == 19: im = im.crop((0, round(im.height*.093), im.width, im.height))      # drop the title; the legend carries it
a = np.asarray(im).astype(float)/255; h = mpl.colors.rgb_to_hsv(a); sat = h[..., 1]; H = h[..., 0]*360; out = a.copy()
from scipy.ndimage import minimum_filter
light = minimum_filter(h[..., 2], 9) > .47                                        # true mid-blue marks, not the soft edges of dark ink
def swap(lo, hi, old, new, smin=.12, only=None):
    """replace one hue range; anti-aliased pixels keep their coverage"""
    m = (H >= lo) & (H < hi) & (sat > smin)
    if only is not None: m &= only
    o = np.array(mpl.colors.to_rgb(old)); w = np.array(mpl.colors.to_rgb(new)); c = np.clip(((1-a)@(1-o))/((1-o)@(1-o)), 0, 1.15)[..., None]; out[m] = np.clip(1-c*(1-w), 0, 1)[m]
if n in (12, 13, 14): swap(60, 90, "#96B218", C["Δtail"]); swap(0, 30, "#C0503C", C["ΔCTT"]); swap(188, 197, "#77B6C8", C["ΔZBD"], .3); swap(198, 206, "#45778D", C["PPGG"], .1, light)
if n == 19:
    m = (H < 16) & (sat > .3) & (h[..., 2] > .25); m &= minimum_filter((sat > .3).astype(float), 5) > 0; o = np.array(mpl.colors.to_rgb("#EE8D7E")); k_ = np.clip(h[..., 2]/o.max(), 0, 1)[..., None]; big = (np.abs(a-o).max(-1) < .06); from scipy.ndimage import binary_opening, binary_dilation; box = binary_dilation(binary_opening(big, np.ones((9, 9))), np.ones((23, 23))); out[m & box] = (np.array(mpl.colors.to_rgb(tint(C["Δcap"], .5)))*k_)[m & box]
k = max(1, round(3200/im.width)); im = Image.fromarray((out*255).round().astype("uint8")).resize((im.width*k, im.height*k), Image.LANCZOS); f = tempfile.mktemp(suffix=".png"); im.save(f); o = OUT/"supp"/f"{OUTN}.svg"
vtracer.convert_file(f, str(o), vtracer.Config(hierarchical="stacked", mode="spline", filter_speckle=3, color_precision=6, layer_difference=24, corner_threshold=60, length_threshold=3.5, splice_threshold=45, path_precision=1)); os.remove(f)
s = o.read_text(); W = 178/25.4*72; j = s.index("<svg"); s = s[:j]+f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.1f}pt" height="{W*im.height/im.width:.1f}pt" viewBox="0 0 {W:.2f} {W*im.height/im.width:.2f}">'+s[s.index(">", j)+1:]; i = s.index(">", s.index("<svg"))+1; s = s[:i]+f'<g transform="scale({W/im.width:.6f})">'+s[i:].replace("</svg>", "</g></svg>"); o.write_text(s); print(OUTN, len(s)//1000, "kB")
