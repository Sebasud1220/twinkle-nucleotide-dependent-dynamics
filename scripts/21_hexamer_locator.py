#!/usr/bin/env python3
"""Hexamer locator panel (AF3 GTP model_3), coloured by the Fig. 1a domain scheme. Residues with mean pLDDT < 50 (32-59, 633-684) are not drawn."""
import sys, json; from pathlib import Path
import numpy as np, pymol2
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).parent))
from importlib import import_module; pr = import_module("20_pocket_render"); from config.project import *
px = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
with pymol2.PyMOL() as p:
    cmd = p.cmd; pr.style(cmd); r = pr.medoid("GTP_m3"); cmd.load(pr.SRC["GTP"][0], "hexa"); cmd.alter("hexa and polymer.protein", "resi=str(int(resi)+31)"); cmd.sort()
    for q, aa in ((421, "LYS"), (621, "PHE"), (632, "PRO")): assert cmd.count_atoms(f"hexa and polymer.protein and resi {q} and name CA and resn {aa}") == 6, "numbering"
    cmd.remove("polymer.protein and not resi 60-632"); cmd.hide("everything"); cmd.show("cartoon", "polymer.protein")
    for k, (a, b) in REGIONS.items(): cmd.color("r_"+k, f"polymer.protein and resi {a}-{b}")
    cmd.set("cartoon_side_chain_helper", 0); cmd.create("cap", "polymer.protein and resi 621-632"); cmd.color("r_cap", "cap"); cmd.hide("everything", "cap"); cmd.show("cartoon", "cap"); cmd.cartoon("tube", "cap"); cmd.set("cartoon_tube_radius", .95, "cap"); cmd.show("spheres", "resn GTP"); cmd.color("n_GTP", "resn GTP"); cmd.set("sphere_scale", 1, "resn GTP"); cmd.set("ray_trace_gain", .02); cmd.set("fog", .35)
    ch = [c for c in cmd.get_chains("polymer.protein")]; X = np.array([pr.xyz(cmd, f"chain {c} and resi 385-622 and name CA").mean(0) for c in ch]); c0 = X.mean(0); V = np.linalg.svd(X-c0)[2]; ax = V[2]
    rpd = pr.xyz(cmd, "resi 171-360 and name CA").mean(0); ax = ax if (rpd-c0)@ax < 0 else -ax      # look onto the motor (C-terminal) face
    n = pr.xyz(cmd, f"chain {r.cis} and resi 421 and name CA").mean(0)-c0; n -= (n@ax)*ax; xh = n/np.linalg.norm(n); R = np.array([xh, np.cross(ax, xh), ax])
    A = pr.xyz(cmd, "polymer.protein"); q = (A-c0)@R.T; H = float(np.abs(q[:, :2]).max()*2*1.03); pr.set_cam(cmd, R, c0, H, float(q[:, 2].max()+5), float(-q[:, 2].min()+5))
    out = pr.OUT/"panels/hexamer"; cmd.ray(px, px); cmd.png(str(out)+".png", dpi=600)
    poc = pr.xyz(cmd, "byres (resn GTP and name PB within 7 of (chain %s and resi 421 and name NZ))" % r.cis)
    json.dump(dict(model="GTP_m3", pocket=pr.project(poc.mean(0), R, c0, H, 1)[0], height_A=H, cis=r.cis, trans=r.trans), open(str(out)+".json", "w")); 
    if px >= 1500: cmd.save(str(pr.OUT/"sessions/hexamer.pse"))
