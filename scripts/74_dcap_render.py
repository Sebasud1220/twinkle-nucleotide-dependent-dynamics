#!/usr/bin/env python3
"""Two rendered panels for the Δcap prediction: the ring face, and one nucleotide site, each beside the matched
wild-type prediction under one camera. Coordinates only: AlphaFold3 models, nothing moved.
Writes figures/variants/dcap/*.png. Idempotent; --force re-renders."""
import sys, argparse, importlib
from pathlib import Path
import numpy as np, pymol2
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT/"scripts"))
from config.project import *
pr = importlib.import_module("20_pocket_render")
OUT = ROOT/"figures/variants/dcap"; OUT.mkdir(parents=True, exist_ok=True)
SRC = {"WT": (ROOT/"inputs/af3/wt_6gtp_6mg/fold_wt_6gtp_6mg_model_0.cif", 31, "GTP"),
       "dcap": (ROOT/"inputs/af3/dcap_6gtp_6mg/fold_diff_6gtp_6mg_1_model_0.cif", None, "GTP")}   # PyMOL object names stay ASCII
DEL = (622, 632)
def off(tag, resi):                                            # file numbering -> human
    return resi+31 if SRC[tag][1] else (resi+31 if resi < DEL[0]-31 else resi+31+(DEL[1]-DEL[0]+1))

def renumber(cmd, obj, tag):
    cut = DEL[0]-31
    if SRC[tag][1]: cmd.alter(f"{obj} and polymer.protein", "resi=str(int(resi)+31)")
    else:                                                      # upper block first: renumbering the lower one would move into its range
        cmd.alter(f"{obj} and polymer.protein and resi {cut}-900", f"resi=str(int(resi)+{31+DEL[1]-DEL[0]+1})")
        cmd.alter(f"{obj} and polymer.protein and resi 1-{cut-1}", "resi=str(int(resi)+31)")
    cmd.sort()

def site(cmd, obj):
    """the chain whose Walker-A lysine holds a nucleotide, and that nucleotide's own and adjacent chain"""
    chains = [c for c in cmd.get_chains(obj) if cmd.count_atoms(f"{obj} and chain {c} and name CA") > 100]
    best = None
    for c in chains:
        n = cmd.count_atoms(f"byres ({obj} and resn GTP and name PB within 6 of ({obj} and chain {c} and resi 421 and name NZ))")
        if n: best = c; break
    tr = min((d for d in chains if d != best),
             key=lambda d: np.linalg.norm(np.array(cmd.get_coords(f"{obj} and chain {d} and resi 609 and name CZ"))[0]
                                          - np.array(cmd.get_coords(f"{obj} and chain {best} and resi 421 and name NZ"))[0]))
    return best, tr

def look(cmd, R, o, h): pr.set_cam(cmd, R, o, h, front=200, back=200)

def frame(X):
    c = X.mean(0); u, s, vt = np.linalg.svd(X-c); return c, vt

def ring(cmd, force=False):
    p = OUT/"ring_WT.png"
    if p.exists() and not force: return print("skip ring")
    for tag, (f, _, _) in SRC.items():
        cmd.load(str(f), tag); renumber(cmd, tag, tag)
        cmd.remove(f"{tag} and polymer.protein and resi 32-59+633-684")     # the parts every model leaves disordered
    cmd.align("dcap and name CA and resi 385-621", "WT and name CA and resi 385-621")
    X = np.array(cmd.get_coords("WT and name CA")); c, vt = frame(X)
    R = np.array([vt[0], vt[1], vt[2]])                                      # ring plane in view, axis toward the viewer
    pr.style(cmd); cmd.hide("everything"); cmd.show("cartoon", "polymer.protein"); cmd.show("spheres", "resn GTP+MG")
    cmd.set("sphere_scale", .4, "resn GTP+MG")
    for tag in SRC:
        cmd.color("grey70", tag)
        for reg, (a, b) in REGIONS.items(): cmd.color("r_"+reg, f"{tag} and resi {a}-{b}")
        cmd.color("n_GTP", f"{tag} and resn GTP"); cmd.color("c_MG", f"{tag} and resn MG")
    for tag in SRC:
        cmd.disable("all"); cmd.enable(tag); look(cmd, R, c, 188)
        cmd.ray(1400, 1400); cmd.png(str(OUT/f"ring_{tag}.png"), dpi=600)
    print("wrote ring_WT.png, ring_dcap.png")

def pocket(cmd, force=False):
    p = OUT/"pocket_WT.png"
    if p.exists() and not force: return print("skip pocket")
    cmd.delete("all")
    keep = {}
    for tag, (f, _, _) in SRC.items():
        cmd.load(str(f), tag); renumber(cmd, tag, tag); cis, tr = site(cmd, tag); keep[tag] = (cis, tr)
        cmd.create(f"{tag}_cis", f"{tag} and polymer.protein and chain {cis}"); cmd.create(f"{tag}_tr", f"{tag} and polymer.protein and chain {tr}")
        cmd.create(f"{tag}_ntp", f"byres ({tag} and resn GTP and name PB within 6 of ({tag} and chain {cis} and resi 421 and name NZ))")
        cmd.create(f"{tag}_mg", f"({tag} and resn MG) within 4 of {tag}_ntp"); cmd.delete(tag)
    cmd.align("dcap_cis and name CA and resi 385-621", "WT_cis and name CA and resi 385-621")
    for o in ("dcap_tr", "dcap_ntp", "dcap_mg"): cmd.matrix_copy("dcap_cis", o)
    pr.style(cmd); cmd.hide("everything")
    base = np.array(cmd.get_coords("WT_ntp and name N9+C8+N7+C5+C6+N1+C2+N3+C4")); c, vt = frame(base)
    f1 = np.array(cmd.get_coords("WT_cis and resi 621 and name CG+CD1+CD2+CE1+CE2+CZ")).mean(0)
    n = vt[2]; n = n if (f1-c)@n > 0 else -n
    lid = np.array(cmd.get_coords("WT_cis and resi 628 and name CZ")).mean(0)
    x = (lid-c)-((lid-c)@n)*n; x /= np.linalg.norm(x); R = np.array([x, n, np.cross(x, n)])
    for tag in ("WT", "dcap"):
        cmd.show("cartoon", f"{tag}_cis or {tag}_tr"); cmd.set("cartoon_transparency", .55, f"{tag}_cis or {tag}_tr")
        cmd.color("c_CIS", f"{tag}_cis"); cmd.color("c_TRANS", f"{tag}_tr")
        res = "421+445+516+558+601+621" + ("+623+626+628" if tag == "WT" else "+634+635")
        cmd.show("sticks", f"{tag}_cis and resi {res} and not (name C+N+O)")
        cmd.color("r_helicase", f"{tag}_cis and resi {res} and elem C")
        cmd.color("r_cap", f"{tag}_cis and resi 623-632"); cmd.color("r_tail", f"{tag}_cis and resi 633-645")   # cap green, distal tail salmon, in both panels
        cmd.show("sticks", f"{tag}_tr and resi 607+609+611+613 and not (name C+N+O)"); cmd.color("c_TRANS", f"{tag}_tr and elem C")
        cmd.show("sticks", f"{tag}_ntp"); cmd.show("spheres", f"{tag}_mg"); cmd.color("n_GTP", f"{tag}_ntp and elem C"); cmd.color("c_MG", f"{tag}_mg")
        for e, k in (("N", "N"), ("O", "O"), ("P", "P")): cmd.color("c_"+k, f"({tag}_ntp or {tag}_cis or {tag}_tr) and elem {e}")
    for tag in ("WT", "dcap"):
        cmd.disable("all"); [cmd.enable(o) for o in (f"{tag}_cis", f"{tag}_tr", f"{tag}_ntp", f"{tag}_mg")]
        look(cmd, R, c+R.T@np.array([1.0, 1.5, 0]), 31)
        cmd.ray(1400, 1150); cmd.png(str(OUT/f"pocket_{tag}.png"), dpi=600)
    print("wrote pocket_WT.png, pocket_dcap.png")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--force", action="store_true"); A = ap.parse_args()
    with pymol2.PyMOL() as pm:
        cmd = pm.cmd; ring(cmd, A.force); pocket(cmd, A.force)
