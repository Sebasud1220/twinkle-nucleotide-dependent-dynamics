#!/usr/bin/env python3
"""Render static catalytic-pocket panels (PyMOL) for the manuscript.

Every panel is a real coordinate set: an AF3 model, or cryo-EM entry 8E2L. The one exception is dGTP, which is the
AF3 GTP pocket with the 2'-OH deleted (nothing moved) and is labelled "modelled" everywhere it is used.
All pockets are superposed on one frame (P-loop + motor CA) and drawn with one camera.
Writes figures/pocket/panels/*.png, matching *.json (2D position of every labelled atom), and .pse sessions.
"""
import json, sys, argparse
from pathlib import Path
import numpy as np, pandas as pd, gemmi, pymol2
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); from config.project import *
OUT = ROOT/"figures/pocket"
AF = lambda d, i: str(ROOT/f"inputs/af3/{d}/fold_{d}_model_{i}.cif")
SRC = {  # tag: file, residue offset (human = file + offset), nucleotide resname, model tag in pockets.csv, colour key
    "GTP":  (AF("wt_6gtp_6mg", 3), 31, "GTP", "GTP_m3", "GTP"),
    "GTPalt": (AF("wt_6gtp_6mg", 0), 31, "GTP", "GTP_m0", "GTP"),
    "dGTP": (AF("wt_6gtp_6mg", 3), 31, "GTP", "GTP_m3", "dGTP"),
    "CTP":  (AF("wt_6ctp_6mg", 3), 31, "CTP", "CTP_m3", "CTP"),
    "UTP":  (AF("wt_6utp_6mg_fork", 0), 31, "UTP", "UTP_fork_m0", "UTP"),
    "ATP":  (str(ROOT/"inputs/pdb/8e2l.cif"), 120, "ATP", "8E2L", "ATP")}
FIT = "resi 405-440+500-530+552-562+584-600"
C = dict(CIS="#F0D06E", TRANS="#CFC8B8", CAP=REGION_COLORS["cap"], N="#3A5BA8", O="#C8372D", P="#E08A2E", MG="#4A4A4A", DASH="#444444")

def medoid(tag):
    """Pocket closest to the median geometry of its own model, so no pocket is hand-picked."""
    d = pd.read_csv(ROOT/"analysis/validation/pockets.csv"); d = d[d.model == tag].reset_index(drop=True)
    X = d[["F621_centroid", "F621_angle", "F628_centroid", "F628_angle", "K623_D613trans"]]
    z = ((X-X.median())/(X.std()+1e-6)).abs().sum(axis=1); return d.loc[z.idxmin()]

def hexc(cmd, name, h): cmd.set_color(name, [int(h[i:i+2], 16)/255 for i in (1, 3, 5)])

def load(cmd, tag):
    path, off, rn, model, ck = SRC[tag]; r = medoid(model)
    cmd.load(path, "all_"+tag); cmd.alter("all_"+tag+" and polymer.protein", f"resi=str(int(resi)+{off})"); cmd.sort()
    a = "all_"+tag
    for q, aa in ((421, "LYS"), (621, "PHE"), (628, "PHE")): assert cmd.count_atoms(f"{a} and chain {r.cis} and resi {q} and name CA and resn {aa}") == 1, f"numbering {tag} {q}"
    cmd.create("cis_"+tag, f"{a} and polymer.protein and chain {r.cis}"); cmd.create("trans_"+tag, f"{a} and polymer.protein and chain {r.trans}")
    cmd.select("s", f"byres ({a} and resn {rn} and name PB within 7 of (cis_{tag} and resi 421 and name NZ))")
    cmd.create("ntp_"+tag, "s"); cmd.create("mg_"+tag, f"({a} and resn MG) within 4 of ntp_{tag}"); cmd.delete(a); cmd.delete("s")
    if tag == "dGTP": cmd.remove("ntp_dGTP and name O2'")
    assert cmd.count_atoms(f"ntp_{tag} and name PG") == 1 and cmd.count_atoms("mg_"+tag) == 1, tag
    return r

def xyz(cmd, sel):
    x = cmd.get_coords(sel); assert x is not None and len(x), sel; return np.array(x, float)

def camera(cmd, tilt=(0, 0), width=30.0, aspect=1.0, shift=(0, 0), center="base"):
    """Base plane edge-on: base normal points up (F621 above/below the base), F628 to the side."""
    base = xyz(cmd, "ntp_GTP and name N9+C8+N7+C5+C6+N1+C2+N3+C4"); c = base.mean(0); n = np.linalg.svd(base-c)[2][2]
    f1 = xyz(cmd, "cis_GTP and resi 621 and name CG+CD1+CD2+CE1+CE2+CZ").mean(0); f2 = xyz(cmd, "cis_GTP and resi 628 and name CG+CD1+CD2+CE1+CE2+CZ").mean(0)
    if (f1-c)@n < 0: n = -n
    x = -((f2-c)-((f2-c)@n)*n); x /= np.linalg.norm(x); y = n; z = np.cross(x, y)
    R = np.array([x, y, z])
    ax, ay = np.radians(tilt); Rx = np.array([[1,0,0],[0,np.cos(ax),-np.sin(ax)],[0,np.sin(ax),np.cos(ax)]]); Ry = np.array([[np.cos(ay),0,np.sin(ay)],[0,1,0],[-np.sin(ay),0,np.cos(ay)]])
    R = Rx@Ry@R
    mid = 0.6*c+0.4*xyz(cmd, "ntp_GTP and name C1'+PA").mean(0) if center == "base" else xyz(cmd, "ntp_GTP and name PA+PB+PG").mean(0)
    if center == "pp": mid = np.mean([f1, f2, c, xyz(cmd, "cis_GTP and resi 631 and name CA")[0], xyz(cmd, "cis_GTP and resi 632 and name CA")[0], xyz(cmd, "cis_GTP and resi 619 and name CA")[0]], 0)
    o = mid + R.T@np.array([shift[0], shift[1], 0])
    return R, o, width

def set_cam(cmd, R, o, height, front=60, back=60):
    fov = 20.0; dist = height/2/np.tan(np.radians(fov/2)); cmd.set("field_of_view", fov); cmd.set("orthoscopic", 1)
    m = R.T.reshape(-1); cmd.set_view([*[float(v) for v in m], 0, 0, -dist, *[float(v) for v in o], dist-front, dist+back, 1])

def project(X, R, o, height, aspect):
    p = (np.atleast_2d(X)-o)@R.T; return [[float(.5+q[0]/(height*aspect)), float(.5+q[1]/height)] for q in p]

def style(cmd):
    for k, v in C.items(): hexc(cmd, "c_"+k, v)
    for k, v in COLORS.items(): hexc(cmd, "n_"+k, v)
    for k, v in REGION_COLORS.items(): hexc(cmd, "r_"+k, v)
    S = dict(ray_opaque_background=1, bg_rgb="white", antialias=2, ray_trace_mode=1, ray_trace_gain=0.04, ray_trace_disco_factor=1.0, ambient=.42, direct=.38, reflect=.32, specular=.12, shininess=18,
             light_count=4, ray_shadow_decay_factor=.1, ray_shadow_decay_range=2, ray_trace_fog=1, depth_cue=1, fog_start=.5, fog=.55, cartoon_fancy_helices=0, cartoon_oval_length=1.15, cartoon_oval_width=.22,
             cartoon_loop_radius=.22, cartoon_rect_length=1.2, cartoon_rect_width=.25, stick_radius=.15, stick_ball=0, valence=0, dash_gap=.28, dash_length=.28, dash_radius=.045, dash_round_ends=1, sphere_scale=.28,
             cartoon_side_chain_helper=1, ray_trace_color="grey40", hash_max=240)
    for k, v in S.items(): cmd.set(k, v)

STICKS_CIS = {"421": "CIS", "422": "CIS", "445": "CIS", "621": "CAP", "623": "CAP", "626": "CAP", "628": "CAP"}
STICKS_PP = ["620", "621", "628"]
STICKS_TRANS = ["607", "609", "613"]

def draw(cmd, tag, ss, trans):
    cmd.hide("everything"); ck = SRC[tag][4]
    cis, tr, n = "cis_"+tag, "trans_"+tag, "ntp_"+tag
    cmd.show("cartoon", f"{cis} and ({ss})"); cmd.show("cartoon", f"{tr} and resi {trans}")
    cmd.set("cartoon_flat_sheets", 0, tr)
    cmd.color("c_CIS", cis); cmd.color("c_TRANS", tr); cmd.color("c_CAP", f"{cis} and resi 621-632")
    for r in (STICKS_PP if trans == "612-613" else STICKS_CIS): cmd.show("sticks", f"{cis} and resi {r} and (sidechain or name CA) and not hydro")
    for r in STICKS_TRANS:
        if trans == "612-613" or (trans == "604-610" and r == "613"): continue
        cmd.show("sticks", f"{tr} and resi {r} and (sidechain or name CA) and not hydro")
    for s in (cis, tr): cmd.color("c_N", f"{s} and elem N and sidechain"); cmd.color("c_O", f"{s} and elem O and sidechain")
    cmd.show("sticks", n); cmd.color("n_"+ck, n+" and elem C"); cmd.color("c_N", n+" and elem N"); cmd.color("c_O", n+" and elem O"); cmd.color("c_P", n+" and elem P")
    # proline rings need backbone N, which the ribbon helper hides, so 618/631/632 are drawn from their own object
    cmd.create("pro_"+tag, f"{cis} and resi 631-632 and not name C+O" + (f" or {cis} and resi 618" if trans == "612-613" else "")); cmd.hide("everything", "pro_"+tag); cmd.show("sticks", "pro_"+tag); cmd.set("cartoon_side_chain_helper", 0, "pro_"+tag)
    if trans == "604-610": cmd.hide("everything", "pro_"+tag)
    cmd.color("c_CAP", f"pro_{tag} and resi 631-632"); cmd.color("c_CIS", f"pro_{tag} and resi 618"); cmd.color("c_O", f"pro_{tag} and elem O"); cmd.color("c_N", f"pro_{tag} and resi 618 and name N")
    cmd.set("stick_radius", .2, n); cmd.show("spheres", "mg_"+tag); cmd.color("c_MG", "mg_"+tag); cmd.set("sphere_scale", .42, "mg_"+tag)

def closest(cmd, a, b):
    A, B = cmd.get_model(a).atom, cmd.get_model(b).atom
    d, i, j = min((np.linalg.norm(np.subtract(x.coord, y.coord)), k, l) for k, x in enumerate(A) for l, y in enumerate(B)); return float(d), A[i], B[j]

def dashes(cmd, tag, a_view):
    """Measured atom pairs; distances are returned for labels, never typed in by hand."""
    cis, tr, n = "cis_"+tag, "trans_"+tag, "ntp_"+tag; out = {}
    pairs = {"K623-D613": (f"{cis} and resi 623 and name NZ", f"{tr} and resi 613 and name OD1+OD2"), "R609-Pg": (f"{tr} and resi 609 and name NH1+NH2+NE", f"{n} and name O1G+O2G+O3G"),
             "K421-Pi": (f"{cis} and resi 421 and name NZ", f"{n} and name O1B+O2B+O3B+O1G+O2G+O3G"), "Mg-T422": ("mg_"+tag, f"{cis} and resi 422 and name OG1")}
    if a_view == "pp": pairs = {"P631-P618": (f"{cis} and resi 631", f"{cis} and resi 618"), "P631-E620": (f"{cis} and resi 631", f"{cis} and resi 620")}
    for k, (a, b) in pairs.items():
        if a_view == "phos" and k == "K623-D613": continue
        d, p, q = closest(cmd, a, b)
        if a_view == "pp" and d > 4.5: out[k] = dict(d=round(d, 2)); continue
        nm = f"d_{tag}_{k}".replace("-", "_"); cmd.pseudoatom(nm+"a", pos=list(p.coord)); cmd.pseudoatom(nm+"b", pos=list(q.coord)); cmd.distance(nm, nm+"a", nm+"b"); cmd.hide("labels", nm); cmd.hide("nonbonded", nm+"a or "+nm+"b"); cmd.color("c_DASH", nm)
        out[k] = dict(d=round(d, 2), mid=((np.array(p.coord)+np.array(q.coord))/2).tolist())
    ring = "CG+CD1+CD2+CE1+CE2+CZ"; pur = "N9+C8+N7+C5+C6+N1+C2+N3+C4" if tag in ("GTP", "dGTP", "ATP") else "N1+C2+N3+C4+C5+C6"
    for f in (621, 628): out[f"F{f}-base"] = dict(d=round(float(np.linalg.norm(xyz(cmd, f"{cis} and resi {f} and name {ring}").mean(0)-xyz(cmd, f"{n} and name {pur}").mean(0))), 2))
    return out

ANCH = {"F621": ("cis", "621", "CZ"), "K623": ("cis", "623", "CD"), "L626": ("cis", "626", "CG"), "F628": ("cis", "628", "CZ"), "K421": ("cis", "421", "CD"), "T422": ("cis", "422", "CB"), "E445": ("cis", "445", "CG"), "P631": ("cis", "631", "CG"), "P632": ("cis", "632", "CG+CG1"), "P618": ("cis", "618", "CG"), "E620": ("cis", "620", "CG"), "D397": ("cis", "397", "CG"),
        "K607": ("trans", "607", "CD"), "R609": ("trans", "609", "CD"), "D613": ("trans", "613", "CB")}

# tilt (deg), height (A), shift in screen plane (A), width/height, anchor of the camera
VIEWS = {"cap": dict(tilt=(-15, 180), height=27, shift=(0.6, 0.6), aspect=1.12, center="base", ss="resi 409-428 or resi 617-632", clip=(30, 24), trans="602-616"),
         "phos": dict(tilt=(-12, 24), height=18.5, shift=(-0.4, -0.2), aspect=1.12, center="phos", ss="resi 410-430 or resi 619-629", clip=(30, 22), trans="604-610"),
         "pp": dict(tilt=(-10, 196), height=22, shift=(0.0, 1.6), aspect=1.12, center="pp", ss="resi 409-428 or resi 612-632", clip=(26, 24), trans="612-613")}

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--px", type=int, default=2400); ap.add_argument("--only"); ap.add_argument("--yaw", type=float); ap.add_argument("--suffix", default=""); ap.add_argument("--view", default="cap", choices=list(VIEWS)); a = ap.parse_args()
    with pymol2.PyMOL() as p:
        cmd = p.cmd; cmd.set("cif_use_auth", 1); style(cmd); info = {}
        tags = [k for k in SRC if k != "GTPalt"] if not a.only else sorted(set(["GTP"]+a.only.split(",")), key=list(SRC).index)
        for t in tags:
            r = load(cmd, t); info[t] = dict(model=SRC[t][3], cis=r.cis, trans=r.trans, file=str(Path(SRC[t][0]).name))
            if t != "GTP":
                rms = cmd.align(f"cis_{t} and name CA and ({FIT})", f"cis_GTP and name CA and ({FIT})", cycles=0, transform=0)[0]
                # sequence-numbered fit (numbering is already human); applied to every object of this pocket
                cmd.create("tmp", f"cis_{t} or trans_{t} or ntp_{t} or mg_{t}")
                ref = cmd.get_model(f"cis_GTP and name CA and ({FIT})").atom; mob = cmd.get_model(f"cis_{t} and name CA and ({FIT})").atom
                rd = {int(x.resi): x.coord for x in ref}; md = {int(x.resi): x.coord for x in mob}; ks = sorted(set(rd) & set(md))
                P, Q = np.array([md[k] for k in ks]), np.array([rd[k] for k in ks]); pc, qc = P.mean(0), Q.mean(0); U, _, Vt = np.linalg.svd((P-pc).T@(Q-qc)); D = np.diag([1, 1, np.sign(np.linalg.det(U@Vt))]); Rm = (U@D@Vt).T; tv = qc-Rm@pc
                for o in ("cis_", "trans_", "ntp_", "mg_"): cmd.transform_selection(o+t, [*Rm[0], tv[0], *Rm[1], tv[1], *Rm[2], tv[2], 0, 0, 0, 1], homogenous=1)
                info[t]["fit_rmsd"] = round(float(np.sqrt((((P-pc)@Rm.T-(Q-qc))**2).sum(1).mean())), 2); info[t]["fit_n"] = len(ks); cmd.delete("tmp")
        V = dict(VIEWS[a.view]); V["tilt"] = (V["tilt"][0], a.yaw if a.yaw is not None else V["tilt"][1]); a.aspect = V["aspect"]; R, o, H = camera(cmd, V["tilt"], V["height"], V["aspect"], V["shift"], V["center"])
        for t in tags:
            if a.only and t not in a.only.split(","): continue
            draw(cmd, t, V["ss"], V["trans"]); m = dashes(cmd, t, a.view); set_cam(cmd, R, o, H, *V["clip"])
            anc = {k: project(xyz(cmd, f"{w}_{t} and resi {ri} and name {at}"), R, o, H, a.aspect)[0] for k, (w, ri, at) in ANCH.items() if cmd.count_atoms(f"{w}_{t} and resi {ri} and name {at}")}
            anc["Mg"] = project(xyz(cmd, "mg_"+t), R, o, H, a.aspect)[0]; anc["NTP"] = project(xyz(cmd, f"ntp_{t} and name C4'"), R, o, H, a.aspect)[0]
            anc["base"] = project(xyz(cmd, f"ntp_{t} and name C2"), R, o, H, a.aspect)[0]; anc["C2'"] = project(xyz(cmd, f"ntp_{t} and name C2'"), R, o, H, a.aspect)[0]
            for k in m: 
                if "mid" in m[k]: m[k]["xy"] = project(np.array(m[k].pop("mid")), R, o, H, a.aspect)[0]
            f = OUT/f"panels/{a.view}_{t}{a.suffix}"; cmd.ray(a.px, int(a.px/a.aspect)); cmd.png(str(f)+".png", dpi=600)
            json.dump(dict(info[t], anchors=anc, measured=m, aspect=a.aspect, height_A=H), open(str(f)+".json", "w"), indent=1); print(t, info[t], {k: v["d"] for k, v in m.items()})
            if a.px >= 2000: cmd.save(str(OUT/f"sessions/{a.view}_{t}.pse"))
if __name__ == "__main__": main()
