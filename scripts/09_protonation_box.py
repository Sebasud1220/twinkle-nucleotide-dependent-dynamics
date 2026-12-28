#!/usr/bin/env python3
"""Decide once, for all conditions: titration states (PROPKA on the middle subunit of three), His tautomers (geometry), and the shared box."""
import sys, subprocess, json, re; from pathlib import Path
import numpy as np, gemmi
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); from config.project import *
WK = Path(sys.argv[1]); M3 = ROOT/"inputs/af3/wt_6gtp_6mg/fold_wt_6gtp_6mg_model_3.cif"; PH = 7.5
st = gemmi.read_structure(str(M3)); m = st[0]; prot = [c for c in m if len(c) > 100]
for c in prot:
    for r in c: r.seqid.num += AF3_OFFSET
s = gemmi.Structure(); s.add_model(gemmi.Model(1))
for c in m:
    if c.name in "CDE": s[0].add_chain(c)
s.write_pdb(str(WK/"cde.pdb")); subprocess.run([sys.executable, "-m", "propka", "cde.pdb"], cwd=WK, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
pk = {}
for l in (WK/"cde.pka").read_text().split("SUMMARY OF THIS PREDICTION")[1].splitlines():
    q = l.split()
    if len(q) >= 5 and q[0] in ("ASP", "GLU", "HIS", "LYS", "CYS", "TYR", "ARG") and q[2] == "D": pk[(q[0], int(q[1]))] = float(q[3])
odd = {f"{a}{n}": v for (a, n), v in pk.items() if (a in ("ASP", "GLU") and v > PH-.5) or (a in ("LYS", "ARG", "TYR", "CYS") and v < PH+1) or (a == "HIS" and v > PH-1)}
# His tautomer by polar neighbours of ND1/NE2, voted over six chains
at = [(a.pos.tolist(), c.name, r.seqid.num, r.name, a.name) for c in m for r in c for a in r if a.element.name in "NO" or r.name == "MG"]; T = cKDTree([a[0] for a in at]); his = {}
ACC = lambda x: x[4][0] == "O" and not (x[3] in ("SER", "THR", "TYR") and x[4] in ("OG", "OG1", "OH")); DON = lambda x: x[4] == "N" or x[4] in ("NZ", "NH1", "NH2", "NE", "ND2", "NE2") and x[3] != "HIS"
for q in [r.seqid.num for r in prot[0] if r.name == "HIS"]:
    v = 0; near = []
    for c in prot:
        r = next(x for x in c if x.seqid.num == q)
        for nm, sg in (("ND1", 1), ("NE2", -1)):
            for i in T.query_ball_point(r[nm][0].pos.tolist(), 3.5):
                x = at[i]
                if x[1] == c.name and x[2] == q: continue
                v += sg*(ACC(x)-DON(x)); near.append(f"{nm}-{x[3]}{x[2] if x[3] not in ('GTP',) else ''}.{x[4]}")
    his[q] = dict(state="HSD" if v > 0 else "HSE", vote=v, pka=pk.get(("HIS", q)), near=sorted(set(near))[:4])
# box: rhombic dodecahedron; minimum image distance of the actual solute at each size
X = np.array([a.pos.tolist() for c in m for r in c for a in r]); core = np.array([a.pos.tolist() for c in prot for r in c if 60 <= r.seqid.num <= 632 for a in r]); box = {}
tr = cKDTree(X); V = np.array([[1, 0, 0], [0, 1, 0], [.5, .5, .5**.5]]); sh = [np.array(i)@V for i in np.ndindex(3, 3, 3)]; sh = [np.array([i-1, j-1, k-1])@V for i in range(3) for j in range(3) for k in range(3) if (i, j, k) != (1, 1, 1)]
rng = np.random.default_rng(1); from scipy.spatial.transform import Rotation as Rot
Xs = X-X.mean(0); sub = Xs[::3]; best = None
for R in [np.eye(3)]+list(Rot.random(60, random_state=1).as_matrix()):
    Y = sub@R.T; t = cKDTree(Y); d = min(t.query(Y+195*v, distance_upper_bound=60)[0].min() for v in sh[:13]); best = max(best or (0, None), (d, R.tolist()), key=lambda z: z[0])
R = np.array(best[1]); Y = Xs@R.T; t = cKDTree(Y); C = (core-X.mean(0))@R.T; tc = cKDTree(C)
for L in (175, 185, 195, 205, 215, 225):
    box[L] = dict(image_all=round(min(t.query(Y+L*v)[0].min() for v in sh[:13]), 1), image_core=round(min(tc.query(C+L*v)[0].min() for v in sh[:13]), 1), est_atoms=int(L**3*2**.5/2*0.1003*0.985))
json.dump(dict(pH=PH, unusual_pKa=odd, histidines=his, orientation=best[1], box=box), open(ROOT/"parameters/protonation_box.json", "w"), indent=1)
print("unusual:", odd); [print(q, h) for q, h in his.items()]; [print(L, b) for L, b in box.items()]
