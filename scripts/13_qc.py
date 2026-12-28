#!/usr/bin/env python3
"""Automated QC for one replica: 13_qc.py COND REP [pilot|production] [--root DIR]. Writes qc_{stage}.json; exit code 1 if any check fails."""
import sys, json, glob; sys.argv += [] ; from metrics import *; import pandas as pd
root = Path(sys.argv[sys.argv.index("--root")+1]) if "--root" in sys.argv else ROOT/"simulations"; cond, rep = sys.argv[1:3]; stage = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3][0] != "-" else "pilot"; D = root/cond/f"rep{rep}"
log = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(D/f"{stage}_*.csv")))]); log.columns = [c.strip('#" ') for c in log.columns]; h = log.iloc[len(log)//2:]
C = {}; add = lambda k, v, ok: C.__setitem__(k, dict(value=v, ok=bool(ok))); Tm, Dn = h["Temperature (K)"], h["Density (g/mL)"]
add("temperature_K", round(Tm.mean(), 2), abs(Tm.mean()-CFG["temperature_K"]) < 2.0); add("density_g_mL", round(Dn.mean(), 4), .98 < Dn.mean() < 1.06); add("density_drift_pct", round(float(np.polyfit(np.linspace(0, 1, len(h)), Dn, 1)[0]/Dn.mean()*100), 3), abs(np.polyfit(np.linspace(0, 1, len(h)), Dn, 1)[0]/Dn.mean()) < .005); add("energy_finite", True, np.isfinite(log.select_dtypes("number").values).all())
top, x0 = load(root/cond/"system.cif"); files = sorted(f for f in glob.glob(str(D/f"{stage}_*.xtc")) if "full" not in f); _, x = load(root/cond/"system.cif", files); T = md.Trajectory(x, top)
ca = [a.index for a in top.atoms if a.name == "CA" and a.residue.name != "CA"]; core = [i for i in ca if top.atom(i).residue.resSeq in CORE_SET]; use = core or ca; T.superpose(md.Trajectory(x0, top), atom_indices=use)
r = np.sqrt(((T.xyz[:, use]-T.xyz[:1, use])**2).sum(-1).mean(1))*10 if len(use) else np.zeros(1); add("core_CA_rmsd_end_A", round(float(r[-max(1, len(r)//5):].mean()), 2), r[-1] < 6)
have = {(a.residue.chain.chain_id, a.residue.resSeq) for a in top.atoms}
S = Sites(top, x0[0]) if any(k[1] == 609 for k in have) else None
if S:
    m = site_metrics(T.xyz, S)
    if S.kind: add("nucleotides_bound_Ploop_to_phosphate_max_A", round(float(np.nanmax(m["K421_phos"][-max(1, len(x)//5):].mean(0))), 2), np.nanmax(m["K421_phos"][-1]) < 6); add("Mg_coordination_min_mean", round(float(m["Mg_coordination"].mean(0).min()), 2), m["Mg_coordination"].mean(0).min() > 5)
def chir(x):       # signed volume at CA: L-amino acids keep the sign of the start structure
    q = {}; [q.setdefault((a.residue.chain.chain_id, a.residue.index), {}).__setitem__(a.name, a.index) for a in top.atoms if a.name in ("N", "CA", "C", "CB")]; q = np.array([[v[k] for k in ("N", "CA", "C", "CB")] for v in q.values() if len(v) == 4]); p = x[q]; return np.sign(np.einsum("ij,ij->i", np.cross(p[:, 0]-p[:, 1], p[:, 2]-p[:, 1]), p[:, 3]-p[:, 1]))
if len(ca) > 3:
    add("chirality_changes", int((chir(T.xyz[-1]) != chir(x0[0])).sum()), (chir(T.xyz[-1]) == chir(x0[0])).all())
    def cis(x):
        q = {(a.residue.chain.chain_id, a.residue.resSeq, a.name): a.index for a in top.atoms if a.name in ("CA", "C", "N")}; g = [(c, n) for (c, n, k) in q if k == "CA" and (c, n+1, "N") in q and (c, n+1, "CA") in q and (c, n, "C") in q]; g = sorted(set(g)); w = [dihedral(x[None], [q[(c, n, "CA")], q[(c, n, "C")], q[(c, n+1, "N")], q[(c, n+1, "CA")]])[0] for c, n in g]; return {f"{c}{n+1}" for (c, n), v in zip(g, w) if abs(v) < 60}
    new = cis(T.xyz[-1])-cis(x0[0]); add("new_cis_peptides", sorted(new), not new)
L = np.array([[v.x, v.y, v.z] for v in box_vectors(1)]); from scipy.spatial import cKDTree
vol = h["Box Volume (nm^3)"].mean(); side = (vol*2**.5)**(1/3); hv = [a.index for a in top.atoms if a.element.symbol != "H"]; dm = []
for f in T.xyz[::max(1, len(T)//10)]:
    t = cKDTree(f[hv]); dm.append(min(t.query(f[hv]+side*(np.array(k)-1)@L)[0].min() for k in np.ndindex(3, 3, 3) if k != (1, 1, 1)))
add("min_image_distance_A", round(float(min(dm)*10), 1), min(dm) > 1.2)
out = {"condition": cond, "replica": rep, "stage": stage, "frames": len(x), "checks": C, "pass": all(v["ok"] for v in C.values())}; json.dump(out, open(D/f"qc_{stage}.json", "w"), indent=1, default=float); print(cond, rep, "PASS" if out["pass"] else "FAIL", {k: v["value"] for k, v in C.items()}); sys.exit(0 if out["pass"] else 1)
