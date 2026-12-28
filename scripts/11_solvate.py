#!/usr/bin/env python3
"""Solvate all five conditions in the same box, with the same bulk water and the same ion positions.

  11_solvate.py water [SRC]   solvate an apo structure once (OpenMM Modeller, shared box). SRC defaults to Apo (wild type);
                              a deletion construct needs its own box, e.g. water ΔZBD_Apo, because its box has to fill
                              the volume the deleted residues used to occupy.
  11_solvate.py COND          drop waters that overlap the nucleotide cluster, then add K+/Cl- at shared, seeded positions.
                              COND is a wild-type condition (Apo, ATP, ...) or a construct state (ΔZBD_UTP, ...).
Writes simulations/{COND}/system.cif and system.json."""
from common import *; import json, time
from scipy.spatial import cKDTree
SIM = ROOT/"simulations"; nm = u.nanometer; L = CFG["box"]["image_distance_A"]/10; BV = np.array([[v.x, v.y, v.z] for v in box_vectors(L)])
def dry(cond):
    p = ROOT/f"structures/{cond}_dry.cif"; return p if p.exists() else ROOT/f"structures/variants/{cond}_dry.cif"
def wfile(src): return ROOT/("structures/shared_water.npz" if src == "Apo" else f"structures/water_{src}.npz")
def src_of(cond): return "Apo" if "_" not in cond else cond.split("_")[0]+"_Apo"      # every state of one construct shares that construct's box
def water(src="Apo"):
    top, pos = load_cif(dry(src)); n = top.getNumAtoms(); t0 = time.time(); m = app.Modeller(top, pos); x0 = pos.value_in_unit(nm)[:n]
    m.addSolvent(ff.load(), model="tip3p", boxVectors=box_vectors(L), neutralize=False, ionicStrength=0*u.molar); x = np.array(m.positions.value_in_unit(nm)); sh = (x[:n]-x0).mean(0)
    np.savez_compressed(wfile(src), water=x[n:].reshape(-1, 3, 3), shift=sh); print("waters", (len(x)-n)//3, "shift", sh, round(time.time()-t0), "s")
def build(cond):
    top, pos = load_cif(dry(cond)); d = np.load(wfile(src_of(cond))); X = pos.value_in_unit(nm)+d["shift"]; W = d["water"]; inv = np.linalg.inv(BV)
    heavy = np.array([a.index for a in top.atoms() if a.element.symbol != "H"]); lig = [a.index for a in top.atoms() if a.residue.chain.id in "NMW" and a.element.symbol != "H"]
    im = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])@BV
    if lig:                                                    # nucleotide sites were water-filled in the Apo box
        t = cKDTree(np.concatenate([X[lig]+v for v in im])); W = W[t.query(W[:, 0])[0] > .27]
    q = sum(f.getParticleParameters(i)[0]._value for f in create_system(top, periodic=False).getForces() if isinstance(f, mm.NonbondedForce) for i in range(f.getNumParticles())); q = int(round(q))
    ns = int(round(CFG["ions"]["ionic_strength_M"]*len(W)/55.4)); npos, nneg = ns+max(0, -q), ns+max(0, q)
    # candidate ion sites: shared random order over the Apo waters, >0.6 nm from any solute atom, >0.6 nm apart
    Wall = d["water"][:, 0]; rng = np.random.default_rng(CFG["base_seed"]); order = rng.permutation(len(Wall)); ref = np.concatenate([X[heavy]+v for v in im]); far = cKDTree(ref).query(Wall)[0] > .6; keep = []; 
    for i in order:
        if far[i] and all(np.linalg.norm((dd := Wall[i]-Wall[j])-np.round(dd@inv)@BV) > .6 for j in keep): keep.append(i)
        if len(keep) >= npos+nneg+60: break
    tw = cKDTree(W[:, 0]); idx = [j for dd, j in (tw.query(Wall[i]) for i in keep) if dd < 1e-6]; neg, posi = idx[:nneg], idx[nneg:nneg+npos]; ion = set(idx[:nneg+npos])
    ch = top.addChain("S"); xs = [X]; w = np.array([k for k in range(len(W)) if k not in ion]); O, H = app.element.oxygen, app.element.hydrogen
    for i in range(len(w)):
        r = top.addResidue("HOH", ch, str(i+1)); o = top.addAtom("O", O, r); a = top.addAtom("H1", H, r); b = top.addAtom("H2", H, r); top.addBond(o, a); top.addBond(o, b)
    xs.append(W[w].reshape(-1, 3)); ch = top.addChain("I")
    for i, (nme, el, k) in enumerate([("CLA", app.element.chlorine, k) for k in neg]+[("POT", app.element.potassium, k) for k in posi]): top.addAtom(nme, el, top.addResidue(nme, ch, str(i+1))); xs.append(W[k, :1])
    top.setPeriodicBoxVectors(box_vectors(L)*nm); P = np.concatenate(xs); out = SIM/cond; out.mkdir(parents=True, exist_ok=True); app.PDBxFile.writeFile(top, P*nm, open(out/"system.cif", "w"), keepIds=True)
    s0 = X[heavy]; dmin = min(cKDTree(s0).query(s0+v)[0].min() for v in im if np.abs(v).sum() > 0)
    r = dict(condition=cond, atoms=top.getNumAtoms(), waters=len(w), K=npos, Cl=nneg, solute_charge=q, box_image_distance_A=L*10, min_periodic_solute_distance_A=round(float(dmin*10), 1)); json.dump(r, open(out/"system.json", "w"), indent=1); print(r, flush=True)
if __name__ == "__main__": water(*sys.argv[2:3]) if sys.argv[1] == "water" else build(sys.argv[1])
