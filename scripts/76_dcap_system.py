#!/usr/bin/env python3
"""Δcap starting structures from the AlphaFold3 Δcap prediction.

The deletion is internal, so the chain has to be re-routed and 71_variant_structures cannot cut it out of the wild-type
model; the prediction supplies that re-routing. Both states come from the UTP job (six UTP, six Mg), placed in the frame
of the wild-type systems so the solvation box matches. Apo is the same protein without the ligands.

Caveat recorded in the report: the predicted sequence deletes human 622-632, one residue more than the construct, which
keeps N622. These coordinates therefore join F621 to N633.

Usage: 76_dcap_system.py [--force]"""
from common import *
import gemmi, json, argparse, importlib
from scipy.spatial import cKDTree
prep = importlib.import_module("10_prepare_structures")
OUT = ROOT/"structures/variants"; PLAT = mm.Platform.getPlatformByName("CPU"); nm = u.nanometer
JOB, MODEL = "dcap_6utp_6mg", "fold_diff_6utp_6mg_model_0"
DEL = (622, 632); REF = ROOT/"structures/UTP_dry.cif"
def hnum(seqid):
    """AF3 numbering -> human, allowing for the internal deletion"""
    cut = DEL[0]-AF3_OFFSET
    return seqid+AF3_OFFSET if seqid < cut else seqid+AF3_OFFSET+(DEL[1]-DEL[0]+1)
def ref_ca():
    top, pos = load_cif(REF); x = pos.value_in_unit(nm)*10
    return {(a.residue.chain.id, int(a.residue.id)): x[a.index] for a in top.atoms() if a.name == "CA" and a.residue.chain.id in "ABCDEF"}
def ring_order(cen):
    """chain ids in ring order: by angle about the ring axis"""
    ks = list(cen); X = np.array([cen[k] for k in ks]); c = X.mean(0)
    u, s_, v = np.linalg.svd(X-c); ax = v[2]; e1 = v[0]; e2 = np.cross(ax, e1)
    ang = {k: np.arctan2((X[i]-c)@e2, (X[i]-c)@e1) for i, k in enumerate(ks)}
    return sorted(ks, key=lambda k: ang[k])
def fit_frame(prot):
    """put the prediction in the wild-type frame: the best of the twelve ways the two rings register.

    Only the motor core is fitted. The prediction and the prepared wild-type system place the N-terminal domains
    very differently (CA 200 to CA 400 is 54 A here against 91 A there), so a whole-subunit fit is meaningless."""
    R0 = {k: v for k, v in ref_ca().items() if k[1] in set(CORE)}
    cen_r = {}
    for (c, n), x in R0.items(): cen_r.setdefault(c, []).append(x)
    cen_r = {c: np.mean(v, 0) for c, v in cen_r.items()}
    cen_p = {c: np.mean([at["CA"] for _, _, at in rs if "CA" in at], 0) for c, rs in prot}
    op, orf = ring_order(cen_p), ring_order(cen_r); best = None
    for flip in (1, -1):
        for sh in range(6):
            mp = {op[k]: orf[(flip*k+sh) % 6] for k in range(6)}
            P, Q = [], []
            for c, rs in prot:
                for n, _, at in rs:
                    if (mp[c], n) in R0 and "CA" in at: P.append(at["CA"]); Q.append(R0[(mp[c], n)])   # motor core only
            P, Q = np.array(P), np.array(Q); Rm, t = prep.kabsch(P, Q); r = float(np.sqrt((((P@Rm.T+t)-Q)**2).sum(1).mean()))
            if best is None or r < best[0]: best = (r, Rm, t, flip, sh)
    return best
def build(force=False):
    out = {s: OUT/f"Δcap_{s}_dry.cif" for s in ("UTP", "Apo")}
    if all(p.exists() for p in out.values()) and not force: return print("skip", *[p.name for p in out.values()])
    m = gemmi.read_structure(str(ROOT/f"inputs/af3/{JOB}/{MODEL}.cif"))[0]
    prot = [(c.name, [(hnum(r.seqid.num), r.name, {a.name: np.array(a.pos.tolist()) for a in r}) for r in c]) for c in m if len(c) > 100]
    rms, Rm, t, flip, sh = fit_frame(prot); print(f"frame: {rms:.2f} A motor-core CA RMSD to the wild-type UTP system (direction {flip}, shift {sh})", flush=True)
    T = lambda p: Rm@np.asarray(p)+t
    prot = [(c, [(n, nme, {a: T(x) for a, x in at.items()}) for n, nme, at in rs]) for c, rs in prot]
    for _, rs in prot:                                                  # AF3 omits OXT
        at = rs[-1][2]; C, CA, O = at["C"], at["CA"], at["O"]; v = (C-CA)/np.linalg.norm(C-CA); w = (O-C)/np.linalg.norm(O-C)
        at.setdefault("OXT", C+1.25*(w-2*(w-(w@v)*v)))
    sites = [{a.name: T(a.pos.tolist()) for a in r} for c in m for r in c if r.name == "UTP"]
    mg0 = [T(r[0].pos.tolist()) for c in m for r in c if r.name == "MG"]
    near = lambda p, L: int(np.argmin([np.linalg.norm(p-q) for q in L])); mgs = [mg0[near((s["PB"]+s["PG"])/2, mg0)] for s in sites]
    assert len(sites) == 6 and len({id(x) for x in mgs}) == 6, (len(sites), len(mgs))
    heavy = np.array([x for _, rs in prot for _, _, at in rs for x in at.values()]+[x for s in sites for x in s.values()])
    wats, shells = prep.mg_waters(heavy, mgs); print("Mg shells", shells, flush=True)
    hydrogen_definitions(); top, pos = prep.build(prot, sites, mgs, wats, "UTP")
    M_ = app.Modeller(top, pos); M_.addHydrogens(None, pH=CFG["pH"], variants=prep.variants(top), platform=PLAT)
    top, pos = M_.topology, np.array(M_.positions.value_in_unit(nm))*nm
    junction = set(range(DEL[0]-7, DEL[0]))|set(range(DEL[1]+1, DEL[1]+8))     # the re-routed chain is free; the rest is held
    def k(a):
        r = a.residue
        if a.element.symbol == "H": return 0
        if r.name in NTP_RES+("MG", "HOH"): return 4000
        if r.chain.id in "ABCDEF" and int(r.id) in junction: return 0
        return 4000 if a.name in ("N", "CA", "C", "O") else 500
    X, e0, e1, fmax = prep.restrained_min(top, pos, k, 600)
    app.PDBxFile.writeFile(top, X, open(out["UTP"], "w"), keepIds=True)
    x = X.value_in_unit(nm)*10
    lig = [a.index for a in top.atoms() if a.residue.name in NTP_RES and a.element.symbol != "H"]
    ph = [a.index for a in top.atoms() if a.residue.chain.id in "ABCDEF" and a.element.symbol != "H"]
    idx = {(r.chain.id, int(r.id)): {a.name: a.index for a in r.atoms()} for r in top.residues() if r.chain.id in "ABCDEF"}
    bond = [float(np.linalg.norm(x[idx[(c, DEL[0]-1)]["C"]]-x[idx[(c, DEL[1]+1)]["N"]])) for c in "ABCDEF"]
    # apo: the same protein, hydrogens included, with the nucleotides, the pocket Mg and their waters deleted.
    # Rebuilding it from heavy atoms instead puts its hydrogens somewhere slightly different, and the shared water
    # box, which is built around the apo structure, then clashes with the UTP one (forces of 1e9 kJ/mol/nm).
    M3 = app.Modeller(top, X); M3.delete([r for r in M3.topology.residues() if r.chain.id not in "ABCDEF"])
    app.PDBxFile.writeFile(M3.topology, M3.positions, open(out["Apo"], "w"), keepIds=True)
    rec = dict(construct="Δcap", source=f"inputs/af3/{JOB}/{MODEL}.cif", deleted=f"{DEL[0]}-{DEL[1]}",
               construct_deletion="623-632 (the prediction removes N622 as well)", frame_rmsd_A=round(rms, 2), frame_fitted_on="motor core (CORE in config/project.py)",
               atoms_UTP=top.getNumAtoms(), atoms_Apo=M3.topology.getNumAtoms(),
               residues_per_chain=len([r for r in top.residues() if r.chain.id == "A"]),
               junction_C621_N633_A=[round(b, 2) for b in bond], mg_shell=shells,
               min_ntp_protein_heavy_A=round(float(cKDTree(x[ph]).query(x[lig])[0].min()), 2),
               energy_before=round(e0, 1), energy_after=round(e1, 1), max_force_kJ_nm=round(fmax, 1), apo_atoms_note="apo = the same protein, ligands deleted")
    print(json.dumps({k_: v for k_, v in rec.items() if k_ != "mg_shell"}, ensure_ascii=False, indent=1), flush=True)
    p = OUT/"build_report.json"; old = json.load(open(p)) if p.exists() else {}
    if isinstance(old, list): old = {r["construct"]+"_"+r["state"]: r for r in old}
    json.dump(old | {"Δcap_from_prediction": rec}, open(p, "w"), ensure_ascii=False, indent=1)
if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--force", action="store_true"); build(a.parse_args().force)
