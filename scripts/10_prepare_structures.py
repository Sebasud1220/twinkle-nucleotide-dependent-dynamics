#!/usr/bin/env python3
"""Five matched starting structures from one protein model (AF3 WT GTP model_3).

Usage: 10_prepare_structures.py relax | swap COND      (relax once, then the five swaps can run in any order)

1. protein + GTP + Mg, three Mg waters placed octahedrally, shared protonation; local relaxation that frees only R601 and the base
   (AF3 overlaps them) and turns one tail peptide (B682-683) from cis to trans.
2. The relaxed protein is then frozen. Each condition gets the same protein coordinates; only the base / 2'-OH is exchanged in place.
3. Apo = same protein, nucleotide + pocket Mg + its waters removed.
Writes structures/{cond}_dry.cif plus a small JSON report for each step."""
from common import *; import gemmi, json, time
from scipy.optimize import minimize
from scipy.spatial import cKDTree
OUT = ROOT/"structures"; PLAT = mm.Platform.getPlatformByName("CPU"); nm = u.nanometer
PB = json.load(open(ROOT/"parameters/protonation_box.json")); PUR = ["N9", "C8", "N7", "C5", "C6", "N1", "C2", "N3", "C4"]; PYR = ["N1", "C2", "N3", "C4", "C5", "C6"]
def kabsch(Pm, Q):
    p, q = Pm.mean(0), Q.mean(0); U, _, Vt = np.linalg.svd((Pm-p).T@(Q-q)); D = np.diag([1, 1, np.sign(np.linalg.det(U@Vt))]); R = (U@D@Vt).T; return R, q-R@p
def build(prot, sites, mgs, wats, ntp):
    """prot: list[(chain, [(resnum, name, {atom: xyz})])]; coordinates in Angstrom."""
    top, X = app.Topology(), []
    for cid, rs in prot:
        ch = top.addChain(cid)
        for n, name, at in rs:
            r = top.addResidue(name, ch, str(n))
            for a, x in at.items(): top.addAtom(a, element(a, name), r); X.append(x)
    if ntp:
        ch = top.addChain("N")
        for i, at in enumerate(sites):
            r = top.addResidue(ntp, ch, str(i+1))
            for a, x in at.items(): top.addAtom(a, element(a, ntp), r); X.append(x)
        ch = top.addChain("M")
        for i, x in enumerate(mgs): top.addAtom("MG", app.element.magnesium, top.addResidue("MG", ch, str(i+1))); X.append(x)
        ch = top.addChain("W")
        for i, x in enumerate(wats): top.addAtom("O", app.element.oxygen, top.addResidue("HOH", ch, str(i+1))); X.append(x)
    top.createStandardBonds(); add_ntp_bonds(top); return top, np.array(X)/10*nm
def variants(top): return [CFG["his_states"][int(r.id)] if r.name == "HIS" else {"ASP": "ASP", "GLU": "GLU", "LYS": "LYS", "CYS": "CYS"}.get(r.name) for r in top.residues()]
def dih(a, b, c, d):
    return np.degrees(gemmi.calculate_dihedral(*[gemmi.Position(*p) for p in (a, b, c, d)]))
def restrained_min(top, pos, kfun, iters, extra=None):
    s = create_system(top, hmr=False, periodic=False, constrain=False); f = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"); [f.addPerParticleParameter(p) for p in ("k", "x0", "y0", "z0")]; x = pos.value_in_unit(nm)
    for a in top.atoms():
        k = kfun(a)
        if k is None: s.setParticleMass(a.index, 0)
        elif k > 0: f.addParticle(a.index, [k, *x[a.index]])
    s.addForce(f)
    if extra: s.addForce(extra)
    # frozen-frozen pairs exert no force on anything that moves: limit the slow custom (NBFIX) term to pairs with a free atom
    free_ = [i for i in range(s.getNumParticles()) if s.getParticleMass(i)._value > 0]
    if len(free_) < s.getNumParticles():
        for g in s.getForces():
            if isinstance(g, mm.CustomNonbondedForce): g.setUseLongRangeCorrection(False); g.addInteractionGroup(free_, range(s.getNumParticles()))
    # constraints touching a frozen particle are not allowed
    for i in reversed(range(s.getNumConstraints())):
        a, b, _ = s.getConstraintParameters(i)
        if s.getParticleMass(a)._value == 0 or s.getParticleMass(b)._value == 0: s.removeConstraint(i)
    c = mm.Context(s, mm.LangevinIntegrator(300, 1, .001), PLAT); c.setPositions(pos); e0 = c.getState(getEnergy=True).getPotentialEnergy()._value; mm.LocalEnergyMinimizer.minimize(c, 10, iters); st = c.getState(getEnergy=True, getPositions=True, getForces=True); F = st.getForces(asNumpy=True)._value
    free = [i for i in range(s.getNumParticles()) if s.getParticleMass(i)._value > 0]; return st.getPositions(asNumpy=True), e0, st.getPotentialEnergy()._value, float(np.linalg.norm(F[free], axis=1).max())

def mg_waters(heavy, mgs):
    """complete each Mg octahedron with three waters, away from the protein and the nucleotide"""
    tree = cKDTree(heavy); wats, shells = [], []
    for M in mgs:
        L = heavy[tree.query_ball_point(M, 2.7)]; near_ = heavy[tree.query_ball_point(M, 7)]; dirs = (L-M)/np.linalg.norm(L-M, axis=1)[:, None]
        def cost(q):
            q = q.reshape(3, 3); q = q/np.linalg.norm(q, axis=1)[:, None]; al = np.vstack([dirs, q]); G = al@al.T; iu = np.triu_indices(len(al), 1); W = M+2.08*q; d = np.linalg.norm(W[:, None]-near_[None], axis=-1)
            g = np.clip(G[iu], -1, 1); return (np.where(g > -.5, g, 0)**2).sum()*3+(np.clip(2.75-d[d > .1], 0, None)**2).sum()
        b = min((minimize(cost, np.random.default_rng(i).normal(size=9), method="L-BFGS-B") for i in range(12)), key=lambda z: z.fun)
        q = b.x.reshape(3, 3); q /= np.linalg.norm(q, axis=1)[:, None]; W = M+2.08*q; wats += list(W)
        shells.append(dict(n_protein_ntp_ligands=len(L), water_min_contact=round(float(min(tree.query(W)[0])), 2), cost=round(float(b.fun), 2)))
    return wats, shells

def relax():
    rep = {}
    m = gemmi.read_structure(str(ROOT/CFG["start_model"]))[0]; ctr = np.mean([a.pos.tolist() for c in m for r in c for a in r], 0); Rm = np.array(PB["orientation"]); T = lambda p: Rm@(np.array(p.tolist())-ctr)
    prot = [(c.name, [(r.seqid.num+AF3_OFFSET, r.name, {a.name: T(a.pos) for a in r}) for r in c]) for c in m if len(c) > 100]
    for cid, rs in prot:                                   # AF3 omits OXT
        at = rs[-1][2]; C, CA, O = at["C"], at["CA"], at["O"]; v = (C-CA)/np.linalg.norm(C-CA); w = (O-C)/np.linalg.norm(O-C); at.setdefault("OXT", C+1.25*(2*(w@v)*v-w)*-1 if False else C+1.25*(w-2*(w-(w@v)*v)))
    sites = [{a.name: T(a.pos) for a in r} for c in m for r in c if r.name == "GTP"]; mg0 = [T(r[0].pos) for c in m for r in c if r.name == "MG"]
    near = lambda p, L: int(np.argmin([np.linalg.norm(p-q) for q in L])); mgs = [mg0[near((s["PB"]+s["PG"])/2, mg0)] for s in sites]
    wats, rep["mg_shell"] = mg_waters(np.array([x for _, rs in prot for _, _, at in rs for x in at.values()]+[x for s in sites for x in s.values()]), mgs)
    print("Mg shells", rep["mg_shell"], flush=True)

    hydrogen_definitions(); t0 = time.time(); top, pos = build(prot, sites, mgs, wats, "GTP"); M_ = app.Modeller(top, pos); M_.addHydrogens(None, pH=CFG["pH"], variants=variants(top), platform=PLAT); top, pos = M_.topology, M_.positions; pos = np.array(pos.value_in_unit(nm))*nm; print("H added", top.getNumAtoms(), round(time.time()-t0), "s", flush=True)
    om = mm.CustomTorsionForce("k*(1+cos(theta))"); om.addPerTorsionParameter("k"); B = {(r.id, a.name): a.index for r in top.residues() if r.chain.id == "B" for a in r.atoms()}; om.addTorsion(B["682", "CA"], B["682", "C"], B["683", "N"], B["683", "CA"], [400.0])
    tail = {str(i) for i in range(679, 685)}
    def k1(a):
        r = a.residue
        if a.element.symbol == "H": return 0
        if r.name == "GTP": return 0 if a.name in PUR+["O6", "N2"] else 4000
        if r.name in ("MG", "HOH"): return 4000
        if r.chain.id == "B" and r.id in tail: return 0
        if r.name == "ARG" and r.id == "601" and a.name not in ("N", "CA", "C", "O"): return 0
        return 4000 if a.name in ("N", "CA", "C", "O") else 500
    x0 = pos.value_in_unit(nm).copy(); pos, e0, e1, fm = restrained_min(top, pos, k1, 600, om); x1 = pos.value_in_unit(nm)*10
    idx = {(r.chain.id, r.id, r.name): {a.name: a.index for a in r.atoms()} for r in top.residues()}; r601 = []
    for i in range(6):
        g = idx["N", str(i+1), "GTP"]; r601.append(min(np.linalg.norm(x1[p[a]]-x1[g[b]]) for (c, n, nme), p in idx.items() if n == "601" and nme == "ARG" for a in ("NE", "CZ", "NH1", "NH2") for b in PUR+["O6", "N2"]))
    bb = [a.index for a in top.atoms() if a.name == "CA" and a.residue.name != "CA"]; rep["relax"] = dict(E0=e0, E1=e1, max_force=fm, R601_base_min_A=[round(float(v), 2) for v in r601], CA_rmsd_A=round(float(np.sqrt(((x1[bb]-x0[bb]*10)**2).sum(1).mean())), 3), omega_B683=round(float(dih(*[x1[B[k]] for k in (("682", "CA"), ("682", "C"), ("683", "N"), ("683", "CA"))])), 1)); print(rep["relax"], flush=True)
    app.PDBxFile.writeFile(top, pos, open(OUT/"GTP_relaxed.cif", "w"), keepIds=True); json.dump(rep, open(OUT/"relax_report.json", "w"), indent=1)

def load_relaxed():
    hydrogen_definitions(); top, pos = load_cif(OUT/"GTP_relaxed.cif"); x1 = pos.value_in_unit(nm)*10
    P0, G, MGx, Wx = [], [], [], []
    for r in top.residues():
        at = {a.name: x1[a.index] for a in r.atoms()}
        if r.chain.id == "N": G.append({k: v for k, v in at.items() if k[0] != "H"})
        elif r.chain.id == "M": MGx.append(at["MG"])
        elif r.chain.id == "W": Wx.append(at)
        else:
            if not P0 or P0[-1][0] != r.chain.id: P0.append((r.chain.id, []))
            P0[-1][1].append((int(r.id), r.name, at))
    return P0, G, MGx, Wx

def af3_pyr(folder, rn):
    mm_ = gemmi.read_structure(str(ROOT/f"inputs/af3/{folder}/fold_{folder}_model_{3 if rn == 'CTP' else 0}.cif"))[0]; return {a.name: np.array(a.pos.tolist()) for a in next(r for c in mm_ for r in c if r.name == rn)}
TPL = {"CTP": af3_pyr("wt_6ctp_6mg", "CTP"), "UTP": af3_pyr("wt_6utp_6mg_fork", "UTP")}
def swap(g, c):
    g = dict(g)
    if c == "dGTP": g.pop("O2'"); return g
    if c == "ATP": g["N6"] = g["C6"]+(g["O6"]-g["C6"])/np.linalg.norm(g["O6"]-g["C6"])*1.34; g.pop("O6"); g.pop("N2"); return g
    t = TPL[c]; R, tr = kabsch(np.array([t[k] for k in ("C1'", "O4'", "C2'", "N1", "C2", "C6")]), np.array([g[k] for k in ("C1'", "O4'", "C2'", "N9", "C4", "C8")]))
    for k in PUR+["O6", "N2"]: g.pop(k)
    for k in t:
        if "'" not in k and k not in g and k[0] != "P": g[k] = R@t[k]+tr
    return g

def swap_condition(cond):
    P0, G, MGx, Wx = load_relaxed(); ref = np.array([x for _, rs in P0 for _, _, at in rs for x in at.values()])
    rn = {"dGTP": "DGT", "Apo": None}.get(cond, cond); tp, X = build(P0, [swap(g, cond) for g in G] if rn else [], MGx, [w["O"] for w in Wx], rn)
    if rn:
        M_ = app.Modeller(tp, X); M_.addHydrogens(None, pH=CFG["pH"], variants=variants(tp), platform=PLAT); tp, X = M_.topology, np.array(M_.positions.value_in_unit(nm))*nm
        Y, e0, e1, fm = restrained_min(tp, X, lambda a: None if a.residue.name not in NTP_RES+("HOH",) else (0 if a.element.symbol == "H" else 2000), 400)
    else: Y, e0, e1, fm = X, None, None, None
    y = Y.value_in_unit(nm)*10; prot = [a.index for a in tp.atoms() if a.residue.chain.id in "ABCDEF"]; pr = y[prot]
    ntp = [a.index for a in tp.atoms() if a.residue.name in NTP_RES and a.element.symbol != "H"]; ph = [a.index for a in tp.atoms() if a.residue.chain.id in "ABCDEF" and a.element.symbol != "H"]
    r = dict(atoms=tp.getNumAtoms(), protein_atoms=len(prot), protein_max_shift_vs_shared_A=round(float(np.abs(pr-ref).max()), 4) if len(pr) == len(ref) else "ATOM COUNT DIFFERS", min_ntp_protein_heavy_A=round(float(cKDTree(y[ph]).query(y[ntp])[0].min()), 2) if ntp else None, E0=e0, E1=e1, max_force=fm)
    app.PDBxFile.writeFile(tp, Y, open(OUT/f"{cond}_dry.cif", "w"), keepIds=True); json.dump(r, open(OUT/f"{cond}_prep.json", "w"), indent=1); print(cond, r, flush=True)

if __name__ == "__main__":
    if sys.argv[1] == "relax": relax()
    elif sys.argv[1] == "swap": swap_condition(sys.argv[2])
