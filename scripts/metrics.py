"""Per-site geometry used by QC, analysis and tests. Input: mdtraj trajectory (nm) of the solute. Output: arrays (frames, 6 sites)."""
from common import *; import mdtraj as md
RING6 = ["CG", "CD1", "CE1", "CZ", "CE2", "CD2"]; BASE = {"ATP": ["C2", "C4", "C5", "C6", "C8", "N1", "N3", "N7", "N9"], "CTP": ["N1", "C2", "N3", "C4", "C5", "C6"]}
BASE.update(DGT=BASE["ATP"], GTP=BASE["ATP"], UTP=BASE["CTP"]); PHOS = lambda n: n[0] == "P" or n[:2] in ("O1", "O2", "O3") and n[-1] in "ABG"; SUGAR = lambda n: "'" in n
class Sites:
    """Index bookkeeping. Site i = nucleotide i with its own (cis) chain and the adjacent (trans) chain; defined on the protein alone so Apo has the same sites."""
    def __init__(s, top, xyz0):
        s.top = top; s.at = {}
        for a in top.atoms: s.at[(a.residue.chain.chain_id or "?", a.residue.resSeq, a.name)] = a.index
        s.ch = [c for c in "ABCDEF" if (c, 421, "NZ") in s.at]; r = {c: xyz0[s.at[(c, 609, "CZ")]] for c in s.ch}
        s.trans = {c: min((d for d in s.ch if d != c), key=lambda d: np.linalg.norm(r[d]-xyz0[s.at[(c, 421, "NZ")]])) for c in s.ch} if len(s.ch) > 1 else {c: None for c in s.ch}
        ntp = [x for x in top.residues if x.name in NTP_RES]; s.kind = ntp[0].name if ntp else None; mg = [a.index for a in top.atoms if a.residue.name == "MG"]; s.ntp, s.mg = {}, {}
        for c in s.ch:
            if ntp:
                x = min(ntp, key=lambda q: np.linalg.norm(xyz0[[a.index for a in q.atoms if a.name == "PB"][0]]-xyz0[s.at[(c, 421, "NZ")]])); s.ntp[c] = {a.name: a.index for a in x.atoms}
                s.mg[c] = min(mg, key=lambda m: np.linalg.norm(xyz0[m]-xyz0[s.ntp[c]["PG"]]))
    def i(s, c, n, names): return [s.at[(c, n, k)] for k in names if (c, n, k) in s.at]
    def side(s, c, n):
        return [v for (cc, nn, k), v in s.at.items() if cc == c and nn == n and k not in ("N", "CA", "C", "O", "OXT") and k[0] != "H"]
    def res(s, c, n): return [v for (cc, nn, k), v in s.at.items() if cc == c and nn == n and k[0] != "H"]
def plane(x):
    y = x-x.mean(1, keepdims=True); return np.linalg.svd(y)[2][:, 2]
def dmin(x, A, B):
    if not len(A) or not len(B): return np.full(len(x), np.nan)
    return np.sqrt(((x[:, A][:, :, None]-x[:, B][:, None])**2).sum(-1)).min((1, 2))*10
def stacking(x, ring, base):
    a, b = x[:, ring], x[:, base]; ca, cb = a.mean(1), b.mean(1); na, nb = plane(a), plane(b); v = ca-cb; d = np.linalg.norm(v, axis=1)*10; ang = np.degrees(np.arccos(np.clip(np.abs((na*nb).sum(1)), 0, 1)))
    off = np.minimum(*[np.linalg.norm(v-(v*n).sum(1)[:, None]*n, axis=1)*10 for n in (na, nb)]); return d, ang, off
def dihedral(x, q):
    p = x[:, q]; b0, b1, b2 = p[:, 0]-p[:, 1], p[:, 2]-p[:, 1], p[:, 3]-p[:, 2]; b1 = b1/np.linalg.norm(b1, axis=1)[:, None]; v = b0-(b0*b1).sum(1)[:, None]*b1; w = b2-(b2*b1).sum(1)[:, None]*b1; return np.degrees(np.arctan2((np.cross(b1, v)*w).sum(1), (v*w).sum(1)))
def site_metrics(x, s):
    """dict name -> (frames, sites). Names are stable across conditions; nucleotide terms are NaN in Apo."""
    out = {}; put = lambda k, v: out.setdefault(k, []).append(v); nan = np.full(len(x), np.nan)
    for c in s.ch:
        t = s.trans[c]
        for q in (621, 628):
            ring = s.i(c, q, RING6)
            v = stacking(x, ring, [s.ntp[c][k] for k in BASE[s.kind]]) if s.kind else (nan,)*3
            for k, y in zip(("dist", "angle", "offset"), v): put(f"F{q}_base_{k}", y)
            put(f"F{q}_base_stacked", np.where(np.isnan(v[0]), np.nan, (v[0] < 5.5) & (v[1] < 30) & (v[2] < 2.0)))   # PLIP definition
        put("F621_F628_dist", np.linalg.norm(x[:, s.i(c, 621, RING6)].mean(1)-x[:, s.i(c, 628, RING6)].mean(1), axis=1)*10); put("F621_Ploop_dist", np.linalg.norm(x[:, s.i(c, 621, RING6)].mean(1)-x[:, s.at[(c, 423, "CA")]], axis=1)*10)
        for q in (631, 632):
            for nme, idx in (("phi", [(q-1, "C"), (q, "N"), (q, "CA"), (q, "C")]), ("psi", [(q, "N"), (q, "CA"), (q, "C"), (q+1, "N")]), ("omega", [(q-1, "CA"), (q-1, "C"), (q, "N"), (q, "CA")])): put(f"P{q}_{nme}", dihedral(x, [s.at[(c, a, b)] for a, b in idx]))
        P = s.side(c, 631); put("P631_618", dmin(x, P, s.res(c, 618))); put("P631_620", dmin(x, P, s.res(c, 620))); put("P631_anchor", np.fmin(out["P631_618"][-1], out["P631_620"][-1])); put("P632_own", dmin(x, s.side(c, 632), sum([s.res(c, k) for k in range(385, 629)], [])))
        if t:
            put("P631_trans", dmin(x, P, sum([s.res(t, k) for k in range(595, 623)], []))); nz = s.i(c, 623, ["NZ"]); put("K623_D613t", dmin(x, nz, s.i(t, 613, ["OD1", "OD2"]))); put("K623_D611t", dmin(x, nz, s.i(t, 611, ["OD1", "OD2"]))); put("K623_G612t", dmin(x, nz, s.i(t, 612, ["O"])))
        cap = [s.at[(c, k, "CA")] for k in range(623, 633)]; put("cap_Ploop_dist", np.linalg.norm(x[:, cap].mean(1)-x[:, [s.at[(c, k, "CA")] for k in range(415, 424)]].mean(1), axis=1)*10)
        if s.kind:
            n = s.ntp[c]; ph = [n[k] for k in n if k[0] == "O" and k[-1] in "ABG"]; gam = [n[k] for k in ("O1G", "O2G", "O3G")]; bs = [v for k, v in n.items() if "'" not in k and k[0] in "NOC" and not k[-1] in "ABG"]
            put("K421_phos", dmin(x, s.i(c, 421, ["NZ"]), ph)); put("H558_gamma", dmin(x, s.i(c, 558, ["ND1", "NE2"]), gam)); put("R601_base", dmin(x, s.i(c, 601, ["NE", "NH1", "NH2"]), bs)); put("E445_PG", dmin(x, s.i(c, 445, ["OE1", "OE2"]), [n["PG"]]))
            if t: put("R609t_gamma", dmin(x, s.i(t, 609, ["NE", "NH1", "NH2"]), gam)); put("K607t_gamma", dmin(x, s.i(t, 607, ["NZ"]), gam))
            ox = [a.index for a in s.top.atoms if a.element.symbol == "O"]; m = s.mg[c]; near = [i for i in ox if np.linalg.norm(x[0, i]-x[0, m]) < .8]; put("Mg_coordination", (np.linalg.norm(x[:, near]-x[:, [m]], axis=2) < .26).sum(1).astype(float))
    return {k: np.array(v).T for k, v in out.items()}
POCKET = [402, 415, 416, 417, 418, 419, 420, 421, 422, 423, 424, 445, 457, 458, 516, 558, 601, 617, 619, 621, 623, 626, 628]; POCKET_T = [570, 607, 609, 611, 612, 613]
def contact_occupancy(x, s, cut=4.0):
    """(sites, residues, [base, sugar, triphosphate]) fraction of frames with a heavy-atom contact."""
    M = np.full((len(s.ch), len(POCKET)+len(POCKET_T), 3), np.nan)
    if s.kind:
        for i, c in enumerate(s.ch):
            n = s.ntp[c]; hv = {k: v for k, v in n.items() if k[0] != "H"}; part = [[v for k, v in hv.items() if not SUGAR(k) and not PHOS(k)], [v for k, v in hv.items() if SUGAR(k)], [v for k, v in hv.items() if PHOS(k)]]
            for j, (cc, r) in enumerate([(c, r) for r in POCKET]+[(s.trans[c], r) for r in POCKET_T]):
                R = s.res(cc, r) if cc else []
                for k in range(3): M[i, j, k] = (dmin(x, R, part[k]) <= cut).mean() if R else np.nan
    return M
def load(path, traj=None, stride=1):
    top, pos = load_cif(path); ids = [c.id for c in top.chains()]; t = md.Topology.from_openmm(top)
    for c, i in zip(t.chains, ids): c.chain_id = i
    x0 = pos.value_in_unit(u.nanometer); sol = [a.index for a in t.atoms if a.residue.chain.chain_id not in ("S", "I")]
    if len(sol) < t.n_atoms: t, x0 = t.atom_slice(sol) if hasattr(t, "atom_slice") else t.subset(sol), x0[sol]
    if not any(c.chain_id for c in t.chains):
        for c, i in zip(t.chains, ids): c.chain_id = i
    if traj is None: return t, x0[None]
    x = np.concatenate([md.load_xtc(str(f), top=t, stride=stride).xyz for f in traj]); return t, x
def require_production(reps=3):
    """Figures and movies read finished production runs in simulations/ only. Pilots, smoke tests and partial runs are refused."""
    miss = [f"{c}/rep{r}" for c in CFG["conditions"] for r in range(1, reps+1) if not (ROOT/f"simulations/{c}/rep{r}/production.done").exists()]
    if miss: sys.exit(f"No figure or movie was made: production is missing or unfinished for {len(miss)} of {5*reps} runs ({', '.join(miss[:4])}, ...).")
