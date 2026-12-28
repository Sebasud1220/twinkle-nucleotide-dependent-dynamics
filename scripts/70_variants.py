#!/usr/bin/env python3
"""What the four deletions remove, measured on the structures, and what the mass photometry peaks can be.

Static structure-based analysis only: no molecular dynamics is involved and none of this establishes a mechanism.
  mass       monomer masses, and the oligomer each measured peak is consistent with
  interface  buried surface and cross-subunit contacts, by region, on the prepared hexamer
  geometry   subunit-to-subunit rotation and rise; the ring size a given interface rotation closes at
  dna        residue-to-DNA contacts in 8E2L (the one experimental structure here that holds DNA)
  pocket     nucleotide contacts that each deletion removes
Writes analysis/variants/*.csv|json. Idempotent: finished outputs are skipped unless --force.
"""
from common import *
import pandas as pd
import json, argparse, itertools, collections
import mdtraj as md
OUT = ROOT/"analysis/variants"; OUT.mkdir(parents=True, exist_ok=True)
SEQ_RANGE = (FIRST, LAST)
REG_OF = {}
for _n, (_a, _b) in REGIONS.items():
    for _r in range(_a, _b+1): REG_OF[_r] = _n
def region(r): return REG_OF.get(r, "other")
def deleted(v): return {r for a, b in VARIANTS[v] for r in range(a, b+1)}
def done(p, force): return p.exists() and not force

def seq():
    t = md.load(ROOT/"structures/Apo_dry.cif"); c = next(iter(t.top.chains))
    three = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H",
             "HID": "H", "HIE": "H", "HIP": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
             "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
    return {r.resSeq: three[r.name] for r in c.residues if r.name in three}

def mw(s): return sum(AA_MASS[a] for a in s.values())/1000 + 0.018015      # kDa, average masses, no tag

def mass_table(force=False):
    p = OUT/"mass_arithmetic.csv"
    if done(p, force): return print(f"skip {p.name}")
    S = seq(); M = {"WT": mw(S)}
    rows = [dict(construct="WT", residues_removed=0, monomer_kDa=round(M["WT"], 2), pct_of_WT=100.0)]
    for v in VARIANTS:
        d = deleted(v); s = {k: a for k, a in S.items() if k not in d}; M[v] = mw(s)
        rows.append(dict(construct=v, residues_removed=len(S)-len(s), monomer_kDa=round(M[v], 2), pct_of_WT=round(100*M[v]/M["WT"], 1)))
    pd.DataFrame(rows).to_csv(p, index=False)
    # the measured peaks, read two ways: the axis built on the WT monomer mass, or on the construct's own
    pk = pd.read_csv(ROOT/"inputs/paper_archive/Data/Peaks.csv"); out = []
    for _, r in pk.iterrows():
        v = r["sample"]
        if v not in M: continue
        for axis, m_axis in (("WT monomer", M["WT"]), ("own monomer", M[v])):
            mass = r.subunits*m_axis; n_own = mass/M[v]
            out.append(dict(construct=v, series=r.series, peak_subunits=round(r.subunits, 2), height=round(r.height, 1),
                            axis=axis, particle_kDa=round(mass, 1), subunits_of_this_construct=round(n_own, 2),
                            nearest_integer=int(round(n_own)), off_by=round(abs(n_own-round(n_own)), 2),
                            ratio_to_this_construct_hexamer=round(mass/(6*M[v]), 2)))
    pd.DataFrame(out).to_csv(OUT/"mass_peaks.csv", index=False)
    # the ratio between a construct's peaks needs no monomer mass at all
    rr = []
    for v, g in pk.groupby("sample"):
        g = g.sort_values("subunits")
        for i in range(1, len(g)):
            a, b = g.iloc[i-1], g.iloc[i]
            rr.append(dict(construct=v, lower_peak=round(a.subunits, 2), upper_peak=round(b.subunits, 2),
                           ratio=round(b.subunits/a.subunits, 2), ratio_to_main=None))
        if len(g) > 2:
            m = g.iloc[1]      # the ring species: the middle peak
            rr.append(dict(construct=v, lower_peak=round(m.subunits, 2), upper_peak=round(g.iloc[-1].subunits, 2),
                           ratio=round(g.iloc[-1].subunits/m.subunits, 2), ratio_to_main="largest / ring species"))
    pd.DataFrame(rr).to_csv(OUT/"mass_peak_ratios.csv", index=False); print(f"wrote {p.name}, mass_peaks.csv, mass_peak_ratios.csv")

def chains(t): return [c.chain_id for c in t.top.chains]
def heavy(t, cid): return [a.index for a in t.top.atoms if a.residue.chain.chain_id == cid and a.element.symbol != "H"]

def neighbours(t):
    """ordered ring: the partner whose R609 sits in each subunit's own site, as metrics.Sites defines it"""
    x = t.xyz[0]; at = {(a.residue.chain.chain_id, a.residue.resSeq, a.name): a.index for a in t.top.atoms}
    cs = [c for c in chains(t) if (c, 421, "NZ") in at]
    return {c: min((d for d in cs if d != c), key=lambda d: np.linalg.norm(x[at[(d, ARG_FINGER, "CZ")]]-x[at[(c, 421, "NZ")]])) for c in cs}

def interface(force=False):
    p = OUT/"interface_by_region.csv"
    if done(p, force): return print(f"skip {p.name}")
    t = md.load(ROOT/"structures/Apo_dry.cif"); t = t.atom_slice([a.index for a in t.top.atoms if a.element.symbol != "H"])
    nb = neighbours(t); rows = []
    for c, d in nb.items():
        sub = {k: t.atom_slice([a.index for a in t.top.atoms if a.residue.chain.chain_id in k]) for k in (c, d, c+d)}
        sasa = {k: md.shrake_rupley(v, mode="residue")[0]*100 for k, v in sub.items()}      # nm^2 -> A^2
        key = {k: [(r.chain.chain_id, r.resSeq) for r in sub[k].top.residues] for k in sub}
        alone = {}
        for k in (c, d):
            alone.update(dict(zip(key[k], sasa[k])))
        pair = dict(zip(key[c+d], sasa[c+d]))
        bur = collections.Counter()
        for k, a in alone.items(): bur[(k[0], region(k[1]))] += max(0.0, a-pair[k])
        # cross-subunit heavy-atom contacts under 4.5 A
        pairs = md.compute_neighbors(sub[c+d], 0.45, heavy(sub[c+d], c), haystack_indices=heavy(sub[c+d], d))[0]
        top2 = sub[c+d].top; cont = collections.Counter(region(top2.atom(i).residue.resSeq) for i in pairs)
        for ch, role in ((c, "cis"), (d, "trans")):
            for reg in list(REGIONS)+["other"]:
                b = bur[(ch, reg)]
                if b < 1 and not cont.get(reg): continue
                rows.append(dict(interface=f"{c}-{d}", chain=ch, role=role, region=reg, buried_A2=round(b, 1),
                                 contact_atoms=cont.get(reg, 0) if role == "cis" else None))
    df = pd.DataFrame(rows); df.to_csv(p, index=False)
    tot = df.groupby(["interface", "role"]).buried_A2.sum().groupby("role").agg(["mean", "std"])
    s = df.groupby(["role", "region"]).buried_A2.agg(["mean", "std"]).reset_index()
    s["pct_of_interface"] = [round(100*m/tot.loc[r, "mean"], 1) for r, m in zip(s.role, s["mean"])]
    s.round(1).to_csv(OUT/"interface_summary.csv", index=False); print(f"wrote {p.name}, interface_summary.csv")

def kabsch(P, Q):
    Pc, Qc = P-P.mean(0), Q-Q.mean(0); V, S, W = np.linalg.svd(Pc.T@Qc)
    d = np.sign(np.linalg.det(V@W)); D = np.diag([1, 1, d]); R = (V@D@W).T
    return R, Q.mean(0)-R@P.mean(0)

def screw(R, tvec):
    ang = np.degrees(np.arccos(np.clip((np.trace(R)-1)/2, -1, 1)))
    w, v = np.linalg.eig(R); ax = np.real(v[:, np.argmin(np.abs(w-1))]); ax /= np.linalg.norm(ax)
    return ang, ax, float(ax@tvec)

def geometry(force=False):
    p = OUT/"ring_geometry.csv"
    if done(p, force): return print(f"skip {p.name}")
    rows = []
    for name, path, off in (("AF3 hexamer (prepared)", ROOT/"structures/Apo_dry.cif", 0), ("8E2L (Lates, cryo-EM)", ROOT/"inputs/pdb/8e2l.cif", -LC_OFFSET)):
        t = md.load(path); sel = {}
        for a in t.top.atoms:
            if a.name == "CA" and a.residue.name != "CA":
                h = a.residue.resSeq + off                      # human numbering
                if h in CORE: sel.setdefault(a.residue.chain.chain_id, {})[h] = a.index
        sel = {k: v for k, v in sel.items() if len(v) > 100}
        try: nb = neighbours(t) if off == 0 else None
        except Exception: nb = None
        order = list(sel)
        pairs = [(c, nb[c]) for c in order if nb and nb.get(c) in sel] or [(a, b) for a, b in itertools.combinations(order, 2)]
        for c, d in pairs:
            common = sorted(set(sel[c]) & set(sel[d]))
            if len(common) < 100: continue
            P = t.xyz[0][[sel[c][r] for r in common]]*10; Q = t.xyz[0][[sel[d][r] for r in common]]*10
            R, tv = kabsch(P, Q); ang, ax, rise = screw(R, tv)
            rmsd = float(np.sqrt((((P@R.T+tv)-Q)**2).sum(1).mean()))
            rows.append(dict(structure=name, pair=f"{c}->{d}", rotation_deg=round(ang, 1), rise_A=round(abs(rise), 2),
                             ring_size_if_closed=round(360/ang, 2) if ang > 1 else None, superposition_rmsd_A=round(rmsd, 2)))
    df = pd.DataFrame(rows)
    if len(df):     # keep, for the all-pairs case, only the nearest-neighbour rotations (the smallest rotation per structure)
        keep = []
        for s, g in df.groupby("structure"):
            m = g.rotation_deg.min(); keep.append(g[g.rotation_deg < m*1.5])
        df = pd.concat(keep)
    df.to_csv(p, index=False)
    need = {"n": [6, 7, 11.11, 12, 13.45], }
    pd.DataFrame([dict(ring_size=n, rotation_needed_deg=round(360/n, 1)) for n in need["n"]]).to_csv(OUT/"ring_size_vs_rotation.csv", index=False)
    print(f"wrote {p.name}, ring_size_vs_rotation.csv")

def dna(force=False):
    p = OUT/"dna_contacts_8e2l.csv"
    if done(p, force): return print(f"skip {p.name}")
    t = md.load(ROOT/"inputs/pdb/8e2l.cif"); t = t.atom_slice([a.index for a in t.top.atoms if a.element.symbol != "H"])
    dna_at = [a.index for a in t.top.atoms if a.residue.name.startswith("D") and len(a.residue.name) == 2]
    prot = [a.index for a in t.top.atoms if a.residue.is_protein]
    if not dna_at: return print("8E2L holds no DNA chain")
    x = t.xyz[0]; rows = []
    for ri in sorted({t.top.atom(i).residue.index for i in prot}):
        at = [a.index for a in t.top.residue(ri).atoms]
        d = np.sqrt(((x[at][:, None, :]-x[dna_at][None])**2).sum(-1)).min()*10
        if d > 8: continue
        r = t.top.residue(ri); h = r.resSeq - LC_OFFSET
        rows.append(dict(chain=r.chain.chain_id, lates_resSeq=r.resSeq, human_resSeq=h, residue=r.name,
                         region=region(h), min_distance_to_DNA_A=round(float(d), 2), contact=bool(d <= 4.5)))
    allr = []      # every region, no distance cut, so "no contact" is a measured statement
    for ri in sorted({t.top.atom(i).residue.index for i in prot}):
        r = t.top.residue(ri); at = [a.index for a in r.atoms]
        d = np.sqrt(((x[at][:, None, :]-x[dna_at][None])**2).sum(-1)).min()*10
        allr.append(dict(chain=r.chain.chain_id, human_resSeq=r.resSeq-LC_OFFSET, region=region(r.resSeq-LC_OFFSET), min_distance_to_DNA_A=round(float(d), 2)))
    ar = pd.DataFrame(allr); ar.groupby("region").min_distance_to_DNA_A.agg(["min", "median"]).round(2).to_csv(OUT/"dna_min_distance_by_region.csv")
    df = pd.DataFrame(rows).sort_values("min_distance_to_DNA_A"); df.to_csv(p, index=False)
    s = df[df.contact].groupby("region").agg(residues=("human_resSeq", "nunique"), chains=("chain", "nunique")).reset_index()
    s.to_csv(OUT/"dna_contacts_by_region.csv", index=False); print(f"wrote {p.name}, dna_contacts_by_region.csv ({df.contact.sum()} contacts)")

def pocket(force=False):
    p = OUT/"pocket_contacts_removed.csv"
    if done(p, force): return print(f"skip {p.name}")
    rows = []
    for cond in [c for c in CONDITIONS if c != "Apo"]:
        f = ROOT/f"structures/{cond}_dry.cif"
        if not f.exists(): continue
        t = md.load(f); t = t.atom_slice([a.index for a in t.top.atoms if a.element.symbol != "H"])
        lig = [a.index for a in t.top.atoms if a.residue.name in NTP_RES]; x = t.xyz[0]
        near = md.compute_neighbors(t, 0.45, lig, haystack_indices=[a.index for a in t.top.atoms if a.residue.is_protein])[0]
        res = {(t.top.atom(i).residue.chain.chain_id, t.top.atom(i).residue.resSeq) for i in near}
        for v in VARIANTS:
            d = deleted(v); hit = sorted({r for c, r in res if r in d})
            rows.append(dict(condition=cond, construct=v, pocket_residues_total=len({r for _, r in res}),
                             pocket_residues_removed=len(hit), residues=";".join(map(str, hit))))
    pd.DataFrame(rows).to_csv(p, index=False); print(f"wrote {p.name}")

def radii(force=False):
    """how far each region sits from the ring axis: which parts line the central channel"""
    p = OUT/"channel_radius.csv"
    if done(p, force): return print(f"skip {p.name}")
    rows = []
    for name, path, off in (("AF3 hexamer (prepared)", ROOT/"structures/Apo_dry.cif", 0), ("8E2L", ROOT/"inputs/pdb/8e2l.cif", -LC_OFFSET)):
        t = md.load(path); ca = [(a.index, a.residue.chain.chain_id, a.residue.resSeq+off) for a in t.top.atoms if a.name == "CA" and a.residue.name != "CA"]
        x = t.xyz[0]*10; P = x[[i for i, _, _ in ca]]
        c0 = P.mean(0); u, s, vt = np.linalg.svd(P-c0); ax = vt[2]        # ring axis = least-variance direction of the CA cloud
        rad = np.linalg.norm((P-c0) - np.outer((P-c0)@ax, ax), axis=1)
        z = (P-c0)@ax
        if np.median(z[[k for k, (_, _, r) in enumerate(ca) if region(r) == "ZBD"]] if any(region(r) == "ZBD" for _, _, r in ca) else z) < 0: ax, z = -ax, -z     # +z = the face the ZBD sits on
        for (i, ch, r), rr, zz in zip(ca, rad, z): rows.append(dict(structure=name, chain=ch, human_resSeq=r, region=region(r), radius_A=round(float(rr), 1), axial_A=round(float(zz), 1)))
    df = pd.DataFrame(rows); df.to_csv(p, index=False)
    df.groupby(["structure", "region"]).agg(radius_min=("radius_A", "min"), radius_median=("radius_A", "median"), radius_max=("radius_A", "max"),
                                            axial_median=("axial_A", "median"), axial_min=("axial_A", "min"), axial_max=("axial_A", "max")).round(1).to_csv(OUT/"channel_radius_summary.csv")
    print(f"wrote {p.name}, channel_radius_summary.csv")

def tail_position(force=False):
    """where AlphaFold3 puts the tail (633-684), across every model: radius from the ring axis, and distance to the
    residues that touch ssDNA in 8E2L. AF3 pLDDT for this stretch is about 37, so this is a hypothesis, not a conformation."""
    p = OUT/"tail_position.csv"
    if done(p, force): return print(f"skip {p.name}")
    DNA_RES = sorted(pd.read_csv(OUT/"dna_contacts_8e2l.csv").query("contact").human_resSeq.unique()) if (OUT/"dna_contacts_8e2l.csv").exists() else []
    rows = []
    for d in sorted((ROOT/"inputs/af3").iterdir()):
        for f in sorted(d.glob("*_model_*.cif")):
            t = md.load(f); ca = [(a.index, a.residue.chain.chain_id, a.residue.resSeq+AF3_OFFSET) for a in t.top.atoms if a.name == "CA" and a.residue.name != "CA"]
            if not ca: continue
            x = t.xyz[0]*10; P = x[[i for i, _, _ in ca]]; c0 = P.mean(0); vt = np.linalg.svd(P-c0)[2]; ax = vt[2]
            rad = np.linalg.norm((P-c0)-np.outer((P-c0)@ax, ax), axis=1)
            dna_idx = [i for (i, ch, r) in ca if r in DNA_RES]; D = x[dna_idx] if dna_idx else None
            for (i, ch, r), rr in zip(ca, rad):
                if region(r) != "tail": continue
                dd = float(np.linalg.norm(D-x[i], axis=1).min()) if D is not None else np.nan
                rows.append(dict(model=f"{d.name}/{f.name.split('_model_')[1][0]}", chain=ch, human_resSeq=r, radius_A=round(float(rr), 1),
                                 min_dist_to_DNA_binding_residues_A=round(dd, 1)))
    df = pd.DataFrame(rows); df.to_csv(p, index=False)
    g = df.groupby("human_resSeq").agg(radius_median=("radius_A", "median"), radius_min=("radius_A", "min"),
                                       dna_loop_median=("min_dist_to_DNA_binding_residues_A", "median"),
                                       dna_loop_min=("min_dist_to_DNA_binding_residues_A", "min"), n=("chain", "size")).round(1)
    g.to_csv(OUT/"tail_position_by_residue.csv"); print(f"wrote {p.name}, tail_position_by_residue.csv ({df.model.nunique()} models)")

F = dict(mass=mass_table, interface=interface, geometry=geometry, dna=dna, pocket=pocket, radii=radii, tail=tail_position)
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("steps", nargs="*", choices=list(F)+["all"], default=["all"]); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); [F[k](a.force) for k in (list(F) if "all" in a.steps else a.steps)]
