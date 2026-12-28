#!/usr/bin/env python3
"""Phase 1: validate AF3 models and experimental structures. Writes analysis/validation/*.csv|json (summaries only)."""
import json, sys, itertools
from pathlib import Path
import numpy as np, pandas as pd, gemmi
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); from config.project import *
OUT = ROOT/"analysis/validation"; OUT.mkdir(parents=True, exist_ok=True)
AF3 = {"GTP": "wt_6gtp_6mg", "CTP": "wt_6ctp_6mg", "UTP_fork": "wt_6utp_6mg_fork"}
RING = {"PHE": ["CG","CD1","CD2","CE1","CE2","CZ"]}
PUR = ["N9","C8","N7","C5","C6","N1","C2","N3","C4"]; PYR = ["N1","C2","N3","C4","C5","C6"]
GAMMA = ["O1G","O2G","O3G"]

def xyz(res, names): return np.array([list(res[n][0].pos) for n in names if n in res])
def plane(X):
    c = X.mean(0); return c, np.linalg.svd(X-c)[2][2]
def ring_geom(phe, nuc):
    base = xyz(nuc, PUR if "N9" in nuc else PYR); r = xyz(phe, RING["PHE"])
    if len(r) < 6: return None
    cb, nb = plane(base); cr, nr = plane(r); d = cr-cb
    ang = np.degrees(np.arccos(min(1, abs(nb@nr)))); lat = np.linalg.norm(d-(d@nb)*nb)
    return dict(centroid=np.linalg.norm(d), lateral=lat, angle=ang, closest=np.min(np.linalg.norm(base[:,None]-r[None],axis=-1)))
def kabsch(P, Q):
    p, q = P.mean(0), Q.mean(0); U,S,Vt = np.linalg.svd((P-p).T@(Q-q)); D = np.diag([1,1,np.sign(np.linalg.det(U@Vt))])
    R = (U@D@Vt).T; return R, q-R@p, np.sqrt((((P-p)@R.T-(Q-q))**2).sum(1).mean())
def ca(chain, resnums, off):
    d = {r.seqid.num+off: list(r["CA"][0].pos) for r in chain if "CA" in r}; return {k: np.array(d[k]) for k in resnums if k in d}

def analyse(st, tag, off):
    m = st[0]; prot = [c for c in m if sum(1 for r in c if "CA" in r) > 100]
    res = {c.name: {r.seqid.num+off: r for r in c if "CA" in r} for c in prot}
    nucs = [(c.name, r) for c in m for r in c if r.name in ("ATP","GTP","CTP","UTP","DGT","TTP","ADP")]
    mgs = [r[0].pos for c in m for r in c if r.name == "MG"]
    # ring order from helicase centroids
    cen = {n: np.mean([v for v in ca(m[n], CORE, off).values()],0) for n in res}
    C = np.array(list(cen.values())); ctr = C.mean(0); _,_,V = np.linalg.svd(C-ctr); ax = V[2]
    ang = {n: np.arctan2((x-ctr)@V[1], (x-ctr)@V[0]) for n,x in cen.items()}; ring = sorted(ang, key=ang.get)
    rise = {n: float((cen[n]-ctr)@ax) for n in ring}; rad = {n: float(np.linalg.norm((cen[n]-ctr)-((cen[n]-ctr)@ax)*ax)) for n in ring}
    pockets = []
    for cn, r in nucs:
        pg = np.array(list(r["PB"][0].pos)); 
        cis = min(res, key=lambda k: np.linalg.norm(np.array(list(res[k][421]["NZ"][0].pos if "NZ" in res[k][421] else res[k][421]["CA"][0].pos))-pg) if 421 in res[k] else 1e9)
        tr = [k for k in res if k != cis and ARG_FINGER in res[k]]
        g = xyz(r, GAMMA) if "PG" in r else xyz(r, ["O1B","O2B","O3B"])
        def dmin(a, names, X): 
            Y = xyz(a, names); return np.min(np.linalg.norm(Y[:,None]-X[None],axis=-1)) if len(Y) else np.nan
        trans = min(tr, key=lambda k: dmin(res[k][ARG_FINGER], ["NH1","NH2","NE","CA"], g))
        mgd = np.array([[np.linalg.norm(np.array(list(p))-np.array(list(a.pos))) for a in r if a.element.name=="O"] for p in mgs]) if mgs else np.zeros((0,1))
        row = dict(model=tag, nuc=r.name, cis=cis, trans=trans, R609_gamma=dmin(res[trans][609],["NH1","NH2"],g), K421_phos=dmin(res[cis][421],["NZ"],xyz(r,["O1B","O2B","O3B","O1G","O2G","O3G"])),
            E445_gammaP=dmin(res[cis][445],["OE1","OE2","NE2"],xyz(r,["PG"])) if "PG" in r else np.nan,
            nuc_bfac=np.mean([a.b_iso for a in r]))
        if len(mgd):
            j = mgd.min(1).argmin(); mp = np.array(list(mgs[j])); row["Mg_NTP_nO_2.6"] = int((mgd[j]<2.6).sum()); row["Mg_NTP_min"]=mgd[j].min()
            row["Mg_T422_OG1"] = dmin(res[cis][422],["OG1"],mp[None]); row["Mg_D516"] = dmin(res[cis][516],["OD1","OD2"],mp[None])
        for f in (621, 628):
            if f in res[cis] and res[cis][f].name in ("PHE",):
                gg = ring_geom(res[cis][f], r)
                if gg: row |= {f"F{f}_{k}": v for k,v in gg.items()}
        if 601 in res[cis]: row["R601_base"] = dmin(res[cis][601],["NH1","NH2","NE"],xyz(r, PUR if "N9" in r else PYR))
        row["K623_D613trans"] = dmin(res[cis][623],["NZ"],xyz(res[trans][613],["OD1","OD2"])) if 623 in res[cis] and 613 in res[trans] and "NZ" in res[cis][623] else np.nan
        pockets.append(row)
    # clashes: inter-residue heavy atoms < 2.0 A, excluding bonded neighbours / Mg
    ns = gemmi.NeighborSearch(m, st.cell, 3).populate(include_h=False); cs = gemmi.ContactSearch(2.0); cs.ignore = gemmi.ContactSearch.Ignore.AdjacentResidues
    cl = [x for x in cs.find_contacts(ns) if "MG" not in (x.partner1.residue.name, x.partner2.residue.name) and not (x.partner1.atom.name=="SG" and x.partner2.atom.name=="SG") and "ZN" not in (x.partner1.residue.name,x.partner2.residue.name)]
    kinds = pd.Series([ "-".join(sorted("prot" if "CA" in p.residue and p.residue.name!="CA" else ("dna" if p.residue.name in("DA","DC","DG","DT") else "nuc") for p in (x.partner1,x.partner2))) for x in cl]).value_counts().to_dict() if cl else {}
    # cis peptides
    cisP = [f"{n}:{k}" for n in res for k in sorted(res[n]) if k-1 in res[n] and abs(omega(res[n][k-1],res[n][k]))<30]
    return dict(chains={n: (min(res[n]), max(res[n]), len(res[n])) for n in ring}, ring=ring, rise=rise, radius=rad, clashes=kinds, clash_examples=[f"{x.partner1.chain.name}/{x.partner1.residue}/{x.partner1.atom.name}-{x.partner2.chain.name}/{x.partner2.residue}/{x.partner2.atom.name}:{x.dist:.2f}" for x in cl[:6]], cis_peptides=cisP), pockets, res, cen, ctr, ax
def omega(a,b):
    if not all(n in a for n in("CA","C")) or not all(n in b for n in ("N","CA")): return 180
    return np.degrees(gemmi.calculate_dihedral(a["CA"][0].pos,a["C"][0].pos,b["N"][0].pos,b["CA"][0].pos))

conf, pl, pk, geo = [], [], [], {}
store = {}
for lab, d in AF3.items():
    for i in range(5):
        p = ROOT/f"inputs/af3/{d}"; st = gemmi.read_structure(str(p/f"fold_{d}_model_{i}.cif")); tag = f"{lab}_m{i}"
        s = json.load(open(p/f"fold_{d}_summary_confidences_{i}.json")); iptm = np.array(s["chain_pair_iptm"], float); pae = np.array(s["chain_pair_pae_min"], float)
        info, pocks, res, cen, ctr, ax = analyse(st, tag, AF3_OFFSET); store[tag] = (st, res, info, ctr, ax)
        ring = info["ring"]; order = [c.name for c in st[0]]; idx = {n:k for k,n in enumerate(order)}
        adj = [(ring[k], ring[(k+1)%len(ring)]) for k in range(len(ring))]; non = [t for t in itertools.combinations(ring,2) if t not in adj and t[::-1] not in adj]
        g = lambda M, ps: float(np.mean([(M[idx[a],idx[b]]+M[idx[b],idx[a]])/2 for a,b in ps]))
        nuc_ids = [c.name for c in st[0] if len(c)==1 and c[0].name in("GTP","CTP","UTP")]; dna = [c.name for c in st[0] if c[0].name in("DA","DC","DG","DT")]
        nuc_ip = np.mean([max(iptm[idx[n],idx[a]] for a in ring) for n in nuc_ids])
        conf.append(dict(model=tag, ptm=s["ptm"], iptm=s["iptm"], rank=s["ranking_score"], fdis=s["fraction_disordered"], af3_clash=s["has_clash"], iptm_adj=g(iptm,adj), iptm_nonadj=g(iptm,non), PAEmin_adj=g(pae,adj), nuc_iptm=nuc_ip,
            dna_iptm_max=max((iptm[idx[x],idx[a]] for x in dna for a in ring), default=np.nan), dna_paemin=min((pae[idx[x],idx[a]] for x in dna for a in ring), default=np.nan)))
        for rn,(a,b) in {**REGIONS,"F621":(621,621),"F628":(628,628),"P631_632":(631,632),"Nterm32_60":(32,60)}.items():
            v = [np.mean([at.b_iso for at in res[c][k]]) for c in res for k in range(a,b+1)]; pl.append(dict(model=tag, region=rn, plddt=np.mean(v), frac_lt50=np.mean(np.array(v)<50), frac_gt70=np.mean(np.array(v)>70)))
        pk += pocks; geo[tag] = info
for id_, off in (("8e2l",120),("7t8b",0),("7t8c",0)):
    st = gemmi.read_structure(str(ROOT/f"inputs/pdb/{id_}.cif")); st.setup_entities()
    info, pocks, res, cen, ctr, ax = analyse(st, id_.upper(), off); store[id_.upper()] = (st,res,info,ctr,ax); pk += pocks; geo[id_.upper()] = info
json.dump(geo, open(OUT/"geometry.json","w"), indent=1)
C = pd.DataFrame(conf).round(3); C.to_csv(OUT/"af3_confidence.csv", index=False)
PL = pd.DataFrame(pl).pivot(index="model", columns="region", values="plddt").round(1); PL.to_csv(OUT/"af3_plddt.csv")
K = pd.DataFrame(pk); K.round(3).to_csv(OUT/"pockets.csv", index=False)
pd.set_option("display.width",250,"display.max_columns",40)
print(C.to_string(index=False)); print(PL.to_string())
num = K.select_dtypes("number").columns; K["set"] = K.model.str.replace(r"_m\d","",regex=True)
print(K.groupby("set")[list(num)].agg("mean").round(2).T.to_string()); print("SD"); print(K.groupby("set")[[c for c in num if c[:2] in("F6","R6","Mg","E4")]].std().round(2).T.to_string())
for t,i in geo.items():
    if t.endswith(("m0","2L","8B","8C")) or i["clashes"]: print(t, "n=",len(i["ring"]), "ring", "".join(i["ring"]), "rise", [round(x,1) for x in i["rise"].values()], "rad", [round(x) for x in i["radius"].values()], "clash", i["clashes"], i["clash_examples"][:3], "cis", len(i["cis_peptides"]), i["cis_peptides"][:6])
print({k:v["chains"] for k,v in geo.items() if k in("8E2L","7T8B","7T8C")})
import pickle; 
