#!/usr/bin/env python3
"""Phase 1b: cross-structure comparison (starting-structure bias, experimental agreement, DNA, extents)."""
import sys, json, itertools
from pathlib import Path
import numpy as np, pandas as pd, gemmi
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); from config.project import *
OUT = ROOT/"analysis/validation"
geo = json.load(open(OUT/"geometry.json"))
def load(p, off): 
    st = gemmi.read_structure(str(p)); m = st[0]
    return st, {c.name: {r.seqid.num+off: r for r in c if "CA" in r} for c in m if sum(1 for r in c if "CA" in r)>100}
S = {}
for lab,d in (("GTP","wt_6gtp_6mg"),("CTP","wt_6ctp_6mg"),("UTP_fork","wt_6utp_6mg_fork")):
    for i in range(5): S[f"{lab}_m{i}"] = load(ROOT/f"inputs/af3/{d}/fold_{d}_model_{i}.cif", AF3_OFFSET)
for k,o in (("8E2L",120),("7T8B",0),("7T8C",0)): S[k] = load(ROOT/f"inputs/pdb/{k.lower()}.cif", o)
one = lambda r: gemmi.find_tabulated_residue(r.name).one_letter_code.upper()
h = S["GTP_m0"][1]["A"]; seq = {k: one(r) for k,r in h.items()}
print("cap 621-632:", "".join(seq[k] for k in range(621,633)), "| WalkerA", "".join(seq[k] for k in range(415,424)))
same = {t: all("".join(one(c[k]) for k in sorted(c))=="".join(seq[k] for k in sorted(seq)) for c in r.values()) for t,(_,r) in S.items() if "_m" in t}; print("all AF3 chains identical WT sequence:", all(same.values()))
for t in ("7T8B","7T8C","8E2L"):
    c = max(S[t][1].values(), key=len); diff = [f"{seq[k]}{k}{one(c[k])}" for k in sorted(c) if k in seq and one(c[k])!=seq[k]]; n = sum(k in seq for k in c)
    print(t, "observed", n, "identity %.1f%%" % (100*(1-len(diff)/n)), diff if len(diff)<6 else {k: one(c[k]) if k in c else "-" for k in (315,421,422,445,516,558,601,607,609,611,613,621,623,626,628,631,632)})
def fit(P,Q):
    p,q=P.mean(0),Q.mean(0);U,s,Vt=np.linalg.svd((P-p).T@(Q-q));D=np.diag([1,1,np.sign(np.linalg.det(U@Vt))]);R=(U@D@Vt).T
    return R,q-R@p
def pos(c,ks): return np.array([list(c[k]["CA"][0].pos) for k in ks])
def rm(a,b,ks): P,Q=pos(a,ks),pos(b,ks); R,t=fit(P,Q); return np.sqrt((((P@R.T+t)-Q)**2).sum(1).mean())
ref = S["GTP_m0"][1]; rows=[]
for t,(st,r) in S.items():
    if t=="GTP_m0": continue
    A = ref["A"]; row = dict(model=t)
    for n,(a,b) in dict(motor=MOTOR, RPD=REGIONS["RPD"], cap=(621,632), RPD_motor=(171,622)).items():
        v=[]
        for c in r.values():
            ks=[k for k in range(a,b+1) if k in c and k in A]
            if len(ks)>0.6*(b-a+1): v.append(rm(c,A,ks))
        row[n]=np.mean(v) if v else np.nan
    # hexamer RMSD over motor (best cyclic registration, both hands of ring listing)
    if len(r)==6:
        rr, tr = geo["GTP_m0"]["ring"], geo[t]["ring"]; best=9e9
        for lst in (tr, tr[::-1]):
            for s in range(6):
                mp = list(zip(rr, lst[s:]+lst[:s])); ks=[k for k in CORE if all(k in r[y] for _,y in mp)]
                P=np.vstack([pos(r[y],ks) for _,y in mp]); Q=np.vstack([pos(ref[x],ks) for x,_ in mp]); R,tt=fit(P,Q); best=min(best,np.sqrt((((P@R.T+tt)-Q)**2).sum(1).mean()))
        row["hexamer_core"]=best
    # cap displacement after motor-core fit
    v=[]
    for c in r.values():
        ks=[k for k in CORE if k in c]; cp=[k for k in range(621,631) if k in c]
        R,tt=fit(pos(c,ks),pos(A,ks)); v.append(np.sqrt(((pos(c,cp)@R.T+tt-pos(A,cp))**2).sum(1).mean()))
    row["cap_after_motor_fit"]=np.mean(v); rows.append(row)
D=pd.DataFrame(rows).round(2); D.to_csv(OUT/"rmsd_vs_GTP_m0.csv",index=False); print(D.to_string(index=False))
# 8E2L DNA & ligands
st=S["8E2L"][0]
for c in st[0]:
    dna=[r for r in c if r.name in("DA","DC","DG","DT")]
    if dna:
        print("8E2L DNA chain",c.name,"n=",len(dna),"".join(r.name[1] for r in dna))
        X=np.array([list(r["P"][0].pos) for r in dna if "P" in r]); cl={}
        for n,ch in S["8E2L"][1].items():
            for k,r in ch.items():
                m=min(np.min(np.linalg.norm(np.array([list(a.pos) for a in r])-x,axis=1)) for x in X)
                if m<4: cl.setdefault(k,[]).append(n)
        print(" protein residues within 4 A of a DNA phosphate (human numbering):",{k:"".join(v) for k,v in sorted(cl.items())})
print("8E2L non-polymer:",pd.Series([r.name for c in st[0] for r in c if r.name not in("DA","DC","DG","DT") and "CA" not in r]).value_counts().to_dict())
for t in("7T8B","7T8C"): print(t,"non-polymer:",pd.Series([r.name for c in S[t][0][0] for r in c if "CA" not in r],dtype=object).value_counts().to_dict())
# extents
for t in("GTP_m0","GTP_m1","CTP_m0","UTP_fork_m0"):
    X=np.array([list(a.pos) for c in S[t][1].values() for r in c.values() for a in r]); c0=X-X.mean(0); 
    from scipy.spatial import ConvexHull
    H=X[ConvexHull(X).vertices]; dm=max(np.linalg.norm(a-b) for a,b in itertools.combinations(H,2)); cs=np.array([list(a.pos) for c in S[t][1].values() for k,r in c.items() if 60<=k<=632 for a in r]); Hc=cs[ConvexHull(cs).vertices]
    print(t,"max diameter %.0f A; residues 60-632 only %.0f A; hull volume %.0f nm3"%(dm,max(np.linalg.norm(a-b) for a,b in itertools.combinations(Hc,2)),ConvexHull(X).volume/1000))
    if t=="GTP_m0":
        for ch,r in list(S[t][1].items())[:1]: print("  zinc-site Cys/His ZBD:",[f"{one(r[k])}{k}" for k in range(32,171) if one(r[k]) in "CH"])
