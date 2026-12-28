#!/usr/bin/env python3
"""Phase 1c: cap conformers, P631/P632 backbone, 8E2L offset integrity, DNA-contact loops."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd, gemmi, importlib.util
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); from config.project import *
sp=importlib.util.spec_from_file_location("cmp",ROOT/"scripts/02_compare_structures.py")
import io,contextlib
m=importlib.util.module_from_spec(sp)
with contextlib.redirect_stdout(io.StringIO()): sp.loader.exec_module(m)
S,one,fit,pos=m.S,m.one,m.fit,m.pos
def dih(a,b,c,d): return np.degrees(gemmi.calculate_dihedral(a[0].pos,b[0].pos,c[0].pos,d[0].pos))
rows=[]
for t,(st,r) in S.items():
    for n,c in r.items():
        row=dict(model=t,ch=n)
        for k in (630,631,632):
            try:
                row[f"phi{k}"]=dih(c[k-1]["C"],c[k]["N"],c[k]["CA"],c[k]["C"]); row[f"om{k}"]=dih(c[k-1]["CA"],c[k-1]["C"],c[k]["N"],c[k]["CA"])
                row[f"psi{k}"]=dih(c[k]["N"],c[k]["CA"],c[k]["C"],c[k+1]["N"])
            except Exception: pass
        for a,b in((621,628),(629,632)):
            for q in("GTP_m0","GTP_m1","8E2L","7T8B"):
                Q=S[q][1]["A"]; ks=[k for k in CORE if k in c and k in Q]; cp=[k for k in range(a,b+1) if k in c and k in Q]
                R,tt=fit(pos(c,ks),pos(Q,ks)); row[f"{a}-{b}:{q}"]=np.sqrt(((pos(c,cp)@R.T+tt-pos(Q,cp))**2).sum(1).mean()) if cp else np.nan
        rows.append(row)
D=pd.DataFrame(rows); D.round(2).to_csv(ROOT/"analysis/validation/cap_conformers.csv",index=False)
pd.set_option("display.width",260,"display.max_columns",40)
circ=lambda x: np.degrees(np.angle(np.nanmean(np.exp(1j*np.radians(x)))))
A=D.drop(columns="ch").groupby("model",sort=False).agg({c:(circ if c[:2] in("ph","ps","om") else "mean") for c in D.columns if c not in("model","ch")})
print(A.round(1).to_string())
# offset integrity
h=S["GTP_m0"][1]["A"]; e=max(S["8E2L"][1].values(),key=len)
for n,(a,b) in REGIONS.items():
    ks=[k for k in range(a,b+1) if k in e]; 
    if ks: print("8E2L",n,f"observed {len(ks)}/{b-a+1}, identity {100*np.mean([one(e[k])==one(h[k]) for k in ks]):.0f}%")
ks=[k for k in range(171,361) if k in e]; w=[(k,np.mean([one(e[j])==one(h[j]) for j in ks if abs(j-k)<=7])) for k in ks]; print("RPD windows with identity<20%:",[k for k,v in w if v<.2][:40])
# DNA loops within 5 A any atom
st=S["8E2L"][0]; dna=np.array([list(a.pos) for c in st[0] for r in c if r.name=="DT" for a in r]); cl={}
for n,ch in S["8E2L"][1].items():
    for k,r in ch.items():
        if np.min(np.linalg.norm(dna[:,None]-np.array([list(a.pos) for a in r])[None],axis=-1))<5: cl.setdefault(k,[]).append(n)
print("DNA contacts <5A:",{f"{one(e[k]) if k in e else '?'}{k}":"".join(v) for k,v in sorted(cl.items())})
