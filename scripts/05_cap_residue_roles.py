#!/usr/bin/env python3
"""What each cap/pocket residue touches in the static structures: nucleotide, own subunit (non-local), adjacent subunit, and burial.
Side-chain heavy atoms (proline: ring incl. N, CA). Non-local = more than 3 residues away in sequence. Writes analysis/validation/cap_roles*.csv."""
import sys; from pathlib import Path
import numpy as np, pandas as pd, gemmi
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); from config.project import *
RES = [445, 620, 621, 623, 626, 628, 631, 632]; CUT = 4.5
RAD = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "P": 1.8, "MG": 1.2}
g = np.arange(200)+.5; ph, th = np.arccos(1-2*g/200), np.pi*(1+5**.5)*g; SPH = np.c_[np.cos(th)*np.sin(ph), np.sin(th)*np.sin(ph), np.cos(ph)]
S = [(f"{k}_m{i}", ROOT/f"inputs/af3/{d}/fold_{d}_model_{i}.cif", 31) for k, d in (("GTP", "wt_6gtp_6mg"), ("CTP", "wt_6ctp_6mg"), ("UTP_fork", "wt_6utp_6mg_fork")) for i in range(5)]
S += [("8E2L", ROOT/"inputs/pdb/8e2l.cif", 120)] + [(n, next(ROOT.glob(f"inputs/pdb/{n.lower()}.cif*")), 0) for n in ("7T8B", "7T8C")]
def sasa(idx, X, R, tree):
    """Shrake-Rupley area of atoms idx given all atoms X."""
    A = 0
    for i in idx:
        r = R[i]+1.4; p = X[i]+SPH*r; nb = [j for j in tree.query_ball_point(X[i], r+3.3) if j != i]
        ok = np.ones(200, bool) if not nb else (((p[:, None]-X[nb][None])**2).sum(-1) > (R[nb]+1.4)**2).all(1); A += ok.mean()*4*np.pi*r*r
    return A
rows, cons = [], []
for tag, path, off in S:
    st = gemmi.read_structure(str(path)); st.remove_hydrogens(); st.remove_waters(); m = st[0]; at = []
    for c in m:
        prot = sum("CA" in r for r in c) > 100
        if tag.startswith("UTP_fork") and any(r.name in ("DA", "DC", "DG", "DT") for r in c): continue          # AF3 fork placement is unusable
        for r in c:
            isp = prot and "CA" in r and r.name not in ("CA",) and r.het_flag != "H"
            for a in r: at.append((c.name, r.seqid.num+off if isp else -1, r.name, a.name, a.element.name.upper(), isp, *a.pos.tolist()))
    D = pd.DataFrame(at, columns="ch res rn an el prot x y z".split()); X = D[["x", "y", "z"]].values; R = D.el.map(RAD).fillna(1.7).values; tree = cKDTree(X); nuc = D.rn.isin(["GTP", "ATP", "CTP", "UTP"]).values
    for ch in D[D.prot].ch.unique():
        for q in RES:
            all_ = np.where((D.ch == ch) & (D.res == q))[0]
            if not len(all_): continue
            sc = [i for i in all_ if D.an[i] not in ("N", "CA", "C", "O") or (D.rn[i] == "PRO" and D.an[i] in ("N", "CA"))]
            if not sc: continue
            d = np.sqrt(((X[:, None]-X[sc][None])**2).sum(-1)).min(1); own = (D.prot & (D.ch == ch) & ((D.res-q).abs() > 3)).values; adj = (D.prot & (D.ch != ch)).values
            f = lambda k: d[k].min() if k.any() else np.nan
            tri = np.where((D.ch == ch) & D.prot & ((D.res-q).abs() <= 1))[0]; Xt = X[tri]; pos = {i: k for k, i in enumerate(tri)}
            free = sasa([pos[i] for i in sc], Xt, R[tri], cKDTree(Xt)); rows.append(dict(model=tag, chain=ch, res=q, name=D.rn[sc[0]], nucleotide=f(nuc), own=f(own), adjacent=f(adj), buried=1-sasa(sc, X, R, tree)/free))
            for lab, k in (("own", own), ("adjacent", adj)):
                z = D[k & (d <= CUT)].assign(d=d[k & (d <= CUT)]).groupby(["rn", "res"]).d.min()
                cons += [dict(model=tag, chain=ch, res=q, where=lab, partner=f"{a}{b}", dist=v) for (a, b), v in z.items()]
O = ROOT/"analysis/validation"; r, k = pd.DataFrame(rows), pd.DataFrame(cons); r.round(3).to_csv(O/"cap_roles.csv", index=False); k.round(2).to_csv(O/"cap_roles_contacts.csv", index=False)
if __name__ == "__main__":
    pd.set_option("display.width", 200); print(r[r.model.isin(["GTP_m3", "GTP_m0", "8E2L", "7T8B", "7T8C"])].groupby(["res", "model"])[["nucleotide", "own", "adjacent", "buried"]].median().round(2).to_string())
    n = r.groupby("model").chain.nunique()
    for q in RES:
        for t in ("GTP_m3", "8E2L", "7T8B"):
            z = k[(k.model == t) & (k.res == q)].groupby(["where", "partner"]).agg(n=("chain", "nunique"), d=("dist", "median")).sort_values(["n", "d"], ascending=[False, True]).head(6); print(q, t, f"/{n[t]}:", "; ".join(f"{w[:3]} {x} {int(v.n)} {v.d:.1f}" for (w, x), v in z.iterrows()))
