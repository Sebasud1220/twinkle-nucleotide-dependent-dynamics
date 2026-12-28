#!/usr/bin/env python3
"""What P631/P632 contact in every static structure. Heavy atoms <= 4.5 A, same-chain neighbours within +/-3 residues excluded.
Writes analysis/validation/proline_{sites,contacts}.csv. Static coordinates only: no populations or dynamics are implied."""
import sys; from pathlib import Path
import numpy as np, pandas as pd, gemmi
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); from config.project import *
CUT = 4.5; dih = lambda *a: np.degrees(gemmi.calculate_dihedral(*[x[0].pos for x in a]))
S = [(f"{k}_m{i}", ROOT/f"inputs/af3/{d}/fold_{d}_model_{i}.cif", 31) for k, d in (("GTP", "wt_6gtp_6mg"), ("CTP", "wt_6ctp_6mg"), ("UTP_fork", "wt_6utp_6mg_fork")) for i in range(5)]
S += [("8E2L", ROOT/"inputs/pdb/8e2l.cif", 120)] + [(n, next(ROOT.glob(f"inputs/pdb/{n.lower()}.cif*")), 0) for n in ("7T8B", "7T8C")]
sites, cons = [], []
for tag, path, off in S:
    st = gemmi.read_structure(str(path)); st.remove_hydrogens(); m = st[0]
    at = []                                             # (xyz, chain, human resnum, resname, atom)
    for c in m:
        prot = sum("CA" in r for r in c) > 100
        for r in c:
            if r.name == "HOH": continue
            for a in r: at.append((a.pos.tolist(), c.name, r.seqid.num+(off if prot and r.het_flag != "H" else 0), r.name, a.name, prot and "CA" in r and r.name != "CA", a.b_iso))
    X = np.array([a[0] for a in at])
    for c in m:
        if sum("CA" in r for r in c) < 100: continue
        R = {r.seqid.num+off: r for r in c if "CA" in r}
        if off == 0 and tag.startswith("7T8"): pass
        for p in (631, 632):
            if p not in R or p-1 not in R: continue
            r, q, n = R[p], R[p-1], R.get(p+1); Y = np.array([a.pos.tolist() for a in r]); d = np.sqrt(((X[:, None]-Y[None])**2).sum(-1)).min(1)
            try: phi, om = dih(q["C"], r["N"], r["CA"], r["C"]), dih(q["CA"], q["C"], r["N"], r["CA"]); psi = dih(r["N"], r["CA"], r["C"], n["N"]) if n else np.nan
            except Exception: phi = om = psi = np.nan
            hit = {}
            for k in np.where(d <= CUT)[0]:
                _, cn, rn, nm, an, isp, _b = at[k]
                if isp and cn == c.name and abs(rn-p) <= 3: continue
                key = (("cis" if cn == c.name else "adjacent") if isp else "ligand", nm, rn if isp else 0); hit[key] = min(hit.get(key, 9), d[k])
            nuc = min([d[k] for k in range(len(at)) if at[k][3] in ("GTP", "ATP", "CTP", "UTP")] or [np.nan])
            sites.append(dict(model=tag, chain=c.name, res=p, name=r.name, phi=phi, psi=psi, omega=om, n_cis=sum(k[0] == "cis" for k in hit), n_adjacent=sum(k[0] == "adjacent" for k in hit), nucleotide_min=nuc, bfac_or_plddt=np.mean([a.b_iso for a in r])))
            cons += [dict(model=tag, chain=c.name, res=p, where=k[0], partner=f"{k[1]}{k[2] or ''}", dist=v) for k, v in hit.items()]
O = ROOT/"analysis/validation"; s, k = pd.DataFrame(sites), pd.DataFrame(cons); s.round(2).to_csv(O/"proline_sites.csv", index=False); k.round(2).to_csv(O/"proline_contacts.csv", index=False)
if __name__ == "__main__":
    pd.set_option("display.width", 220); s["omega_abs"] = s.omega.abs(); g = s.groupby(["model", "res", "name"], sort=False); print(g[["phi", "psi", "omega_abs", "n_cis", "n_adjacent", "nucleotide_min", "bfac_or_plddt"]].median().round(1).to_string())
    n = s.groupby("model").chain.nunique()
    for t in ("GTP_m3", "GTP_m0", "CTP_m3", "UTP_fork_m0", "8E2L", "7T8B"):
        for p in (631, 632):
            q = k[(k.model == t) & (k.res == p)]; a = q.groupby(["where", "partner"]).agg(n=("chain", "nunique"), d=("dist", "median")).sort_values(["n", "d"], ascending=[False, True]).head(7)
            print(t, p, f"n={n[t]}:", "; ".join(f"{w[:3]} {x} {int(r.n)}x {r.d:.1f}" for (w, x), r in a.iterrows()))
