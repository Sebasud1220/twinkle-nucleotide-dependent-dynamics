#!/usr/bin/env python3
"""Phase 3 analysis. 30_analyze.py replica COND REP | pool. The replica is the statistical unit; sites are nested in replicas."""
from metrics import *; import glob, json, pandas as pd
import os; STAGE = "production"; SIM = Path(os.environ.get("TWINKLE_SIM", ROOT/"simulations")); OUT = Path(os.environ.get("TWINKLE_OUT", ROOT/"analysis/md")); OUT.mkdir(parents=True, exist_ok=True); DISCARD_NS, STRIDE = 20, 1
def tau(v):
    """integrated autocorrelation time in frames (initial positive sequence)"""
    v = v-np.nanmean(v); n = len(v)
    if n < 10 or np.nanstd(v) == 0: return 1.
    f = np.fft.rfft(np.nan_to_num(v), 2*n); c = np.fft.irfft(f*np.conj(f))[:n]/np.arange(n, 0, -1); c /= c[0]; s = 1.
    for k in range(1, n//2):
        if c[k] <= .05: break
        s += 2*c[k]
    return s
def replica(cond, rep):
    D = SIM/cond/f"rep{rep}"; f = sorted(x for x in glob.glob(str(D/f"{STAGE}_*.xtc")) if "full" not in x)
    if not f: sys.exit(f"no {STAGE} trajectory for {cond} rep{rep}")
    top, x0 = load(SIM/cond/"system.cif"); _, x = load(SIM/cond/"system.cif", f, STRIDE); dt = CFG["output"]["traj_ps"]/1000*STRIDE; x = x[int(DISCARD_NS/dt):]; S = Sites(top, x0[0]); m = site_metrics(x, S)
    ca = [S.at[(c, n, "CA")] for c in S.ch for n in range(NUM0, NUM1+1)]; core = [k for k, (c, n) in enumerate((c, n) for c in S.ch for n in range(NUM0, NUM1+1)) if n in CORE_SET]; T = md.Trajectory(x, top).atom_slice(ca); R = md.Trajectory(x0, top).atom_slice(ca); T.superpose(R, atom_indices=core); X = T.xyz*10; mean = X[:, :].mean(0); rmsd = np.sqrt(((X[:, core]-R.xyz[0, core]*10)**2).sum(-1).mean(1))
    # RMSF per chain after fitting each chain's own core, so ring breathing is not counted as local flexibility
    nr = NUM1-NUM0+1; rf = []; fit = [n-NUM0 for n in CORE]
    for i in range(len(S.ch)): t = T.atom_slice(range(i*nr, (i+1)*nr)); t.superpose(t, atom_indices=fit); y = t.xyz*10; rf.append(np.sqrt(((y-y.mean(0))**2).sum(-1).mean(0)))
    Y = X[:, core].reshape(len(X), -1); Z = X[:, core]-mean[core]; cv = np.einsum("tia,tja->ij", Z, Z)/len(Z); dccm = cv/np.sqrt(np.outer(np.diag(cv), np.diag(cv))); rows = []
    for k, v in m.items():
        for i, c in enumerate(S.ch):
            w = v[:, i]; g = tau(w) if "phi" not in k and "psi" not in k and "omega" not in k else tau(np.cos(np.radians(w))); rows.append(dict(condition=cond, replica=rep, site=c, metric=k, mean=np.nanmean(w) if not np.isnan(w).all() else np.nan, sd=np.nanstd(w) if not np.isnan(w).all() else np.nan, tau_ns=g*dt, n_eff=len(w)/g))
    pd.DataFrame(rows).to_csv(OUT/f"{cond}_{rep}_metrics.csv", index=False); np.savez_compressed(OUT/f"{cond}_{rep}.npz", rmsd=rmsd, rmsf=np.array(rf), dccm=dccm.astype("f4"), core_xyz=Y[::max(1, len(Y)//1000)].astype("f4"), occupancy=contact_occupancy(x[::max(1, len(x)//1000)], S), dt=dt, **{f"m_{k}": v.astype("f4") for k, v in m.items()}); print(cond, rep, len(x), "frames")
def pool():
    d = pd.concat(pd.read_csv(f) for f in sorted(OUT.glob("*_metrics.csv"))); r = d.groupby(["condition", "metric", "replica"])["mean"].mean().reset_index(); s = r.groupby(["condition", "metric"])["mean"].agg(["mean", "std", "count"]).reset_index(); s["se"] = s["std"]/np.sqrt(s["count"]); s.to_csv(OUT/"summary.csv", index=False)
    st = d.groupby(["condition", "metric", "site"])["mean"].agg(["mean", "std"]).reset_index(); st.to_csv(OUT/"site_dependence.csv", index=False)
    F = sorted(p for p in OUT.glob("*_[0-9].npz")); A = [np.load(p)["core_xyz"] for p in F]; n = min(len(a) for a in A); A = [a[np.linspace(0, len(a)-1, n).astype(int)] for a in A]; M = np.concatenate(A); mu = M.mean(0); U, sv, Vt = np.linalg.svd(M-mu, full_matrices=False); pr = (M-mu)@Vt[:10].T/np.sqrt(M.shape[1]/3); lab = [p.stem for p in F for _ in range(n)]
    # sampling test: do replicas of one condition overlap in the shared basis, and is the first half like the second (cosine content)?
    cos = {p.stem: [float(2/n*(np.cos(np.pi*(k+1)*(np.arange(n)+.5)/n)*(q := pr[i*n:(i+1)*n, k]-pr[i*n:(i+1)*n, k].mean())).sum()**2/max((q**2).sum(), 1e-12)) for k in range(2)] for i, p in enumerate(F)}
    pd.DataFrame(pr, columns=[f"PC{i+1}" for i in range(10)]).assign(run=lab).to_csv(OUT/"pca.csv", index=False); json.dump(dict(explained=(sv[:10]**2/(sv**2).sum()).tolist(), cosine_content=cos, landscapes_supported=bool(max(max(v) for v in cos.values()) < .5)), open(OUT/"pca.json", "w"), indent=1); print(s[s.metric.isin(["F621_base_stacked", "P631_anchor", "K623_D613t"])])
if __name__ == "__main__": replica(sys.argv[2], sys.argv[3]) if sys.argv[1] == "replica" else pool()
