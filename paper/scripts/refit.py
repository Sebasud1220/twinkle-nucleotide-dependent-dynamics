#!/usr/bin/env python3
"""Refit every titration on individual replicates and compare models by AICc. Writes paper/data/refits.csv and refit_comparison.csv."""
from style import *; from scipy.optimize import least_squares
M = {"constant": (lambda x, b: np.full_like(x, b), lambda y: [[y.mean()]], [(0, 120)]),
     "hyperbola": (lambda x, t, k: t*x/(k+x), lambda y: [[y.max(), k] for k in (.05, .5, 1, 3)], [(0, 300), (1e-4, 100)]),
     "baseline+hyperbola": (lambda x, b, t, k: b+(t-b)*x/(k+x), lambda y: [[max(y.min(), 0), y.max(), k] for k in (.05, .5, 1, 3)], [(-10, 120), (0, 300), (1e-4, 100)]),
     "hill": (lambda x, t, k, h: t*x**h/(k**h+x**h), lambda y: [[y.max(), k, h] for k in (.3, 1, 2) for h in (1, 2.5)], [(0, 300), (1e-4, 100), (.2, 12)]),
     "baseline+hill": (lambda x, b, t, k, h: b+(t-b)*x**h/(k**h+x**h), lambda y: [[max(y.min(), 0), y.max(), k, h] for k in (.3, 1, 2) for h in (1, 2.5, 4)], [(-10, 120), (0, 300), (1e-4, 100), (.2, 12)])}
NAMES = {"constant": ["base"], "hyperbola": ["top", "K"], "baseline+hyperbola": ["base", "top", "K"], "hill": ["top", "K", "h"], "baseline+hill": ["base", "top", "K", "h"]}
def fit(m, x, y):
    f, st, bd = M[m]; lo, hi = np.array(bd, float).T; best = min((least_squares(lambda p: f(x, *p)-y, np.clip(s, lo+1e-6, hi-1e-6), bounds=(lo, hi), x_scale=np.maximum(np.abs(s), .1)) for s in st(y)), key=lambda r: r.cost); rss = 2*best.cost; n, k = len(y), len(best.x)+1; J = best.jac
    try: se = np.sqrt(np.diag(np.linalg.inv(J.T@J))*rss/(n-len(best.x)))
    except np.linalg.LinAlgError: se = np.full(len(best.x), np.nan)
    return dict(p=best.x, se=se, rss=rss, aicc=n*np.log(rss/n)+2*k+2*k*(k+1)/(n-k-1), r2=1-rss/((y-y.mean())**2).sum(), n=n)
def boot(m, x, y, B=600, seed=1):
    """resample replicates within each dose; percentile interval"""
    rng = np.random.default_rng(seed); g = [np.where(x == d)[0] for d in np.unique(x)]; f, _, bd = M[m]; lo, hi = np.array(bd, float).T; p0 = fit(m, x, y)["p"]; out = []
    for _ in range(B): i = np.concatenate([rng.choice(j, len(j)) for j in g]); out.append(least_squares(lambda p: f(x[i], *p)-y[i], np.clip(p0, lo+1e-6, hi-1e-6), bounds=(lo, hi), x_scale=np.maximum(np.abs(p0), .1)).x)
    return np.percentile(out, [2.5, 97.5], axis=0)
def data():
    n = pd.read_csv(DATA/"Nucleotides.csv"); n["mM"] = n.uM.replace(62, 62.5)/1000; v = pd.read_csv(DATA/"variants.csv").dropna(subset=["fraction_unwound"]); q = pd.read_csv(DATA/"Primase_wells.csv"); d = {}
    for k, z in v[v.construct != "WT"].groupby("construct"): d[k, "endpoint"] = (z.utp_um.values/1000, z.fraction_unwound.values*100)
    d["ΔPrimase", "endpoint"] = (q.dose.values, q.endpoint.values)
    for k, z in n.groupby("name"): d[k, "endpoint"] = (z.mM.values, z.endpoint.values); d[k, "rate"] = (z.mM.values, z.rate.values)
    return d
if __name__ == "__main__":
    rows, best = [], []
    for (k, r), (x, y) in data().items():
        F = {m: fit(m, x, y) for m in M}; a = min(f["aicc"] for f in F.values())
        for m, f in F.items(): rows.append(dict(name=k, response=r, model=m, n=f["n"], dAICc=f["aicc"]-a, R2=f["r2"], **{q: v for q, v in zip(NAMES[m], f["p"])}, **{q+"_se": v for q, v in zip(NAMES[m], f["se"])}))
        m = "baseline+hill"
        if r == "endpoint": ci = boot(m, x, y); best.append(dict(name=k, response=r, **{q: v for q, v in zip(NAMES[m], F[m]["p"])}, **{q+"_lo": v for q, v in zip(NAMES[m], ci[0])}, **{q+"_hi": v for q, v in zip(NAMES[m], ci[1])}, dAICc_vs_hyperbola=F["hyperbola"]["aicc"]-F[m]["aicc"], dAICc_vs_constant=F["constant"]["aicc"]-F[m]["aicc"]))
    R = pd.DataFrame(rows); R.round(4).to_csv(ROOT/"paper/data/refit_comparison.csv", index=False); pd.DataFrame(best).round(4).to_csv(ROOT/"paper/data/refits.csv", index=False)
    pd.set_option("display.width", 250); c = R[(R.response == "endpoint") & R.name.isin(["UTP"]+CON)]; print(c[["name", "model", "n", "dAICc", "R2", "base", "top", "top_se", "K", "K_se", "h", "h_se"]].round(2).to_string(index=False)); print(pd.DataFrame(best).round(2).to_string(index=False)); z = R[(R.response == "rate")].pivot(index="name", columns="model", values="dAICc").round(1); print(z)
