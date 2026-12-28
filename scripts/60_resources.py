#!/usr/bin/env python3
"""reports/resources.csv: GPU time and storage. Published OpenMM 8 PME rates (openmm.org data/benchmarks.json, 4 fs, 0.9 nm cutoff, no NBFIX) are
interpolated to our atom count and divided by PENALTY for the 1.2 nm cutoff and the NBFIX term. A real benchmark (hpc/benchmark.sbatch) replaces all of this."""
import csv, numpy as np
N, PENALTY = 522_200, (1.8, 3.0); A = np.array([408_609, 1_067_095]); PUB = {"A100": (136.859, 46.8561), "L40S": (214.262, 76.5073), "H100": (227.482, 70.4907), "RTX PRO 6000": (333.351, 126.427)}
rows = [dict(gpu="T4 (your October run: 42 ms/step, 670,666 atoms)", ns_day_low=round(86400/.042*4e-6*670_666/N*.85, 1), ns_day_high=round(86400/.042*4e-6*670_666/N*1.1, 1))]
for g, v in PUB.items(): r = float(np.exp(np.interp(np.log(N), np.log(A), np.log(v)))); rows.append(dict(gpu=g, ns_day_low=round(r/PENALTY[1], 0), ns_day_high=round(r/PENALTY[0], 0)))
for r in rows:
    lo, hi = r["ns_day_low"], r["ns_day_high"]; pil = 15*(3.25*2+5); r.update(pilot_gpu_days=f"{pil/hi:.1f}-{pil/lo:.1f}", production_gpu_days=f"{1500/hi:.0f}-{1500/lo:.0f}", days_per_100ns_run=f"{100/hi:.1f}-{100/lo:.1f}")
w = csv.DictWriter(open(__import__("pathlib").Path(__file__).resolve().parents[1]/"reports/resources.csv", "w"), rows[0]); w.writeheader(); w.writerows(rows); [print(r) for r in rows]
sol, full, fr = 62_400, N, 1000; print("GB per 100 ns run: solute", round(sol*fr*4.2/1e9, 2), "full every 10th", round(full*fr/10*4.2/1e9, 2))
