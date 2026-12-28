#!/usr/bin/env python3
"""Time the real system: 14_benchmark.py COND [--platform CUDA] [--steps 5000]"""
from common import *; import argparse, json, time
ap = argparse.ArgumentParser(); ap.add_argument("cond"); ap.add_argument("--platform", default="CUDA"); ap.add_argument("--steps", type=int, default=5000); a = ap.parse_args(); D = ROOT/"simulations"/a.cond; dt = CFG["timestep_fs"]["production"]
top, pos = load_cif(D/"system.cif"); s = create_system(top); s.addForce(mm.MonteCarloBarostat(1*u.bar, 310.15*u.kelvin, 25)); x = np.load(D/"minimized.npy")*u.nanometer if (D/"minimized.npy").exists() else pos
sim = app.Simulation(top, s, mm.LangevinMiddleIntegrator(310.15*u.kelvin, 1/u.picosecond, .002*u.picoseconds), mm.Platform.getPlatformByName(a.platform)); sim.context.setPositions(x)
if not (D/"minimized.npy").exists(): sim.minimizeEnergy(maxIterations=500)
sim.context.setVelocitiesToTemperature(100*u.kelvin); sim.step(max(2, a.steps//10)); sim.context.getState(getEnergy=True); t = time.time(); sim.step(a.steps); sim.context.getState(getEnergy=True); ms = (time.time()-t)/a.steps*1000; nsd = 86400/(ms/1000)*dt*1e-6
r = dict(platform=a.platform, atoms=top.getNumAtoms(), ms_per_step=round(ms, 2), ns_per_day_at_production_step=round(nsd, 3), gpu_days_production=round(1500/nsd, 1), gpu_days_pilots=round(15*(5+3.25*2)/nsd, 1)); json.dump(r, open(D/"benchmark.json", "w"), indent=1); print(r)
