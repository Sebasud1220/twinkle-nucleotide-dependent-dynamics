#!/usr/bin/env python3
"""Minimise, equilibrate, pilot and produce. Restartable at every step.

  12_run.py COND REP minimize|equilibrate|pilot|production [--platform CUDA] [--hours 23] [--root DIR] [--scale 1]
Seeds differ by replica (velocities and thermostat); replica n uses the same seed in every condition.
`production` refuses to start without config/PRODUCTION_APPROVED (created by the user) and a passed pilot QC."""
from common import *; import argparse, json, time, os, zlib
ap = argparse.ArgumentParser(); ap.add_argument("cond"); ap.add_argument("rep", type=int); ap.add_argument("mode", choices=["minimize", "equilibrate", "pilot", "production"])
ap.add_argument("--platform", default="CUDA"); ap.add_argument("--hours", type=float, default=23.); ap.add_argument("--root", default=str(ROOT/"simulations")); ap.add_argument("--scale", type=float, default=1., help="shorten all stages (tests only)"); ap.add_argument("--max-iter", type=int, default=5000)
a = ap.parse_args(); SYS = Path(a.root)/a.cond; D = SYS/f"rep{a.rep}"; D.mkdir(parents=True, exist_ok=True); T0 = time.time(); T = CFG["temperature_K"]*u.kelvin; KJ = u.kilojoule_per_mole
if a.mode == "production":
    if not (ROOT/"config/PRODUCTION_APPROVED").exists(): sys.exit("Production is not approved: config/PRODUCTION_APPROVED does not exist. Only the project owner creates it.")
    q = D/"qc_pilot.json"
    if not (q.exists() and json.load(open(q))["pass"]): sys.exit(f"Pilot QC has not passed for {a.cond} rep{a.rep} ({q}).")
def save(sim, tag):
    tmp = D/f".{tag}.xml"; sim.saveState(str(tmp)); os.replace(tmp, D/f"{tag}.xml"); tmp = D/f".{tag}.chk"; sim.saveCheckpoint(str(tmp)); os.replace(tmp, D/f"{tag}.chk")
def simulation(dt, restrain=False, npt=True, T_=None):
    top, pos = load_cif(SYS/"system.cif"); s = create_system(top)
    if restrain:
        f = mm.CustomExternalForce("0.5*k*periodicdistance(x,y,z,x0,y0,z0)^2"); f.setName("Restraint"); [f.addPerParticleParameter(p) for p in ("k", "x0", "y0", "z0")];
        ref = np.load(SYS/"minimized.npy") if (SYS/"minimized.npy").exists() else pos.value_in_unit(u.nanometer)
        for g, idx in enumerate(atom_groups(top)):
            for i in idx: f.addParticle(i, [1.0*(g+1), *ref[i]])
        s.addForce(f); s._f = f; s._ref = ref
    if npt: s.addForce(mm.MonteCarloBarostat(CFG["pressure_bar"]*u.bar, T, 25)); s.getForce(s.getNumForces()-1).setRandomNumberSeed(CFG["base_seed"]+a.rep)
    it = mm.LangevinMiddleIntegrator(T_ or T, CFG["friction_per_ps"]/u.picosecond, dt*u.femtosecond); it.setRandomNumberSeed(CFG["base_seed"]+100*a.rep+zlib.crc32(a.mode.encode()) % 97); it.setConstraintTolerance(1e-6)
    pl = mm.Platform.getPlatformByName(a.platform); sim = app.Simulation(top, s, it, pl, {"Precision": "mixed"} if a.platform in ("CUDA", "OpenCL", "HIP") else {}); return sim, pos
def set_k(sim, ks):
    f = sim.system._f; n = 0
    for k, idx in zip(ks, atom_groups(sim.topology)):
        for i in idx: f.setParticleParameters(n, i, [k, *sim.system._ref[i]]); n += 1
    f.updateParametersInContext(sim.context)
def state_reporter(name, ps, dt, append): return app.StateDataReporter(open(D/name, "a" if append else "w"), max(1, int(ps*1000/dt)), step=True, time=True, potentialEnergy=True, kineticEnergy=True, temperature=True, volume=True, density=True, speed=True, separator=",")
def run_md(tag, ns, start):
    """Continue `tag` up to ns; trajectory: solute every traj_ps, full system every 10th frame."""
    dt = CFG["timestep_fs"]["production"]; o = CFG["output"]; sim, _ = simulation(dt); total = int(ns*1e6/dt*a.scale); chk = D/f"{tag}.chk"; xml = D/f"{tag}.xml"
    if xml.exists():
        try: sim.loadCheckpoint(str(chk))
        except Exception: sim.loadState(str(xml))
        meta = json.load(open(D/f"{tag}.json")); sim.currentStep = meta["step"]
    else: sim.loadState(str(D/f"{start}.xml")); sim.currentStep = 0; sim.context.setTime(0); meta = dict(step=0, segments=[])
    sol = [i.index for i in sim.topology.atoms() if i.residue.chain.id not in "SI"]; seg = max(1, int(o["segment_ns"]*1e6/dt*a.scale)); fr = max(1, int(o["traj_ps"]*1000/dt*a.scale))
    while sim.currentStep < total:
        n = min(seg, total-sim.currentStep); k = sim.currentStep//seg; sim.reporters.clear(); t = time.time()      # a segment is rewritten if it was interrupted, so frames are never duplicated
        sim.reporters += [app.XTCReporter(str(D/f"{tag}_{k:04d}.xtc"), fr, atomSubset=sol, enforcePeriodicBox=False), app.XTCReporter(str(D/f"{tag}_{k:04d}_full.xtc"), fr*10, enforcePeriodicBox=True), state_reporter(f"{tag}_{k:04d}.csv", o["energy_ps"]*a.scale, dt, False)]
        sim.step(n); sim.reporters.clear(); save(sim, tag); meta["step"] = sim.currentStep; meta["segments"].append(dict(k=k, steps=n, ns_per_day=round(n*dt*1e-6/((time.time()-t)/86400), 2))); json.dump(meta, open(D/f"{tag}.json", "w"), indent=1); print(tag, meta["segments"][-1], flush=True)
        if (time.time()-T0)/3600+(time.time()-t)/3600*1.1 > a.hours and sim.currentStep < total: print("walltime reached; resubmit to continue"); sys.exit(85)
    (D/f"{tag}.done").touch()
if a.mode == "minimize":
    if (SYS/"minimized.npy").exists(): sys.exit(0)
    sim, pos = simulation(2, restrain=True, npt=False); sim.context.setPositions(pos); set_k(sim, [1000, 400, 1000]); e0 = sim.context.getState(getEnergy=True).getPotentialEnergy()/KJ; sim.minimizeEnergy(tolerance=10*KJ/u.nanometer, maxIterations=a.max_iter)
    st = sim.context.getState(getEnergy=True, getPositions=True, getForces=True); e1 = st.getPotentialEnergy()/KJ; F = np.linalg.norm(st.getForces(asNumpy=True)._value, axis=1); r = dict(E0=e0, E1=e1, max_force=float(F.max()), finite=bool(np.isfinite(e1) and np.isfinite(F).all()), seconds=round(time.time()-T0)); json.dump(r, open(SYS/"minimize.json", "w"), indent=1); print(r); np.save(SYS/"minimized.npy", st.getPositions(asNumpy=True).value_in_unit(u.nanometer).astype("f4"))
elif a.mode == "equilibrate":
    dt = CFG["timestep_fs"]["equilibration"]; prev = None
    for st in CFG["equilibration"]:
        n = st["name"]
        if (D/f"{n}.xml").exists(): prev = n; continue
        sim, pos = simulation(dt, restrain=True, npt=st["ensemble"] == "NPT", T_=st.get("T_start", None))
        if prev: sim.loadState(str(D/f"{prev}.xml"))
        else: sim.context.setPositions(np.load(SYS/"minimized.npy")*u.nanometer); sim.context.setVelocitiesToTemperature(st["T_start"]*u.kelvin, CFG["base_seed"]+a.rep)
        set_k(sim, st["k"]); steps = max(10, int(st["ns"]*1e6/dt*a.scale)); sim.currentStep = 0; sim.reporters.append(state_reporter(f"{n}.csv", 5*a.scale, dt, False))
        if "T_start" in st:
            for i in range(50): sim.integrator.setTemperature((st["T_start"]+(CFG["temperature_K"]-st["T_start"])*min(1, (i+1)/40))*u.kelvin); sim.step(max(1, steps//50))
        else: sim.step(steps)
        save(sim, n); prev = n; print(n, "done", round(time.time()-T0), "s", flush=True)
elif a.mode == "pilot": run_md("pilot", CFG["pilot_ns"], CFG["equilibration"][-1]["name"])
else: run_md("production", CFG["production_ns"], "pilot")
