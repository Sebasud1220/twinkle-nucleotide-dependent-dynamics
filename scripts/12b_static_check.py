#!/usr/bin/env python3
"""One energy/force evaluation of a full solvated system with the production force field: 12b_static_check.py COND. No dynamics.
Reports energy, net charge and the largest forces, which show clashes that minimisation must remove. Writes simulations/COND/static_check.json."""
from common import *; import json, time
c = sys.argv[1]; D = ROOT/"simulations"/c; t0 = time.time(); top, pos = load_cif(D/"system.cif"); s = create_system(top); A = list(top.atoms())
q = sum(f.getParticleParameters(i)[0]._value for f in s.getForces() if isinstance(f, mm.NonbondedForce) for i in range(f.getNumParticles()))
ctx = mm.Context(s, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("CPU")); ctx.setPositions(pos); t1 = time.time(); st = ctx.getState(getEnergy=True, getForces=True); F = np.linalg.norm(st.getForces(asNumpy=True)._value, axis=1); w = np.argsort(-F)[:8]
r = dict(condition=c, atoms=len(A), net_charge=round(q, 4), energy_kJ_mol=round(st.getPotentialEnergy()._value), finite=bool(np.isfinite(F).all()), max_force=float(F.max()), atoms_above_1e5=int((F > 1e5).sum()), worst=[[A[i].residue.chain.id, A[i].residue.name, A[i].residue.id, A[i].name, float(F[i])] for i in w], constraints=s.getNumConstraints(), seconds_evaluate=round(time.time()-t1, 1), seconds_total=round(time.time()-t0)); json.dump(r, open(D/"static_check.json", "w"), indent=1); print(r)
