#!/usr/bin/env python3
"""Staged, resumable OpenMM run for one prepared TWINKLE hexamer system.

Uses the system.xml / solvated.cif / positions_nm.npy written by prepare.py.
Hydrogen mass repartitioning (protein and nucleotide H to 3.024 Da, water left
rigid and unchanged) allows a 4 fs LangevinMiddle step after heating.

Stages (every stage writes its own log/DCD/checkpoint and is skipped when its
final_state.xml already exists):
  00_min      restrained minimisation (k = 1000 kJ mol-1 nm-2 on backbone N/CA/C/O and NTP P)
  01_heat     NVT 50 -> 300 K over 100 ps, 2 fs, same restraints
  02_npt_k1000, 03_npt_k100, 04_npt_k10   NPT 100 ps each, 4 fs, restraints released stepwise
  prod_NNN    unrestrained NPT segments (--segment-ns each), 4 fs, until --production-ns is reached
Solute coordinates are saved every 10 ps; Mg first-shell counts with explicit water
are written by run_md.MgReporter at the same interval.
"""
import argparse, json, math, sys, time
from pathlib import Path
import numpy as np
import openmm as mm
from openmm import app, unit as u

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_md import MgReporter  # noqa: E402

NTP = ('ATP', 'GTP', 'TTP', 'UTP', 'CTP')


def energy(ctx):
    s = ctx.getState(energy=True, forces=True)
    e = s.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
    f = np.asarray(s.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole / u.nanometer))
    if not math.isfinite(e) or not np.isfinite(f).all():
        raise FloatingPointError('non-finite energy or forces')
    return dict(potential_kJ_mol=e, max_force_kJ_mol_nm=float(np.linalg.norm(f, axis=1).max()))


def repartition(system, top, hmass=3.024):
    """Move mass from bonded heavy atoms onto H (non-water only)."""
    changed = 0
    for a, b in top.bonds():
        for h, heavy in ((a, b), (b, a)):
            if h.element is not None and h.element.symbol == 'H' and heavy.element.symbol != 'H' and h.residue.name not in ('HOH', 'TIP3', 'WAT'):
                mh = system.getParticleMass(h.index).value_in_unit(u.dalton)
                if abs(mh - hmass) < 1e-6:
                    continue
                delta = hmass - mh
                system.setParticleMass(h.index, hmass * u.dalton)
                system.setParticleMass(heavy.index, system.getParticleMass(heavy.index) - delta * u.dalton)
                changed += 1
    return changed


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--prepared', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--seed', type=int, default=23001)
    p.add_argument('--platform', default='CUDA')
    p.add_argument('--production-ns', type=float, default=2.0)
    p.add_argument('--segment-ns', type=float, default=0.5)
    p.add_argument('--report-ps', type=float, default=10.0)
    p.add_argument('--min-iterations', type=int, default=2000)
    p.add_argument('--stop-at', type=float, default=0, help='unix time after which no new stage starts')
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    meta = json.loads((a.prepared / 'preparation.json').read_text())
    nsolute = meta['solute_atoms']
    system = mm.XmlSerializer.deserialize((a.prepared / 'system.xml').read_text())
    pdb = app.PDBxFile(str(a.prepared / 'solvated.cif'))
    top = pdb.topology
    xyz0 = np.load(a.prepared / 'positions_nm.npy')
    nh = repartition(system, top)

    restraint = mm.CustomExternalForce('0.5*k_pos*periodicdistance(x,y,z,x0,y0,z0)^2')
    restraint.addGlobalParameter('k_pos', 1000.0)
    for n in ('x0', 'y0', 'z0'):
        restraint.addPerParticleParameter(n)
    nres = 0
    for at in top.atoms():
        if at.index < nsolute and ((at.residue.chain.id in 'ABCDEF' and at.name in ('N', 'CA', 'C', 'O')) or (at.residue.name in NTP and at.element.symbol == 'P')):
            restraint.addParticle(at.index, xyz0[at.index].tolist()); nres += 1
    system.addForce(restraint)
    barostat = mm.MonteCarloBarostat(1 * u.bar, 300 * u.kelvin, 0)
    barostat.setRandomNumberSeed(a.seed + 1000)
    system.addForce(barostat)

    integrator = mm.LangevinMiddleIntegrator(300 * u.kelvin, 1 / u.picosecond, 0.002 * u.picosecond)
    integrator.setRandomNumberSeed(a.seed)
    integrator.setConstraintTolerance(1e-6)
    platform = mm.Platform.getPlatformByName(a.platform)
    props = {'Precision': 'mixed'} if a.platform in ('CUDA', 'OpenCL') else {}
    sim = app.Simulation(top, system, integrator, platform, props)

    manifest_path = a.out / 'manifest.json'
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {
        'prepared': str(a.prepared), 'seed': a.seed, 'openmm': mm.__version__, 'particles': system.getNumParticles(),
        'solute_atoms': nsolute, 'hmr_hydrogens': nh, 'hydrogen_mass_Da': 3.024, 'restrained_atoms': nres,
        'platform': a.platform, 'precision': props.get('Precision'), 'stages': []}

    def save_manifest():
        manifest_path.write_text(json.dumps(manifest, indent=2))

    def run_stage(name, steps, dt_ps, temp_k, k_pos, npt, temps=None):
        d = a.out / name
        if (d / 'final_state.xml').exists():
            sim.loadState(str(d / 'final_state.xml'))
            return False
        if a.stop_at and time.time() > a.stop_at:
            print(f'time budget reached before {name}', flush=True)
            sys.exit(3)
        d.mkdir(exist_ok=True)
        integrator.setStepSize(dt_ps * u.picosecond)
        integrator.setTemperature(temp_k * u.kelvin)
        barostat.setFrequency(25 if npt else 0)
        sim.context.reinitialize(preserveState=True)
        sim.context.setParameter('k_pos', k_pos)
        interval = max(1, round(a.report_ps / dt_ps))
        sim.currentStep = 0
        sim.reporters = [
            app.StateDataReporter(str(d / 'log.csv'), interval, step=True, time=True, potentialEnergy=True, kineticEnergy=True,
                                  temperature=True, volume=True, density=True, speed=True),
            app.DCDReporter(str(d / 'solute.dcd'), interval, atomSubset=list(range(nsolute)), enforcePeriodicBox=False),
            MgReporter(d / 'mg_coordination.csv', interval, top),
            app.CheckpointReporter(str(d / 'checkpoint.chk'), interval * 10),
        ]
        t0 = time.perf_counter()
        if temps is None:
            sim.step(steps)
        else:
            per = steps // len(temps)
            for t in temps:
                integrator.setTemperature(t * u.kelvin)
                sim.step(per)
        wall = time.perf_counter() - t0
        sim.reporters = []  # dropping the reporters closes their files
        e = energy(sim.context)
        sim.saveState(str(d / 'final_state.xml'))
        ns = steps * dt_ps / 1000
        row = dict(name=name, steps=steps, dt_fs=dt_ps * 1000, simulated_ns=ns, k_pos=k_pos, ensemble='NPT' if npt else 'NVT',
                   wall_seconds=wall, ns_per_day=ns / wall * 86400, **e)
        manifest['stages'].append(row); save_manifest(); print(json.dumps(row), flush=True)
        return True

    # 00 minimisation
    dmin = a.out / '00_min'
    if (dmin / 'final_state.xml').exists():
        sim.loadState(str(dmin / 'final_state.xml'))
    else:
        dmin.mkdir(exist_ok=True)
        sim.context.setPositions(xyz0 * u.nanometer)
        sim.context.setPeriodicBoxVectors(*top.getPeriodicBoxVectors())
        before = energy(sim.context)
        f = np.asarray(sim.context.getState(forces=True).getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole / u.nanometer))
        atoms_list = list(top.atoms())
        worst = [dict(atom=atoms_list[i].name, residue=atoms_list[i].residue.name, resid=atoms_list[i].residue.id,
                      chain=atoms_list[i].residue.chain.id, force=float(np.linalg.norm(f[i])))
                 for i in np.argsort(-np.linalg.norm(f, axis=1))[:10]]
        print('largest initial forces', json.dumps(worst), flush=True)
        t0 = time.perf_counter()
        # Capped steepest descent on the GPU clears the worst overlaps first, so L-BFGS does not fall back to CPU forces.
        sd = mm.CustomIntegrator(0.0)
        sd.addGlobalVariable('dmax', 0.0005)
        sd.addGlobalVariable('alpha', 2e-6)
        sd.addComputePerDof('x', 'x + max(-dmax, min(dmax, alpha*f))')
        sd.addConstrainPositions()
        sd_ctx = mm.Context(system, sd, platform, props)
        sd_ctx.setPositions(xyz0 * u.nanometer)
        sd_ctx.setPeriodicBoxVectors(*top.getPeriodicBoxVectors())
        sd_ctx.setParameter('k_pos', 1000.0)
        sd_log = []
        for block in range(10):
            sd.step(300)
            sd_log.append(energy(sd_ctx))
        sim.context.setPositions(sd_ctx.getState(positions=True).getPositions(asNumpy=True))
        del sd_ctx, sd
        print('capped descent', json.dumps(sd_log[-1]), flush=True)
        sim.minimizeEnergy(tolerance=10 * u.kilojoule_per_mole / u.nanometer, maxIterations=a.min_iterations)
        after = energy(sim.context)
        sim.context.setVelocitiesToTemperature(50 * u.kelvin, a.seed)
        sim.saveState(str(dmin / 'final_state.xml'))
        st = sim.context.getState(positions=True)
        solute = app.PDBFile(str(a.prepared / 'solute.pdb'))
        with open(dmin / 'minimized_solute.pdb', 'w') as f:
            app.PDBFile.writeFile(solute.topology, st.getPositions()[:nsolute], f, keepIds=True)
        row = dict(name='00_min', before=before, largest_initial_forces=worst, after_capped_descent=sd_log, after=after, wall_seconds=time.perf_counter() - t0)
        manifest['stages'].append(row); save_manifest(); print(json.dumps(row), flush=True)

    plan = [('01_heat', 50000, 0.002, 300, 1000.0, False, list(np.linspace(50, 300, 10))),
            ('02_npt_k1000', 25000, 0.004, 300, 1000.0, True, None),
            ('03_npt_k100', 25000, 0.004, 300, 100.0, True, None),
            ('04_npt_k10', 25000, 0.004, 300, 10.0, True, None)]
    for name, steps, dt, temp, k, npt, temps in plan:
        run_stage(name, steps, dt, temp, k, npt, temps)
    nseg = math.ceil(a.production_ns / a.segment_ns - 1e-9)
    for i in range(nseg):
        run_stage(f'prod_{i:03d}', round(a.segment_ns * 1000 / 0.004), 0.004, 300, 0.0, True)
    st = sim.context.getState(positions=True)
    solute = app.PDBFile(str(a.prepared / 'solute.pdb'))
    with open(a.out / 'final_solute.pdb', 'w') as f:
        app.PDBFile.writeFile(solute.topology, st.getPositions()[:nsolute], f, keepIds=True)
    manifest['complete'] = True; save_manifest()


if __name__ == '__main__':
    main()
