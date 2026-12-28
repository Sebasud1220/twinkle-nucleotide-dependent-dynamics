# Resources and blockers

## What production needs
15 runs of 100 ns (five conditions, three replicas) = 1.5 µs on 522,000 atoms.

| GPU | ns/day (estimate) | Pilots, 15 × 11.5 ns-equivalents | Production | One 100 ns run |
|---|---|---|---|---|
| T4 (scaled from your October run) | 9–12 | 15–19 GPU-days | 129–167 GPU-days | 9–11 days |
| A100 | 35–58 | 3–5 | 26–43 | 2–3 days |
| L40S or H100 | 55–94 | 2–3 | 16–27 | 1–2 days |

Storage: about 0.5 GB per run, 8 GB in all. Memory: about 2 GB of GPU memory and 8 GB of RAM per run.

**These are estimates, not measurements.** This machine has no GPU. The T4 row scales one timing from your October notebook. The other rows interpolate the published OpenMM rates (openmm.org) and divide by 1.8–3.0 for our longer cutoff and NBFIX. Run `hpc/benchmark.sbatch` first; it takes minutes and replaces this table.

## Order of work on your cluster
1. Edit `hpc/site.sh` (project path, Python path, partition).
2. `sbatch hpc/benchmark.sbatch`
3. `sbatch hpc/pilot.sbatch` runs minimization, equilibration, 5 ns pilots and QC for all 15.
4. Read the QC files. If all pass and you approve the cost, create `config/PRODUCTION_APPROVED` yourself and run `hpc/submit_production.sh`. It refuses to start otherwise.

## Blockers
1. **A GPU.** Nothing beyond small tests can run here.
2. **DNA or no DNA** (DECISIONS D2). This changes what the simulations can say about unwinding. Without DNA they address the pocket and the cap only.
3. **UTP series concentration** and **ΔPrimase boundaries** (see `paper/manuscript/CHANGES_AND_QUESTIONS.md`). They affect how results are compared with the assays, not the simulations.
