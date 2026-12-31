#!/usr/bin/env python3
"""MM-GBSA for the nucleotide in each of the six sites: 81_mmgbsa.py --condition ATP

What this computes, in the single-trajectory decomposition:

    dG = dE_MM + dG_solv          dE_MM   = ligand-receptor Coulomb + Lennard-Jones, in vacuo
                                  dG_solv = G_GB+SA(complex) - G_GB+SA(receptor) - G_GB+SA(ligand)

Bonded terms cancel exactly in this decomposition, because complex, receptor and ligand are taken
from one set of coordinates, so they are not computed at all. **No entropy term is included.** A
configurational entropy needs an ensemble and a normal-mode or quasi-harmonic calculation; neither
exists here. dG below is therefore an interaction free energy with the solute entropy left out, not
a binding free energy, and it must never be compared with a measured K_1/2 or K_d.

### The one limitation that matters most

There is no trajectory. Every number here comes from **one geometry** — the relaxed AlphaFold3 model
of D1 and D11, the same protein coordinates in all five conditions. MM-GBSA is meant to be averaged
over an ensemble; a single frame carries no conformational relaxation, so the result is a property
of that geometry and of the force field, not an estimate of binding. The matched coordinates make
the comparison between nucleotides as clean as it can be (nothing differs but the base and the
2'-OH) and at the same time empty of the relaxation that would make it meaningful. When production
trajectories exist, pass `--frames` to average over them; that is the calculation this script is
really for.

### How each piece is obtained

dE_MM is the sum over every ligand-receptor atom pair, with no cutoff. Electrostatics are summed
directly from the force field's own charges. Lennard-Jones is not: this force field applies NBFIX
(D4), so OpenMM leaves every epsilon in the NonbondedForce at zero and puts the whole of the
dispersion in a CustomNonbondedForce with per-pair acoef and bcoef tables. Taking sigma and epsilon
from the NonbondedForce therefore returns exactly zero, which is how the first version of this
script was found to be wrong. The term is instead obtained from that force itself, copied and given
one interaction group of ligand against receptor, so the pair tables are the force field's own.
Both terms are exact for these pairs because nothing in the ligand group is bonded to anything in
the receptor, so no exclusion or 1-4 exception spans the boundary; the script asserts this rather
than assuming it, and --validate recomputes the electrostatic term through OpenMM to check the
direct sum against it.

dG_solv must be computed with no cutoff, and this was measured, not assumed. At a 2.5 nm cutoff
ATP site 1 gives dG_solv = +1743 kJ/mol; with no cutoff the same site gives +3646. Truncation does
not cancel in the complex - receptor - ligand subtraction, because the receptor carries +30 e and
every charge beyond the cutoff is dropped from the complex and the receptor by a different amount.
A cutoff is therefore offered only as a fast mode for development, and no cutoff is the default,
at about 25x the cost: roughly 16 minutes a site against 35 seconds.

dG_solv uses OpenMM's own OBC2 (GB-OBC II) with the ACE surface-area term, built from the topology:
mbondi2 radii by element, with hydrogen depending on what carries it. Two consequences to keep in
view. Mg(2+) is not in that table and falls through to the default 1.5 A radius and default screen
parameter — a divalent metal in the binding site is exactly where GB is least reliable, which is
why `--group cluster` is the default and keeps the metal inside the ligand group, where its large
interaction with the triphosphate is internal and cancels. And the three explicit first-shell waters
of D5 sit inside an implicit solvent here, which is a hybrid: with `--group cluster` they travel
with the nucleotide, so their binding to it also cancels.

### Groups

  cluster  (default)  ligand = NTP + its Mg + its three first-shell waters
  ntp                 ligand = NTP alone; the Mg and the waters count as receptor, so the
                      Mg-triphosphate ion pair lands in dE_MM and dominates it

Writes analysis/mmgbsa/<condition>_<group>_<cutoff>.json. Idempotent: a finished output is skipped
unless --force. Needs the twinkle-md environment.
"""
import sys, json, time, argparse
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from common import *                                   # ROOT, load_cif, ff, mm, app, u, NTP_RES
import openmm as mm, openmm.app as app
from openmm.app.internal.customgbforces import GBSAOBC2Force

OUT = ROOT/"analysis/mmgbsa"
ONE_4PI_EPS0 = 138.935456                              # kJ nm / (mol e^2), OpenMM's own constant
STRUCTURE = {"ATP": "structures/ATP_dry.cif", "UTP": "structures/UTP_dry.cif",
             "CTP": "structures/CTP_dry.cif", "dGTP": "structures/dGTP_dry.cif",
             "GTP": "structures/GTP_relaxed.cif"}


def nonbonded_parameters(top):
    """Charges and the system itself, from one createSystem of the whole structure. The system is
    handed on so that its Lennard-Jones force can be used where it stands."""
    system = ff.load().createSystem(top, nonbondedMethod=app.NoCutoff, constraints=None,
                                   rigidWater=False)
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    q = np.array([nb.getParticleParameters(i)[0]._value for i in range(nb.getNumParticles())])
    exceptions = [tuple(nb.getExceptionParameters(k)[:2]) for k in range(nb.getNumExceptions())]
    if max(abs(nb.getParticleParameters(i)[2]._value) for i in range(0, nb.getNumParticles(), 97)):
        sys.exit("the NonbondedForce carries a non-zero epsilon: this force field is not the "
                 "NBFIX setup this script assumes, so the Lennard-Jones term would be counted twice")
    return q, system, exceptions


def site_groups(top, group):
    """Atom indices of each site's ligand. Site i is the i-th NTP residue; its Mg is the i-th of
    chain M and its first-shell waters are the three of chain W that belong to it, which the build
    wrote in site order."""
    res = list(top.residues())
    ntp = [r for r in res if r.name in NTP_RES]
    mg = [r for r in res if r.name == "MG"]
    wat = [r for r in res if r.name in WATER and r.chain.id == "W"]
    if len(ntp) != 6:
        sys.exit(f"expected 6 nucleotides, found {len(ntp)}")
    per_site_water = len(wat) // 6 if wat else 0
    groups = []
    for i in range(6):
        idx = [a.index for a in ntp[i].atoms()]
        if group == "cluster":
            if i < len(mg):
                idx += [a.index for a in mg[i].atoms()]
            for w in wat[i * per_site_water:(i + 1) * per_site_water]:
                idx += [a.index for a in w.atoms()]
        groups.append(np.array(sorted(idx)))
    return groups, dict(nucleotide=ntp[0].name, magnesium=len(mg), waters_per_site=per_site_water)


def check_no_crossing_bonds(top, lig_idx, exceptions):
    """dE_MM is only exact if nothing in the ligand group is bonded to the receptor."""
    s = set(lig_idx.tolist())
    for a, b in top.bonds():
        if (a.index in s) != (b.index in s):
            sys.exit(f"a bond crosses the ligand boundary: {a} - {b}")
    for i, j in exceptions:
        if (i in s) != (j in s):
            sys.exit(f"a nonbonded exception crosses the ligand boundary: {i} - {j}")


def coulomb_interaction(pos, q, lig_idx, rec_idx, block=4000):
    """Coulomb between the two groups, every pair, no cutoff."""
    pl, pr, ql, qr = pos[lig_idx], pos[rec_idx], q[lig_idx], q[rec_idx]
    coul = 0.0
    for s0 in range(0, len(rec_idx), block):
        s1 = min(s0 + block, len(rec_idx))
        d = np.linalg.norm(pl[:, None, :] - pr[None, s0:s1, :], axis=2)
        coul += ONE_4PI_EPS0 * np.sum(ql[:, None] * qr[None, s0:s1] / d)
    return float(coul)


class LennardJones:
    """The force field's own Lennard-Jones force, kept as OpenMM built it and asked for one pair
    block at a time.

    Two earlier routes to the same number both failed, and both failures were instructive enough to
    record here. copy.deepcopy of the force goes through XmlSerializer.clone and intermittently
    raised UnicodeDecodeError on a byte 0xff. Reading the force's pair tables back with
    getTabulatedFunction(i).getFunctionParameters() and rebuilding from them agreed exactly with the
    clone when it worked, but aborted the interpreter with std::bad_alloc or std::length_error about
    half the time, with 13 GB free and no cgroup limit, which is the signature of a bad size request
    rather than of real exhaustion. Those tables hold about 15 MB of pair coefficients.

    So the tables are never read and the force is never copied. The system from createSystem is
    stripped down to this one force, and the pair block is chosen by moving its interaction group,
    which is the one mutation OpenMM supports here. Changing an interaction group needs the context
    reinitialised; preserveState keeps the positions.

    The 1-2, 1-3 and 1-4 exclusions it already carries are left in place and cost nothing: every one
    of them is internal to the ligand group or to the receptor, which check_no_crossing_bonds
    asserts, so none can appear among the cross pairs asked for here."""

    def __init__(self, system, pos, platform):
        keep = [i for i in range(system.getNumForces())
                if isinstance(system.getForce(i), mm.CustomNonbondedForce)]
        if len(keep) != 1:
            sys.exit(f"expected one CustomNonbondedForce carrying the NBFIX Lennard-Jones, "
                     f"found {len(keep)}")
        for i in reversed(range(system.getNumForces())):
            if i != keep[0]:
                system.removeForce(i)
        self.force = system.getForce(0)
        self.force.setNonbondedMethod(mm.CustomNonbondedForce.NoCutoff)
        self.force.addInteractionGroup([0], [1])          # placeholder, moved for every site
        self.ctx = mm.Context(system, mm.VerletIntegrator(0.001), platform)
        self.ctx.setPositions(pos)

    def between(self, lig_idx, rec_idx):
        self.force.setInteractionGroupParameters(0, lig_idx.tolist(), rec_idx.tolist())
        self.ctx.reinitialize(preserveState=True)
        return float(self.ctx.getState(getEnergy=True).getPotentialEnergy()._value)


def coulomb_through_openmm(q, lig_idx, rec_idx, pos, platform):
    """The same electrostatic sum, built as an OpenMM force, to check the direct one. This force is
    built from scratch rather than copied, so it is not exposed to the trouble described above."""
    f = mm.CustomNonbondedForce(f"{ONE_4PI_EPS0}*q1*q2/r")
    f.addPerParticleParameter("q")
    for qi in q:
        f.addParticle([float(qi)])
    f.setNonbondedMethod(mm.CustomNonbondedForce.NoCutoff)
    f.addInteractionGroup(lig_idx.tolist(), rec_idx.tolist())
    system = mm.System()
    for _ in range(f.getNumParticles()):
        system.addParticle(1.0)
    system.addForce(f)
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), platform)
    ctx.setPositions(pos)
    e = ctx.getState(getEnergy=True).getPotentialEnergy()._value
    del ctx, system
    return float(e)


def gb_energy(idx, pos, q, gbp, cutoff, platform):
    """OBC2 + ACE for exactly this set of atoms, built straight from the parameters so that no
    system has to be created again for every site."""
    system = mm.System()
    for _ in idx:
        system.addParticle(1.0)
    force = GBSAOBC2Force(solventDielectric=78.5, soluteDielectric=1.0, SA="ACE",
                          cutoff=cutoff)
    for i in idx:
        force.addParticle([q[i], gbp[i][0], gbp[i][1]])
    force.finalize()
    if cutoff is None:
        force.setNonbondedMethod(mm.CustomNonbondedForce.NoCutoff)
    else:
        force.setNonbondedMethod(mm.CustomNonbondedForce.CutoffNonPeriodic)
        force.setCutoffDistance(cutoff)
    system.addForce(force)
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), platform)
    ctx.setPositions(pos[idx])
    e = ctx.getState(getEnergy=True).getPotentialEnergy()._value
    del ctx, system
    return float(e)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--condition", required=True, choices=sorted(STRUCTURE))
    ap.add_argument("--group", default="cluster", choices=["cluster", "ntp"])
    ap.add_argument("--cutoff", type=float, default=0.0,
                    help="cutoff for the GB pair sums, nm; 0, the default, means none. A cutoff is "
                         "about 25x faster and demonstrably wrong here: see the docstring")
    ap.add_argument("--sites", default="1-6", help="e.g. 1-6 or 1,4")
    ap.add_argument("--validate", action="store_true",
                    help="recompute the electrostatic term through OpenMM for the first site")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()

    sites = []
    for part in a.sites.split(","):
        if "-" in part:
            lo, hi = part.split("-"); sites += list(range(int(lo), int(hi) + 1))
        else:
            sites.append(int(part))
    cutoff = None if a.cutoff == 0 else a.cutoff
    tag = f"{a.condition}_{a.group}_{'nocut' if cutoff is None else f'cut{a.cutoff:g}'}"
    if len(sites) != 6:
        tag += "_sites" + "".join(str(s) for s in sites)
    OUT.mkdir(parents=True, exist_ok=True)
    summary = OUT/f"{tag}.json"
    if summary.exists() and not a.force:
        print(f"{summary.relative_to(ROOT)} exists; --force to redo")
        return

    t0 = time.time()
    top, positions = load_cif(ROOT/STRUCTURE[a.condition])
    pos = np.array(positions.value_in_unit(u.nanometer))
    print(f"{a.condition}: {top.getNumAtoms()} atoms from {STRUCTURE[a.condition]}", flush=True)

    q, system, exceptions = nonbonded_parameters(top)
    print(f"  force field parameters in {time.time()-t0:.0f} s; "
          f"net charge {q.sum():.3f} e", flush=True)
    gbp = GBSAOBC2Force.getStandardParameters(top)
    groups, composition = site_groups(top, a.group)
    platform = mm.Platform.getPlatformByName("CPU")
    lj = LennardJones(system, pos, platform)

    all_idx = np.arange(top.getNumAtoms())
    rows = []
    for s in sites:
        lig = groups[s - 1]
        check_no_crossing_bonds(top, lig, exceptions)
        rec = np.setdiff1d(all_idx, lig)
        t1 = time.time()
        coul = coulomb_interaction(pos, q, lig, rec)
        e_lj = lj.between(lig, rec)
        if a.validate and s == sites[0]:
            check = coulomb_through_openmm(q, lig, rec, pos, platform)
            print(f"  check: direct Coulomb {coul:.1f} vs OpenMM {check:.1f} kJ/mol "
                  f"(difference {abs(coul-check):.3f})", flush=True)
            if abs(coul - check) > 0.1:
                sys.exit("the direct electrostatic sum disagrees with OpenMM")
        g_complex = gb_energy(all_idx, pos, q, gbp, cutoff, platform)
        g_receptor = gb_energy(rec, pos, q, gbp, cutoff, platform)
        g_ligand = gb_energy(lig, pos, q, gbp, cutoff, platform)
        dsolv = g_complex - g_receptor - g_ligand
        row = dict(site=s, ligand_atoms=int(len(lig)), ligand_charge=round(float(q[lig].sum()), 3),
                   dE_coulomb=round(coul, 1), dE_lj=round(e_lj, 1), dE_MM=round(coul + e_lj, 1),
                   dG_solv=round(dsolv, 1), dG_total=round(coul + e_lj + dsolv, 1),
                   seconds=round(time.time() - t1, 1))
        rows.append(row)
        print(f"  site {s}: dE_MM {row['dE_MM']:>10.1f}  dG_solv {row['dG_solv']:>10.1f}  "
              f"dG_total {row['dG_total']:>9.1f} kJ/mol  ({row['seconds']:.0f} s)", flush=True)

    def stat(k):
        v = np.array([r[k] for r in rows], dtype=float)
        return dict(mean=round(float(v.mean()), 1), sd=round(float(v.std(ddof=1)), 1) if len(v) > 1
                    else None, min=round(float(v.min()), 1), max=round(float(v.max()), 1))

    res = dict(
        condition=a.condition, structure=STRUCTURE[a.condition], group=a.group,
        cutoff_nm=cutoff, frames=1, entropy_term=False,
        composition=composition, sites=rows,
        across_sites={k: stat(k) for k in ("dE_coulomb", "dE_lj", "dE_MM", "dG_solv", "dG_total")},
        caveat=("One geometry, no ensemble and no entropy term. The six sites of one ring are not "
                "independent (D12), so their spread is not a standard error. Not a binding free "
                "energy and not comparable with a measured K_1/2."),
        seconds_total=round(time.time() - t0),
    )
    summary.write_text(json.dumps(res, indent=1) + "\n")
    m = res["across_sites"]["dG_total"]
    print(f"  dG_total across {len(rows)} sites: {m['mean']} +/- {m['sd']} kJ/mol "
          f"({m['min']} to {m['max']})")
    print(f"  -> {summary.relative_to(ROOT)}  [{res['seconds_total']} s]")


if __name__ == "__main__":
    main()
