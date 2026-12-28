"""Nucleotide parameter tests. Run: python -m pytest -q tests"""
import os, sys, io
import numpy as np, pytest
import xml.etree.ElementTree as ET
import openmm as mm, openmm.app as app, openmm.unit as u
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'scripts'))
import ff

KJ = u.kilojoule_per_mole


def topo(residue, name):
    """Topology for one residue straight from a template."""
    top = app.Topology(); ch = top.addChain(); r = top.addResidue(name, ch); at = {}
    for a in residue.findall('Atom'):
        n = a.get('name')
        el = 'P' if n in ('PA', 'PB', 'PG') else n[0]
        at[n] = top.addAtom(n, app.element.get_by_symbol(el), r)
    for b in residue.findall('Bond'):
        top.addBond(at[b.get('atomName1')], at[b.get('atomName2')])
    return top, list(at)


def residue(root, name):
    return next(x for x in root.find('Residues') if x.get('name') == name)


def terms(system, x):
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName('Reference'))
    ctx.setPositions(x)
    return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(KJ)


def relaxed(system, n, seed):
    rng = np.random.default_rng(seed)
    integ = mm.LangevinIntegrator(300, 5, 0.0005); integ.setRandomNumberSeed(seed)
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName('Reference'))
    ctx.setPositions(rng.normal(size=(n, 3)) * 0.4)
    mm.LocalEnergyMinimizer.minimize(ctx, 1, 5000)
    ctx.setVelocitiesToTemperature(300, seed); integ.step(500)
    return ctx.getState(getPositions=True).getPositions(asNumpy=True)


@pytest.fixture(scope='module')
def root():
    return ET.fromstring(ff.patched_xml())


@pytest.fixture(scope='module')
def field():
    return ff.load()


@pytest.mark.parametrize('name,natom', [('ATP', 43), ('UTP', 40), ('CTP', 41), ('DGT', 43), ('GTP', 44)])
def test_charge_and_count(root, name, natom):
    q = [float(a.get('charge')) for a in residue(root, name).findall('Atom')]
    assert len(q) == natom
    assert sum(q) == pytest.approx(-4.0, abs=1e-6)


def test_shared_triphosphate(root):
    keep = ['PA', 'PB', 'PG', 'O1A', 'O2A', 'O3A', 'O1B', 'O2B', 'O3B', 'O1G', 'O2G', 'O3G', "O5'", "C5'"]
    ref = None
    for n in ('ATP', 'UTP', 'CTP', 'DGT'):
        d = {a.get('name'): float(a.get('charge')) for a in residue(root, n).findall('Atom')}
        v = [d[k] for k in keep]
        ref = ref or v
        assert v == ref


def by_term(system, x):
    """Energy per force name (kJ/mol)."""
    out = {}
    for i, f in enumerate(system.getForces()):
        f.setForceGroup(i)
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName('Reference')); ctx.setPositions(x)
    for i, f in enumerate(system.getForces()):
        out[f.getName()] = ctx.getState(getEnergy=True, groups={i}).getPotentialEnergy().value_in_unit(KJ)
    return out


@pytest.fixture(scope='module')
def old_field():
    return app.ForceField('charmm36.xml')


@pytest.mark.parametrize('seed', [1, 2, 3])
def test_atp_matches_official_c36(root, field, old_field, seed):
    """Every term except the amino-group improper must equal CHARMM's own ATP residue (OpenMM charmm36.xml).

    The N6 amino improper differs between CHARMM releases (2018 file 50.2, current file 25.1 kJ/mol/rad^2). We keep the
    current adenine value; test_atp_impropers_match_current_adenine covers it."""
    top, names = topo(residue(root, 'ATP'), 'ATP')
    a = field.createSystem(top, nonbondedMethod=app.NoCutoff)
    b = old_field.createSystem(top, nonbondedMethod=app.NoCutoff)
    x = relaxed(a, len(names), seed); ea, eb = by_term(a, x), by_term(b, x)
    assert {k for k in ea if k != 'CustomTorsionForce'} == {k for k in eb if k != 'CustomTorsionForce'}
    for k in ea:
        if k != 'CustomTorsionForce':
            assert ea[k] == pytest.approx(eb[k], abs=0.01), k


def test_atp_impropers_match_current_adenine():
    t = ff.patched_xml()
    line = {n: next(l for l in t.split('\n') if l.startswith(f"    '{n}': (((")).split(': ', 1)[1] for n in ('ATP', 'ADE', 'DGT', 'GUA')}
    assert line['ATP'] == line['ADE'] and line['DGT'] == line['GUA']


@pytest.fixture(scope='module')
def patched_field(root):
    """GTP + CHARMM's DEOX_0 patch, applied by OpenMM's own patch machinery."""
    r2 = ET.fromstring(ff.patched_xml())
    res = r2.find('Residues'); res.remove(residue(r2, 'DGT'))
    gtp = residue(r2, 'GTP')
    for c in gtp.findall('AllowPatch'):
        gtp.remove(c)
    ET.SubElement(gtp, 'AllowPatch', name='DEOX_0')
    patch = next(p for p in r2.find('Patches') if p.get('name') == 'DEOX_0')
    for c in list(patch):
        if c.get('name') == 'P':      # the monophosphate P does not exist in a free triphosphate
            patch.remove(c)
    return app.ForceField(io.StringIO(ET.tostring(r2, encoding='unicode')))


@pytest.mark.parametrize('seed', [1, 2, 3])
def test_dgtp_matches_charmm_patch(root, field, patched_field, seed):
    top, names = topo(residue(root, 'DGT'), 'DGT')
    s1 = field.createSystem(top, nonbondedMethod=app.NoCutoff)
    s2 = patched_field.createSystem(top, nonbondedMethod=app.NoCutoff)
    x = relaxed(s1, len(names), seed)
    assert terms(s1, x) == pytest.approx(terms(s2, x), abs=0.05)


def test_impropers_present(root, field):
    """Base planarity terms exist for the two added residues (they are applied by name in the XML script)."""
    def nimp(name):
        top, _ = topo(residue(root, name), name)
        s = field.createSystem(top, nonbondedMethod=app.NoCutoff)
        return sum(f.getNumTorsions() for f in s.getForces() if isinstance(f, mm.CustomTorsionForce))
    assert nimp('ATP') == 2 and nimp('DGT') == nimp('GTP') == 3
