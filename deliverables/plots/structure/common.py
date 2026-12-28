"""Shared helpers for building, running and analysing the systems."""
import sys, yaml, functools; from pathlib import Path
import numpy as np, openmm as mm, openmm.app as app, openmm.unit as u
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).parent))
from config.project import *; import ff
import xml.etree.ElementTree as ET
CFG = yaml.safe_load(open(ROOT/"config/md.yaml"))
NTP_RES = ("ATP", "UTP", "CTP", "DGT", "GTP")
WATER = ("HOH", "TIP3", "WAT")
NUM0, NUM1 = 32, 684
CORE_SET = set(CORE)

@functools.lru_cache(maxsize=1)
def ntp_templates():
    r = ET.fromstring(ff.patched_xml()).find("Residues")
    return {x.get("name"): dict(atoms=[a.get("name") for a in x.findall("Atom")], bonds=[(b.get("atomName1"), b.get("atomName2")) for b in x.findall("Bond")]) for x in r if x.get("name") in NTP_RES}

def element(name, res):
    if res in ("MG",): return app.element.magnesium
    return app.element.phosphorus if name in ("PA", "PB", "PG", "P") else app.element.get_by_symbol(name.lstrip("0123456789")[0])

def add_ntp_bonds(top):
    """mmCIF does not carry bonds for our nucleotide residues; restore them from the force-field templates."""
    have = {frozenset((b[0].index, b[1].index)) for b in top.bonds()}
    for r in top.residues():
        if r.name in NTP_RES:
            at = {a.name: a for a in r.atoms()}
            for i, j in ntp_templates()[r.name]["bonds"]:
                if i in at and j in at and frozenset((at[i].index, at[j].index)) not in have: top.addBond(at[i], at[j])
    return top

def hydrogen_definitions():
    """Hydrogens.xml entries for the nucleotides, derived from the templates (Modeller needs them to place H atoms)."""
    root = ET.Element("Residues")
    for n, t in ntp_templates().items():
        r = ET.SubElement(root, "Residue", name=n); par = {}
        for i, j in t["bonds"]:
            if i[0] == "H": par[i] = j
            if j[0] == "H": par[j] = i
        for h in t["atoms"]:
            if h in par: ET.SubElement(r, "H", name=h, parent=par[h])
    import io; app.Modeller.loadHydrogenDefinitions(io.StringIO(ET.tostring(root, encoding="unicode")))

def load_cif(path):
    p = app.PDBxFile(str(path)); add_ntp_bonds(p.topology); return p.topology, p.getPositions(asNumpy=True)

def create_system(top, hmr=True, periodic=True, constrain=True):
    n = CFG["nonbonded"]
    return ff.load().createSystem(top, nonbondedMethod=app.PME if periodic else app.CutoffNonPeriodic, nonbondedCutoff=n["cutoff_nm"], switchDistance=n["switch_nm"], ewaldErrorTolerance=n["ewald_tolerance"],
                                  constraints=app.HBonds if constrain else None, rigidWater=constrain, hydrogenMass=CFG["hydrogen_mass_Da"]*u.amu if hmr else None)

def box_vectors(L_nm):
    return [mm.Vec3(*v)*L_nm for v in ((1, 0, 0), (0, 1, 0), (.5, .5, .5**.5))]

def atom_groups(top):
    """backbone / side-chain heavy atoms of protein, and ligand cluster (NTP heavy atoms, Mg, first-shell waters tagged as chain 'W')."""
    bb, sc, lig = [], [], []
    for a in top.atoms():
        if a.element is None or a.element.symbol == "H": continue
        r = a.residue.name
        if r in NTP_RES or r == "MG" or (r in WATER and a.residue.chain.id == "W"): lig.append(a.index)
        elif r in WATER or r in ("K", "CL", "POT", "CLA", "K+", "Cl-"): continue
        elif a.name in ("N", "CA", "C", "O"): bb.append(a.index)
        else: sc.append(a.index)
    return bb, sc, lig
