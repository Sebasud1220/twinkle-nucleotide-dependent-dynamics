"""CHARMM36m/C36 force field for the project.

OpenMM's `charmm36_2024.xml` (June-2025 toppar) has CHARMM's own GTP, UTP and CTP but no ATP or dGTP.
Both are added here from parameters that are already in that file. No parameter is invented or fitted:
  ATP  = ADE base charges/types + GTP ribose-triphosphate (identical to the ATP residue of `charmm36.xml`)
  dGTP = GTP with CHARMM's own DEOX_0 sugar patch (same patch that turns RNA guanosine into dG)
Consequence: all four nucleotides share one triphosphate, so differences between conditions come only
from the base and the 2'-OH.
"""
import copy, functools, io, json, os, sys
import xml.etree.ElementTree as ET
import openmm.app as app

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'config'))
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
DATA = os.path.join(os.path.dirname(app.__file__), 'data')
FF_MAIN, FF_WATER = 'charmm36_2024.xml', 'charmm36_2024/water.xml'
BASE_ADE = ['N9', 'C5', 'N7', 'C8', 'H8', 'N1', 'C2', 'H2', 'N3', 'C4', 'C6', 'N6', 'H61', 'H62']


def _bond(res, a, b):
    ET.SubElement(res, 'Bond', atomName1=a, atomName2=b)


def make_residues(root):
    R = {x.get('name'): x for x in root.find('Residues')}
    P = {x.get('name'): x for x in root.find('Patches')}
    gtp, ade, deox = R['GTP'], R['ADE'], P['DEOX_0']
    ga = {a.get('name'): a for a in gtp.findall('Atom')}
    gua_base = [n for n in ga if "'" not in n and n[0] in 'NCOH' and n != 'H3T' and n not in
                ('O1A', 'O2A', 'O3A', 'O1B', 'O2B', 'O3B', 'O1G', 'O2G', 'O3G')]
    # ATP
    atp = ET.Element('Residue', name='ATP')
    for n, a in ga.items():
        if n not in gua_base:
            atp.append(copy.deepcopy(a))
    aa = {a.get('name'): a for a in ade.findall('Atom')}
    for n in BASE_ADE:
        atp.append(copy.deepcopy(aa[n]))
    for b in gtp.findall('Bond'):
        i, j = b.get('atomName1'), b.get('atomName2')
        if i not in gua_base and j not in gua_base:
            _bond(atp, i, j)
    for b in ade.findall('Bond'):
        i, j = b.get('atomName1'), b.get('atomName2')
        if i in BASE_ADE and j in BASE_ADE:
            _bond(atp, i, j)
    _bond(atp, "C1'", 'N9')
    # dGTP
    dgt = ET.Element('Residue', name='DGT')
    change = {c.get('name'): c for c in deox.findall('ChangeAtom') if c.get('name') in ga}
    removed = {c.get('name') for c in deox.findall('RemoveAtom')}
    for n, a in ga.items():
        if n in removed:
            continue
        a = copy.deepcopy(a)
        if n in change and n != 'P':
            a.set('type', change[n].get('type'))
            a.set('charge', change[n].get('charge'))
        dgt.append(a)
    for b in gtp.findall('Bond'):
        i, j = b.get('atomName1'), b.get('atomName2')
        if i not in removed and j not in removed:
            _bond(dgt, i, j)
    _bond(dgt, "C2'", "H2'")
    return atp, dgt


@functools.lru_cache(maxsize=1)
def patched_xml():
    root = ET.parse(os.path.join(DATA, FF_MAIN)).getroot()
    atp, dgt = make_residues(root)
    root.find('Residues').append(atp)
    root.find('Residues').append(dgt)
    s = root.find('Script')
    t = s.text
    line = {n: next(l for l in t.split('\n') if l.startswith(f"    '{n}': (((")) for n in ('ADE', 'GUA')}
    add = line['ADE'].replace("'ADE'", "'ATP'", 1) + '\n' + line['GUA'].replace("'GUA'", "'DGT'", 1) + '\n'
    t = t.replace('residue_impropers = {\n', 'residue_impropers = {\n' + add, 1)
    t = t.replace('residue_order = {\n', "residue_order = {\n    'DGT': 100000,\n", 1)
    s.text = t
    return ET.tostring(root, encoding='unicode')


@functools.lru_cache(maxsize=1)
def load():
    return app.ForceField(io.StringIO(patched_xml()), FF_WATER)


def write_provenance():
    root = ET.parse(os.path.join(DATA, FF_MAIN)).getroot()
    out = ET.Element('ForceField')
    res = ET.SubElement(out, 'Residues')
    for r in make_residues(root):
        res.append(r)
    ET.indent(out)
    ET.ElementTree(out).write(os.path.join(ROOT, 'parameters', 'atp_dgtp_residues.xml'))
    q = {r.get('name'): round(sum(float(a.get('charge')) for a in r.findall('Atom')), 6) for r in res}
    info = root.find('Info')
    json.dump({'main': FF_MAIN, 'water': FF_WATER, 'net_charge_added_residues': q,
               'source': [(c.tag, (c.text or '')[:200]) for c in info][:8]},
              open(os.path.join(ROOT, 'parameters', 'provenance.json'), 'w'), indent=1)
    return q


if __name__ == '__main__':
    print(write_provenance())
