#!/usr/bin/env python3
"""Can CPU-only docking place a nucleotide in the Twinkle pocket? A redocking test.

This script does not produce a result for the paper. It answers one method question:
whether an AutoDock Vina-family program, which needs no GPU, can reproduce a nucleotide
pose that we already have, and therefore whether docking could be trusted to place or to
rank nucleotides in this project. The test is redocking: the nucleotide is rebuilt from
SMILES as a fresh conformer, docked into one site of a structure we already have, and the
poses are compared with the nucleotide coordinates of that same structure by a
symmetry-aware heavy-atom RMSD. Under 2 A is the usual pass mark.

Two kinds of reference are available and both matter:
  a predicted pose   structures/{GTP_relaxed,ATP_dry,...}.cif - our own AlphaFold3 model
                     after the exchange and relaxation of D1/D11, i.e. a modelling choice
  an observed pose   inputs/pdb/8e2l.cif - ATP seen in a cryo-EM map of Lates Twinkle
                     (E325Q, staircase ring). Failing here cannot be blamed on our model.

What is held fixed, and why it is a limit:
  - The receptor is the two protein chains that contact the nucleotide, taken rigid from
    the chosen structure. The NTP site sits at a subunit interface, so one chain alone
    would be the wrong pocket.
  - The site Mg is kept in the receptor by default (--no-mg drops it). Vina's scoring has
    no electrostatic term, so this is a shape-and-type effect only, not coordination.
  - The nucleotide is built as the 4- anion, matching decision D5. Vina carries no formal
    charges either, so the charge enters only through which hydrogens exist.

Outputs analysis/docking/<tag>.json (scores, RMSDs, timings) and <tag>_poses.pdbqt.
Idempotent: a finished output is skipped unless --force.

Needs the docking environment, not twinkle-md:
    mamba env create -f environment-docking.yml && mamba activate twinkle-dock
"""
import sys, json, time, argparse, subprocess, shutil
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.project import ROOT, NTP, LC_OFFSET

try:
    import gemmi
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolAlign
    from rdkit.Geometry import Point3D
    from vina import Vina
    from meeko import PDBQTMolecule, RDKitMolCreate
except ImportError as e:                                     # pragma: no cover - environment guard
    sys.exit(f"{e}\nThis script needs the docking environment, which is separate from "
             f"twinkle-md:\n    mamba env create -f {ROOT/'environment-docking.yml'}\n"
             f"    mamba activate twinkle-dock")

OUT = ROOT/"analysis/docking"

# ---------------------------------------------------------------- the ligands
# The five nucleotides of the project as 4- anions (D5). Built from SMILES rather than
# lifted from the structure so that the docked conformer owes nothing to the answer.
_TRIP = "COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-]"
_RIBOSE = "[C@@H]1O[C@H](" + _TRIP + ")[C@@H](O)[C@H]1O"
_DEOXY  = "[C@@H]1O[C@H](" + _TRIP + ")[C@@H](O)C1"
SMILES = {
    "ATP":  "Nc1ncnc2c1ncn2"          + _RIBOSE,
    "GTP":  "Nc1nc2c(c(=O)[nH]1)ncn2" + _RIBOSE,
    "CTP":  "Nc1ccn(c(=O)n1)"         + _RIBOSE,
    "UTP":  "O=C1C=CN(C(=O)N1)"       + _RIBOSE,
    "dGTP": "Nc1nc2c(c(=O)[nH]1)ncn2" + _DEOXY,
}
FORMULA = {"ATP": "C10H12N5O13P3", "GTP": "C10H12N5O14P3", "CTP": "C9H12N3O14P3",
           "UTP": "C9H11N2O15P3", "dGTP": "C10H12N5O13P3"}

# Where each target's nucleotide lives, and what the reference pose is called there.
TARGETS = {
    "GTP_relaxed": dict(path="structures/GTP_relaxed.cif", comp="GTP", kind="predicted"),
    "ATP":  dict(path="structures/ATP_dry.cif",  comp="ATP", kind="predicted"),
    "UTP":  dict(path="structures/UTP_dry.cif",  comp="UTP", kind="predicted"),
    "CTP":  dict(path="structures/CTP_dry.cif",  comp="CTP", kind="predicted"),
    "dGTP": dict(path="structures/dGTP_dry.cif", comp="DGT", kind="predicted"),
    "8e2l": dict(path="inputs/pdb/8e2l.cif",     comp="ATP", kind="observed"),
}
METALS = {"MG", "MN", "ZN", "CA"}


def build_ligand(name, sdf, seed=0xF00D):
    """One fresh 3D conformer of the nucleotide, with its formula checked."""
    m = Chem.AddHs(Chem.MolFromSmiles(SMILES[name]))
    f = Chem.rdMolDescriptors.CalcMolFormula(m).split("-")[0]
    assert f == FORMULA[name], f"{name}: built {f}, expected {FORMULA[name]}4-"
    assert Chem.GetFormalCharge(m) == -4, f"{name} is not the 4- anion"
    ps = AllChem.ETKDGv3(); ps.randomSeed = seed
    assert AllChem.EmbedMolecule(m, ps) == 0, f"{name}: embedding failed"
    AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
    m.SetProp("_Name", name)
    Chem.MolToMolFile(m, str(sdf))
    return Chem.rdMolDescriptors.CalcNumRotatableBonds(m)


def cut_site(target, site, work, keep_mg=True):
    """Write the two chains that form one nucleotide site, that site's metal, and the
    reference nucleotide. Returns (receptor pdb, reference pdb, centre, contacts)."""
    t = TARGETS[target]
    st = gemmi.read_structure(str(ROOT/t["path"]))
    st.remove_alternative_conformations(); st.remove_waters(); st.setup_entities()
    model = st[0]
    copies = [(ch.name, r) for ch in model for r in ch if r.name == t["comp"]]
    if not copies:
        sys.exit(f"{t['path']} holds no {t['comp']}")
    if not 1 <= site <= len(copies):
        sys.exit(f"site {site} out of range: {t['path']} holds {len(copies)} copies of {t['comp']}")
    _, lig = copies[site - 1]
    centre = np.mean([[a.pos.x, a.pos.y, a.pos.z] for a in lig], axis=0)

    ns = gemmi.NeighborSearch(st, 6.0).populate()
    contacts, metals = {}, []
    for a in lig:
        for mark in ns.find_atoms(a.pos, "\0", radius=6.0):
            cra = mark.to_cra(model)
            if cra.residue.name == t["comp"] and cra.residue.seqid.num == lig.seqid.num:
                continue
            info = gemmi.find_tabulated_residue(cra.residue.name)
            if cra.residue.name in METALS:
                key = (cra.chain.name, cra.residue.seqid.num)
                if key not in [k for k, _ in metals]:
                    metals.append((key, cra.residue))
            elif info and info.is_amino_acid():
                contacts.setdefault(cra.chain.name, set()).add(cra.residue.seqid.num)
    keep = sorted(contacts, key=lambda c: -len(contacts[c]))[:2]

    sel = gemmi.Structure(); sel.add_model(gemmi.Model("1"))
    for name in keep:
        chain = gemmi.Chain(name)
        for r in model[name]:
            info = gemmi.find_tabulated_residue(r.name)
            if info and info.is_amino_acid():
                chain.add_residue(r)
        sel[0].add_chain(chain)
    if keep_mg and metals:
        chain = gemmi.Chain("M")
        for i, (_, r) in enumerate(metals):
            rr = gemmi.Residue(); rr.name = r.name; rr.seqid = gemmi.SeqId(i + 1, " ")
            rr.het_flag = "H"
            for a in r:
                rr.add_atom(a)
            chain.add_residue(rr)
        sel[0].add_chain(chain)
    sel.setup_entities()
    sel.remove_hydrogens() if t["kind"] == "observed" else None
    rec = work/"receptor.pdb"; sel.write_pdb(str(rec))

    ls = gemmi.Structure(); ls.add_model(gemmi.Model("1"))
    lc = gemmi.Chain("N"); lc.add_residue(lig); ls[0].add_chain(lc); ls.setup_entities()
    ref = work/"reference.pdb"; ls.write_pdb(str(ref))
    return rec, ref, centre, {c: sorted(contacts[c]) for c in keep}, [r.name for _, r in metals]


def prepare_receptor(rec_pdb, centre, box, work, allow_bad_res):
    """Meeko writes the rigid receptor. A crystal or cryo-EM model with truncated side
    chains needs --allow_bad_res; the caller checks afterwards that nothing was dropped
    from the box itself."""
    base = work/"receptor"
    cmd = [shutil.which("mk_prepare_receptor.py") or "mk_prepare_receptor.py",
           "--read_pdb", str(rec_pdb), "-o", str(base), "-p",
           "--box_center", *[f"{v:.3f}" for v in centre],
           "--box_size", *[str(box)] * 3]
    if allow_bad_res:
        cmd.append("--allow_bad_res")
    r = subprocess.run(cmd, capture_output=True, text=True)
    pdbqt = base.with_suffix(".pdbqt")
    if not pdbqt.exists():
        sys.exit(f"receptor preparation failed:\n{r.stdout[-3000:]}\n{r.stderr[-2000:]}")
    return pdbqt, dropped_in_box(rec_pdb, pdbqt, centre, box)


def _residues_in_box(path, centre, box):
    """Residues with a heavy atom inside the cubic search box itself.

    Inside the box, not inside the sphere around it: a residue at a corner distance can
    sit outside the box. Heavy atoms only, because Meeko merges non-polar hydrogens into
    the carbon that carries them, so a residue whose only atom in the box is such a
    hydrogen would otherwise look as though preparation had thrown it away."""
    half = box / 2
    out = set()
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            el = line[76:79].strip() or line[12:16].strip().lstrip("0123456789")[:1]
            if el.upper() in ("H", "HD", "HS"):
                continue
            p = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            if np.all(np.abs(p - centre) <= half):
                out.add((line[21], line[22:27].strip()))
    return out


def dropped_in_box(src, prepared, centre, box):
    """Residues inside the search box that preparation threw away. Must be empty."""
    return sorted(_residues_in_box(src, centre, box) - _residues_in_box(prepared, centre, box))


def prepare_ligand(sdf, work, name="ligand"):
    out = work/f"{name}.pdbqt"
    cmd = [shutil.which("mk_prepare_ligand.py") or "mk_prepare_ligand.py",
           "-i", str(sdf), "-o", str(out)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if not out.exists():
        sys.exit(f"ligand preparation failed:\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    return out


# ------------------------------------------------------- symmetry-aware RMSD
def _read_reference(ref_pdb, max_bond=1.9):
    """RDKit guesses PDB bonds by distance and so bonds PA to PB at about 2.9 A. Guessed
    bonds longer than a real covalent bond are dropped, and the hydrogens with them; the
    triphosphate then has the connectivity it should."""
    raw = Chem.MolFromPDBFile(str(ref_pdb), removeHs=False, sanitize=False, proximityBonding=True)
    if raw is None:
        sys.exit(f"could not read {ref_pdb}")
    rw = Chem.RWMol(raw); conf = rw.GetConformer()
    for b in list(rw.GetBonds()):
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if (conf.GetAtomPosition(i) - conf.GetAtomPosition(j)).Length() > max_bond:
            rw.RemoveBond(i, j)
    for idx in sorted((a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 1), reverse=True):
        rw.RemoveAtom(idx)
    m = rw.GetMol()
    Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL
                     ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
                     ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
                     ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY, catchErrors=True)
    return m


def _pose_heavy(poses, conf_id):
    m = Chem.Mol(poses); m.RemoveAllConformers()
    m.AddConformer(poses.GetConformer(conf_id), assignId=True)
    return Chem.RemoveHs(m)


def rmsd_series(poses, ref_pdb):
    """RMSD of every pose against the reference, with the ligand's own symmetry allowed
    for. The docked molecule's graph is matched onto the reference and the reference
    coordinates are copied onto it, so both sides carry identical topology."""
    probe = _pose_heavy(poses, 0)
    raw = _read_reference(ref_pdb)
    kek = Chem.Mol(probe); Chem.Kekulize(kek, clearAromaticFlags=True)
    p = Chem.AdjustQueryParameters.NoAdjustments()
    p.makeBondsGeneric = True; p.aromatizeIfPossible = False
    q = Chem.AdjustQueryProperties(kek, p)
    for a in q.GetAtoms():
        a.SetIsAromatic(False); a.SetNoImplicit(True)
        a.SetNumExplicitHs(0); a.SetFormalCharge(0)
    for b in q.GetBonds():
        b.SetIsAromatic(False)
    for a in raw.GetAtoms():
        a.SetFormalCharge(0); a.SetNoImplicit(True); a.SetNumExplicitHs(0)
    match = raw.GetSubstructMatch(q)
    if not match:
        sys.exit("the reference nucleotide does not match the docked molecule: "
                 "check that --ligand names the nucleotide this target carries")
    ref = Chem.Mol(probe); rc = raw.GetConformer(); c = ref.GetConformer()
    for i, j in enumerate(match):
        pos = rc.GetAtomPosition(j)
        c.SetAtomPosition(i, Point3D(pos.x, pos.y, pos.z))
    return [rdMolAlign.CalcRMS(_pose_heavy(poses, i), ref)
            for i in range(poses.GetNumConformers())]


def native_pose_pdbqt(ref_pdb, ligand, work):
    """The reference nucleotide, in its own coordinates, as a PDBQT Vina can score.
    Bond orders come from this project's SMILES; the coordinates are untouched."""
    raw = _read_reference(ref_pdb)
    tpl = Chem.RemoveHs(Chem.MolFromSmiles(SMILES[ligand]))
    try:
        fixed = AllChem.AssignBondOrdersFromTemplate(tpl, raw)
    except ValueError:
        sys.exit(f"the reference nucleotide is not {ligand}: --ligand has to name the nucleotide "
                 f"this target carries, or pass --skip-native-score to dock a different one")
    fixed = Chem.AddHs(fixed, addCoords=True)
    sdf = work/f"native_{ligand}.sdf"
    Chem.MolToMolFile(fixed, str(sdf))
    return prepare_ligand(sdf, work, name="native")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--target", default="GTP_relaxed", choices=sorted(TARGETS))
    ap.add_argument("--ligand", default=None, choices=sorted(SMILES),
                    help="nucleotide to dock; defaults to the one the target carries")
    ap.add_argument("--site", type=int, default=1, help="which copy of the nucleotide (1-based)")
    ap.add_argument("--scoring", default="vina", choices=["vina", "vinardo"])
    ap.add_argument("--exhaustiveness", type=int, default=32)
    ap.add_argument("--box", type=float, default=26.0, help="cubic search box, A")
    ap.add_argument("--poses", type=int, default=20)
    ap.add_argument("--cpu", type=int, default=0, help="0 lets Vina choose")
    ap.add_argument("--seed", type=int, default=20261231)
    ap.add_argument("--no-mg", action="store_true", help="leave the site metal out of the receptor")
    ap.add_argument("--skip-native-score", action="store_true",
                    help="do not score the reference pose in place before docking")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()

    comp = TARGETS[a.target]["comp"]
    ligand = a.ligand or {v: k for k, v in NTP.items()}.get(comp, comp)
    tag = (f"{a.target}_site{a.site}_{ligand}_{a.scoring}_e{a.exhaustiveness}"
           f"_b{int(a.box)}{'_noMg' if a.no_mg else ''}")
    OUT.mkdir(parents=True, exist_ok=True)
    summary = OUT/f"{tag}.json"
    if summary.exists() and not a.force:
        print(f"{summary.relative_to(ROOT)} exists; --force to redo")
        return

    work = OUT/f".work_{tag}"; work.mkdir(parents=True, exist_ok=True)
    rec_pdb, ref_pdb, centre, contacts, metals = cut_site(a.target, a.site, work,
                                                          keep_mg=not a.no_mg)
    print(f"{a.target} site {a.site}: {comp}, centre {np.round(centre, 2)}")
    for ch, res in contacts.items():
        print(f"  chain {ch}: {len(res)} contact residues {res[0]}-{res[-1]}")
    print(f"  metals kept in the receptor: {metals or 'none'}")

    rec_pdbqt, dropped = prepare_receptor(rec_pdb, centre, a.box, work,
                                          allow_bad_res=TARGETS[a.target]["kind"] == "observed")
    if dropped:
        sys.exit(f"preparation dropped residues inside the search box: {dropped}")

    sdf = work/f"{ligand}.sdf"
    rot = build_ligand(ligand, sdf)
    lig_pdbqt = prepare_ligand(sdf, work)
    print(f"  {ligand} as the 4- anion, {rot} rotatable bonds")

    v = Vina(sf_name=a.scoring, cpu=a.cpu, seed=a.seed, verbosity=0)
    v.set_receptor(str(rec_pdbqt))
    v.compute_vina_maps(center=list(centre), box_size=[a.box] * 3)

    # The reference pose scored in place, before anything is docked. This is what tells a
    # sampling failure from a scoring failure: if the pose we already have scores worse
    # than the one the search puts first, the function is preferring a decoy.
    native = {}
    if not a.skip_native_score:
        v.set_ligand_from_file(str(native_pose_pdbqt(ref_pdb, ligand, work)))
        native["native_pose"] = round(float(v.score()[0]), 2)
        v.optimize()
        native["native_pose_minimised"] = round(float(v.score()[0]), 2)

    v.set_ligand_from_file(str(lig_pdbqt))
    t0 = time.time()
    v.dock(exhaustiveness=a.exhaustiveness, n_poses=a.poses)
    seconds = time.time() - t0
    poses_file = OUT/f"{tag}_poses.pdbqt"
    v.write_poses(str(poses_file), n_poses=a.poses, overwrite=True)
    energies = [float(e) for e in v.energies(n_poses=a.poses)[:, 0]]

    poses = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(poses_file),
                                                                 skip_typing=True))[0]
    rmsd = rmsd_series(poses, ref_pdb)
    res = dict(
        target=a.target, reference=TARGETS[a.target]["kind"], structure=TARGETS[a.target]["path"],
        site=a.site, nucleotide=ligand, rotatable_bonds=rot, scoring=a.scoring,
        exhaustiveness=a.exhaustiveness, box_A=a.box, poses=a.poses, seed=a.seed,
        metals_in_receptor=metals if not a.no_mg else [],
        contact_chains={c: [r[0], r[-1]] for c, r in contacts.items()},
        seconds=round(seconds, 1),
        affinity_kcal_per_mol=[round(e, 2) for e in energies],
        rmsd_A=[round(r, 2) for r in rmsd],
        **native,
        top_pose_affinity=round(energies[0], 2), top_pose_rmsd=round(rmsd[0], 2),
        best_rmsd=round(min(rmsd), 2), best_rmsd_rank=int(np.argmin(rmsd)) + 1,
        passes_2A_on_top_pose=bool(rmsd[0] < 2.0),
    )
    summary.write_text(json.dumps(res, indent=1) + "\n")
    shutil.rmtree(work, ignore_errors=True)
    if native:
        print(f"  reference pose scores {native['native_pose']} kcal/mol in place, "
              f"{native['native_pose_minimised']} after local minimisation")
    print(f"  top pose {res['top_pose_affinity']} kcal/mol at {res['top_pose_rmsd']} A; "
          f"best of {a.poses} is {res['best_rmsd']} A at rank {res['best_rmsd_rank']}; "
          f"{res['seconds']} s")
    print(f"  -> {summary.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
