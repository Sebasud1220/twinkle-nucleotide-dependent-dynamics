#!/usr/bin/env python3
"""Deletion hexamers built from the shared relaxed wild-type coordinates, so every construct starts from the same architecture.

ΔZBD, ΔCTT and Δtail are terminal truncations: delete the residues, cap the new terminus, relax only what moved.
Δcap (623-632) is an internal deletion. Removing it leaves N622 and N633 far apart, so the real construct must
re-route the chain there; that is a prediction problem, not a minimisation problem, and this script refuses to fake it.
The AlphaFold3 prediction in inputs/af3/dcap_6utp_6mg supplies that re-routing; a Δcap system can be built from those
coordinates, which this script does not do.
Outputs structures/variants/{construct}_{state}_dry.cif and a report. Idempotent; --force rebuilds.
"""
from common import *
import pandas as pd
import json, argparse, importlib
prep = importlib.import_module("10_prepare_structures"); PLAT = prep.PLAT
OUT = ROOT/"structures/variants"; OUT.mkdir(parents=True, exist_ok=True)
STATES = ("Apo", "UTP")
def deleted(v): return {r for a, b in VARIANTS[v] for r in range(a, b+1)}

def build_one(v, state, force=False):
    out = OUT/f"{v}_{state}_dry.cif"
    if out.exists() and not force: return print(f"skip {out.name}"), None
    src = ROOT/f"structures/{state}_dry.cif"; hydrogen_definitions(); top0, pos0 = load_cif(src)
    m = app.Modeller(top0, pos0); d = deleted(v)
    gone = [r for r in m.topology.residues() if r.chain.id in "ABCDEF" and int(r.id) in d]
    m.delete(gone)
    import pdbfixer, io                                              # the truncation makes a new terminus: it needs its OXT
    tmp = ROOT/f"structures/variants/.{v}_{state}_cut.pdb"
    with open(tmp, "w") as f: app.PDBFile.writeFile(m.topology, m.positions, f, keepIds=True)
    fx = pdbfixer.PDBFixer(filename=str(tmp)); fx.findMissingResidues(); fx.missingResidues = {}
    fx.findMissingAtoms(); fx.addMissingAtoms(); tmp.unlink()
    m = app.Modeller(fx.topology, fx.positions); add_ntp_bonds(m.topology)
    m.addHydrogens(None, pH=CFG["pH"], variants=prep.variants(m.topology), platform=PLAT)
    top, pos = m.topology, np.array(m.positions.value_in_unit(u.nanometer))
    edge = {a for a, b in VARIANTS[v] for a in (a-2, a-1, a, b, b+1, b+2)}
    def k(a):
        r = int(a.residue.id)
        if a.residue.chain.id in "ABCDEF" and (r in edge or any(abs(r-e) <= 3 for e in edge)): return 0.0       # free
        return 1e4                                                     # held near its wild-type place
    newpos, e0, e1, fmax = prep.restrained_min(top, pos*u.nanometer, k, 400)
    with open(out, "w") as f: app.PDBxFile.writeFile(top, newpos, f, keepIds=True)
    rec = dict(construct=v, state=state, atoms=top.getNumAtoms(), residues_per_chain=len([r for r in top.residues() if r.chain.id == "A"]),
               energy_before=round(e0, 1), energy_after=round(e1, 1), max_force_kJ_nm=round(fmax, 1), file=str(out.relative_to(ROOT)))
    print(f"{v} {state}: {rec['atoms']} atoms, E {e0:.3g} -> {e1:.3g} kJ/mol")
    return None, rec

def exposure():
    """surface that each deletion uncovers on the wild-type hexamer (upper bound: the rest of the protein is not allowed to relax)"""
    import mdtraj as md
    t = md.load(ROOT/"structures/Apo_dry.cif"); t = t.atom_slice([a.index for a in t.top.atoms if a.element.symbol != "H"])
    rows = []; base = md.shrake_rupley(t, mode="residue")[0].sum()*100
    for v in VARIANTS:
        d = deleted(v); keep = [a.index for a in t.top.atoms if a.residue.resSeq not in d]
        s = md.shrake_rupley(t.atom_slice(keep), mode="residue")[0].sum()*100
        rows.append(dict(construct=v, hexamer_SASA_A2=round(base, 0), after_deletion_A2=round(s, 0), change_A2=round(s-base, 0),
                         per_subunit_A2=round((s-base)/6, 0)))
    pd.DataFrame(rows).to_csv(ROOT/"analysis/variants/deletion_exposure.csv", index=False); print("wrote deletion_exposure.csv")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("constructs", nargs="*", default=["ΔZBD", "ΔCTT", "Δtail"]); ap.add_argument("--force", action="store_true")
    a = ap.parse_args(); rep = []
    for v in a.constructs:
        if v == "Δcap":
            print("Δcap is not built here: the deletion is internal, so the chain must be re-routed.\n"
                  "The prediction is in inputs/af3/dcap_6utp_6mg; a system built from it has to start from those coordinates."); continue
        for st in STATES:
            _, r = build_one(v, st, a.force)
            if r: rep.append(r)
    exposure()
    if rep:
        p = ROOT/"structures/variants/build_report.json"; old = json.load(open(p)) if p.exists() else []
        json.dump({r["construct"]+"_"+r["state"]: r for r in rep} | ({x["construct"]+"_"+x["state"]: x for x in old} if isinstance(old, list) else old), open(p, "w"), indent=1)
