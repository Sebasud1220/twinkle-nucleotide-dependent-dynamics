"""Workflow tests on a small TEST-ONLY system (cap strand 616-633 of chain A with its nucleotide in water; ~2.5 k atoms, CPU).
It checks that the scripts run, restart and gate correctly. Its trajectories live in a temporary directory and are never used for results.
Run: python -m pytest -q tests/test_workflow.py"""
import json, os, subprocess, sys
from pathlib import Path
import numpy as np, pytest
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT/"scripts"))
from common import *; import mdtraj as md, metrics as M
PY = sys.executable; COND = "GTP"

def run(*a, ok=(0,)):
    r = subprocess.run([PY, *map(str, a)], cwd=ROOT, capture_output=True, text=True, env={**os.environ, "OPENMM_CPU_THREADS": "2"}); assert r.returncode in ok, r.stdout[-1500:]+r.stderr[-1500:]; return r

@pytest.fixture(scope="module")
def smoke(tmp_path_factory):
    src = ROOT/"structures/GTP_relaxed.cif"
    if not src.exists(): pytest.skip("run scripts/10_prepare_structures.py first")
    root = tmp_path_factory.mktemp("TEST_ONLY"); top, pos = load_cif(src); x = pos.value_in_unit(u.nanometer); new, X = app.Topology(), []
    c = new.addChain("A"); lo, hi = 616, 633; res = {(r.chain.id, r.id): r for r in top.residues()}
    for n in range(lo, hi+1):
        r = new.addResidue(res["A", str(n)].name, c, str(n))
        for a in res["A", str(n)].atoms():
            if a.element.symbol != "H": new.addAtom(a.name, a.element, r); X.append(x[a.index])
    nxt = next(a for a in res["A", str(hi+1)].atoms() if a.name == "N"); new.addAtom("OXT", app.element.oxygen, r); X.append(x[nxt.index])
    base = np.array([x[a.index] for a in res["A", "621"].atoms()]).mean(0); lig = min((r for r in top.residues() if r.name == COND), key=lambda r: np.linalg.norm(np.array([x[a.index] for a in r.atoms()]).mean(0)-base))
    pg = x[next(a.index for a in lig.atoms() if a.name == "PG")]; mg = min((a for a in top.atoms() if a.residue.name == "MG"), key=lambda a: np.linalg.norm(x[a.index]-pg)); wat = [r for r in top.residues() if r.chain.id == "W" and np.linalg.norm(x[next(r.atoms()).index]-x[mg.index]) < .3]
    r = new.addResidue(COND, new.addChain("N"), "1")
    for a in lig.atoms():
        if a.element.symbol != "H": new.addAtom(a.name, a.element, r); X.append(x[a.index])
    new.addAtom("MG", app.element.magnesium, new.addResidue("MG", new.addChain("M"), "1")); X.append(x[mg.index]); c = new.addChain("W")
    for i, w in enumerate(wat): new.addAtom("O", app.element.oxygen, new.addResidue("HOH", c, str(i+1))); X.append(x[next(w.atoms()).index])
    new.createStandardBonds(); add_ntp_bonds(new); hydrogen_definitions(); m = app.Modeller(new, np.array(X)*u.nanometer); cpu = mm.Platform.getPlatformByName("CPU"); m.addHydrogens(None, pH=7.5, platform=cpu); n0 = m.topology.getNumAtoms()
    m.addSolvent(ff.load(), model="tip3p", boxVectors=box_vectors(3.45), neutralize=False); top = m.topology; assert top.getNumAtoms() > n0+1500
    for ch, name in zip(top.chains(), "ANMWS"): ch.id = name
    d = root/COND; d.mkdir(); app.PDBxFile.writeFile(top, m.positions, open(d/"system.cif", "w"), keepIds=True); return root

def test_minimize_equilibrate_pilot_restart(smoke):
    R = ("--platform", "CPU", "--root", smoke); D = smoke/COND/"rep1"
    run("scripts/12_run.py", COND, 1, "minimize", *R, "--max-iter", 40); j = json.load(open(next((smoke/COND).rglob("*min*.json")))); assert j["finite"] and j["E1"] < j["E0"]
    run("scripts/12_run.py", COND, 1, "equilibrate", *R, "--scale", 1e-6)
    for st in CFG["equilibration"]: assert (D/f"{st['name']}.xml").exists()
    # first call stops at the walltime limit, second call continues to the end
    r = run("scripts/12_run.py", COND, 1, "pilot", *R, "--scale", 8e-5, "--hours", 0, ok=(0, 85)); run("scripts/12_run.py", COND, 1, "pilot", *R, "--scale", 8e-5); assert (D/"pilot.done").exists()
    meta = json.load(open(D/"pilot.json")); total = int(CFG["pilot_ns"]*1e6/CFG["timestep_fs"]["production"]*8e-5); assert meta["step"] == total
    f = sorted(p for p in D.glob("pilot_*.xtc") if "full" not in p.name); top, x = M.load(smoke/COND/"system.cif", [str(p) for p in f]); assert len(x) > 5 and np.isfinite(x).all()
    assert run("scripts/12_run.py", COND, 1, "pilot", *R, "--scale", 8e-5) and json.load(open(D/"pilot.json"))["step"] == total      # finished stage is not repeated
    run("scripts/13_qc.py", COND, 1, "pilot", "--root", smoke, ok=(0, 1)); q = json.load(open(D/"qc_pilot.json")); assert q["checks"]["chirality_changes"]["ok"] and q["checks"]["new_cis_peptides"]["ok"]

def test_production_is_refused_without_approval(tmp_path):
    assert not (ROOT/"config/PRODUCTION_APPROVED").exists()
    r = subprocess.run([PY, "scripts/12_run.py", "Apo", "1", "production", "--platform", "CPU", "--root", str(tmp_path)], cwd=ROOT, capture_output=True, text=True); assert r.returncode != 0 and "not approved" in r.stderr
    r = subprocess.run(["bash", "hpc/submit_production.sh"], cwd=ROOT, capture_output=True, text=True); assert r.returncode != 0 and "REFUSED" in r.stdout

def test_slurm_scripts_parse():
    for f in (ROOT/"hpc").glob("*.s*"): assert subprocess.run(["bash", "-n", str(f)]).returncode == 0, f

def test_conditions_share_one_protein():
    f = [ROOT/f"structures/{c}_dry.cif" for c in CFG["conditions"]]
    if not all(p.exists() for p in f): pytest.skip("structures not built")
    ref = None
    for p in f:
        top, pos = load_cif(p); i = [a.index for a in top.atoms() if a.residue.chain.id in "ABCDEF"]; x = pos.value_in_unit(u.angstrom)[i]; ref = x if ref is None else ref; assert x.shape == ref.shape and np.abs(x-ref).max() < 2e-3

def test_metrics_reproduce_static_model():
    """metrics.py on one static frame must give the ring geometry measured independently with PLIP definitions (analysis/validation)."""
    import gemmi
    if not (ROOT/"structures/GTP_relaxed.cif").exists(): pytest.skip("structures not built")
    top, x = M.load(ROOT/"structures/GTP_relaxed.cif"); m = M.site_metrics(x, M.Sites(top, x[0]))
    d1, d2 = m["F621_base_dist"][0], m["F628_base_dist"][0]; assert len(d1) == 6 and 3.2 < np.median(d1) < 4.3 and 5.0 < np.median(d2) < 7.0
    assert (m["F621_base_angle"][0] < 35).all() and (m["K421_phos"][0] < 3.5).all() and (m["Mg_coordination"][0] >= 5).all()

def test_analysis_recovers_known_values(tmp_path):
    """30_analyze on the relaxed structure plus small Gaussian noise (TEST DATA in a temporary folder; the expected values are known)."""
    src = ROOT/"structures/GTP_relaxed.cif"
    if not src.exists(): pytest.skip("structures not built")
    from openmm.app import XTCReporter; from mdtraj.formats import XTCTrajectoryFile; import pandas as pd
    top, x0 = M.load(src); rng = np.random.default_rng(0); n = 60; sig = .02; env = {**os.environ, "TWINKLE_SIM": str(tmp_path), "TWINKLE_OUT": str(tmp_path/"out")}
    for rep in (1, 2):
        d = tmp_path/"GTP"/f"rep{rep}"; d.mkdir(parents=True); (tmp_path/"GTP/system.cif").exists() or (tmp_path/"GTP/system.cif").symlink_to(src); x = x0+rng.normal(0, sig, (200+n, *x0.shape[1:])).astype("f4")
        with XTCTrajectoryFile(str(d/"production_0000.xtc"), "w") as f: f.write(x, time=np.arange(len(x))*100.)
    q = [subprocess.Popen([PY, "scripts/30_analyze.py", "replica", "GTP", str(r)], cwd=ROOT, env=env, stderr=subprocess.PIPE, text=True) for r in (1, 2)]
    for p in q: e = p.communicate()[1]; assert p.returncode == 0, e[-1500:]
    z = np.load(tmp_path/"out/GTP_1.npz"); assert z["core_xyz"].shape[0] == n and abs(np.median(z["rmsf"])/(sig*10*3**.5)-1) < .05      # RMSF of isotropic noise = sigma*sqrt(3)
    c = z["dccm"]; assert abs(c[~np.eye(len(c), dtype=bool)]).mean() < .15 and np.allclose(np.diag(c), 1, atol=1e-4)
    m = pd.read_csv(tmp_path/"out/GTP_1_metrics.csv"); ref = M.site_metrics(x0, M.Sites(top, x0[0])); a = m[m.metric == "F621_base_dist"].sort_values("site")["mean"].values; assert np.abs(a-ref["F621_base_dist"][0]).max() < .1
    r = subprocess.run([PY, "scripts/30_analyze.py", "pool"], cwd=ROOT, env=env, capture_output=True, text=True); assert r.returncode == 0, r.stderr[-1500:]
    s = pd.read_csv(tmp_path/"out/summary.csv"); assert (s["count"] == 2).all()

def test_figures_and_movies_refuse_without_production():
    for f in ("40_md_figures.py", "50_md_movies.py"):
        r = subprocess.run([PY, f"scripts/{f}"], cwd=ROOT, capture_output=True, text=True); assert r.returncode != 0 and "production" in r.stderr
