#!/usr/bin/env python3
"""manifest.yaml: every input and generated file with size, SHA-256 and the script that made it. Inputs are compared with the last manifest; a change stops the script."""
import hashlib, sys, yaml; from pathlib import Path
R = Path(__file__).resolve().parents[1]; M = R/"manifest.yaml"; old = yaml.safe_load(open(M)) if M.exists() else {}
MAKER = {"analysis/validation": "scripts/01-05", "parameters": "scripts/ff.py, 09_protonation_box.py", "structures": "scripts/10_prepare_structures.py, 11_solvate.py", "simulations": "scripts/11_solvate.py, 12_run.py", "figures/pocket": "scripts/20-23", "paper/figures": "paper/scripts", "paper/manuscript": "paper/scripts/build_*.py", "paper/split": "paper/scripts/build_split.py", "paper/data": "paper/scripts/refit.py", "reports": "written report", "talk": "talk/build_talk.py", "variants": "scripts/70-79"}
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
def scan(d): return {str(p.relative_to(R)): dict(bytes=p.stat().st_size, sha256=sha(p)) for p in sorted((R/d).rglob("*")) if p.is_file() and "__pycache__" not in p.parts and p.name[0] != "."}
new = {"inputs": scan("inputs")}; bad = [k for k, v in (old.get("inputs") or {}).items() if new["inputs"].get(k) != v]
if bad: sys.exit(f"INPUT FILES CHANGED since the last manifest: {bad[:5]}")
new["outputs"] = {d: dict(made_by=m, files=scan(d)) for d, m in MAKER.items() if (R/d).exists()}; yaml.safe_dump(new, open(M, "w"), sort_keys=False); print(len(new["inputs"]), "inputs unchanged;", sum(len(v["files"]) for v in new["outputs"].values()), "outputs")
