#!/usr/bin/env python
"""Index data/ : checksum and shape of every file in the three tiers.

Writes data/catalogue/index.csv. Idempotent; skips unchanged files unless --force
(it compares each file's size and mtime against the existing index).

    /opt/mamba/envs/twinkle-md/bin/python scripts/15_data_index.py [--force]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = DATA / "catalogue" / "index.csv"
TIERS = ("raw", "processed", "plotting")
FIELDS = ["tier", "path", "bytes", "mtime", "sha256", "shape"]


def shape(p: Path) -> str:
    """Rows x columns for a table, sheet count for a workbook, else ''."""
    if p.suffix.lower() in (".csv", ".tsv"):
        sep = "\t" if p.suffix.lower() == ".tsv" else ","
        with p.open(newline="", encoding="utf-8", errors="replace") as fh:
            r = csv.reader(fh, delimiter=sep)
            try:
                head = next(r)
            except StopIteration:
                return "empty"
            return f"{sum(1 for _ in r)} rows x {len(head)} cols"
    if p.suffix.lower() == ".xlsx":
        # openpyxl lives in the system python, not the project env
        code = (
            "import sys,openpyxl;w=openpyxl.load_workbook(sys.argv[1],read_only=True);"
            "print('; '.join(w.sheetnames))"
        )
        try:
            r = subprocess.run(["python3", "-I", "-c", code, str(p)],
                               capture_output=True, text=True, timeout=120)
            return f"sheets: {r.stdout.strip()}" if r.returncode == 0 else ""
        except (OSError, subprocess.SubprocessError):
            return ""
    return ""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="re-hash every file")
    a = ap.parse_args()

    old = {}
    if OUT.exists() and not a.force:
        with OUT.open(newline="") as fh:
            old = {r["path"]: r for r in csv.DictReader(fh)}

    rows, fresh = [], 0
    for tier in TIERS:
        for p in sorted((DATA / tier).rglob("*")):
            if not p.is_file() or p.name == ".DS_Store":
                continue
            rel = p.relative_to(DATA).as_posix()
            st = p.stat()
            prev = old.get(rel)
            if prev and int(prev["bytes"]) == st.st_size and prev["mtime"] == f"{st.st_mtime:.0f}":
                rows.append(prev)
                continue
            rows.append(dict(tier=tier, path=rel, bytes=st.st_size, mtime=f"{st.st_mtime:.0f}",
                             sha256=hashlib.sha256(p.read_bytes()).hexdigest(), shape=shape(p)))
            fresh += 1

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS)
        w.writeheader()
        w.writerows(rows)

    dupes = {}
    for r in rows:
        dupes.setdefault(r["sha256"], []).append(r["path"])
    same = [v for v in dupes.values() if len(v) > 1]
    print(f"{len(rows)} files indexed ({fresh} read this run), "
          f"{sum(int(r['bytes']) for r in rows)/1048576:.1f} MB")
    for v in same:
        print("  identical bytes: " + ", ".join(v))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
