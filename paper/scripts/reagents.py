#!/usr/bin/env python3
"""Reagent table for the supplement, from the laboratory chemical inventory. Nothing is invented: a reagent the
inventory does not list is reported as missing, and lot numbers are absent from the export, so the table has none."""
import pandas as pd, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
INV = ROOT/"inputs/lab/chemical_inventory_2026-12-25.csv"
# paper name -> exact inventory "Chemical Name", in the order the Methods introduce them
USED = [("CircleGrow broth", None), ("D-glucose", "Glucose"), ("IPTG", None), ("Lysozyme", None),
        ("Ammonium sulfate", "Ammonium sulfate"), ("Tris base", "Tris base"), ("Sodium chloride", "Sodium chloride"),
        ("Imidazole", "Imidazole"), ("Glycerol", "Glycerol"), ("Dithiothreitol", "Dithiothreitol"),
        ("ULP1 protease", None), ("Hydroxyapatite", None), ("Heparin–agarose", "Heparin-Agarose aqueous ethanol suspension"),
        ("Bradford reagent", "Bradford reagent"), ("Acrylamide", "Acrylamide"),
        ("N,N′-methylenebisacrylamide", "N,N'-Methylenebisacrylamide"), ("Sodium dodecyl sulfate", "Sodium dodecyl sulfate"),
        ("Coomassie Brilliant Blue R", "Coomassie Brilliant Blue R"),
        ("Potassium glutamate", "Glutamic acid, monopotassium salt, monohydrate, L-"),
        ("Bovine serum albumin", "Bovine serum albumin, fraction V"), ("Magnesium chloride", "Magnesium chloride"),
        ("EDTA (disodium salt)", "EDTA, disodium salt"), ("Malachite green oxalate", "Malachite Green oxalate salt"),
        ("Ammonium molybdate tetrahydrate", "Ammonium molybdate(VI), tetrahydrate"),
        ("ATP, GTP, UTP, CTP, dATP, dGTP, dCTP, TTP", None)]
def table():
    d = pd.read_csv(INV); rows, missing = [], []
    for paper_name, inv_name in USED:
        if inv_name is None: missing.append(paper_name); continue
        h = d[d["Chemical Name"] == inv_name]
        if h.empty: missing.append(paper_name); continue
        cas = sorted({str(c) for c in h["CAS Number"].dropna()})
        sup = sorted({str(m).strip() for m in h["Manufacturer"].dropna()})
        rows.append(dict(reagent=paper_name, inventory_name=inv_name if inv_name.lower() != paper_name.lower() else "",
                         cas=cas[0] if cas else "", supplier="; ".join(sup), containers=len(h)))
    return pd.DataFrame(rows), missing
if __name__ == "__main__":
    t, missing = table(); out = ROOT/"paper/data/reagents.csv"; t.to_csv(out, index=False)
    print(out, len(t), "reagents matched"); print("not in the inventory:", "; ".join(missing))
