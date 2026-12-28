#!/usr/bin/env python3
"""One source of truth for the supplementary numbering after the December 2026 clean-up.
Figures: six redundant panels dropped, the rest numbered in the order they appear. Tables: the a/b split retired."""
CUT_FIG = {12, 13, 18, 23, 24, 31}      # S12/S13 exploratory (Tables S4/S6 hold the numbers), S18 superseded by S29,
                                        # S23/S24 re-plots of Figure 2, S31 re-plots of Figure 6
FIG = {1: 1, 2: 2, 3: 3, 4: 4, 5: 5, 6: 6, 7: 7, 8: 8, 21: 9, 22: 10, 9: 11, 10: 12, 25: 13, 26: 14, 27: 15, 28: 16,
       11: 17, 29: 18, 20: 19, 30: 20, 14: 21, 15: 22, 16: 23, 17: 24, 19: 25, 32: 26, 33: 27, 34: 28, 35: 29}
TAB = {"1": "1", "2a": "2", "2b": "3", "3": "4", "4": "5", "5": "6", "6": "7", "7": "8", "8": "9", "9": "10",
       "10": "11", "11": "12", "12": "13"}            # 13 = models compared, 14 = reagents (both new numbers)
N_FIG, N_TAB = 29, 14
assert sorted(FIG.values()) == list(range(1, N_FIG+1)) and not (set(FIG) & CUT_FIG)


# new number -> (file stem(s) in paper/figures/supp/btext, deliverable name). S1 is the gel photograph inside the document.
FILES = {2: (["FigS02_trap"], "FigS2_trap_titration"), 3: (["FigS03"], "FigS3_unwinding_time_courses"),
         4: (["FigS04"], "FigS4_phosphate_standard"), 5: (["FigS05"], "FigS5_hydrolysis_vs_unwinding"),
         6: (["FigS06_binding_assay"], "FigS6_binding_assay"), 7: (["FigS07"], "FigS7_fork_series"),
         8: (["FigS08"], "FigS8_protein_titration_rates"), 9: (["FigS21"], "FigS9_protein_titration_endpoints"),
         10: (["FigS22"], "FigS10_rates_vs_UTP"), 11: (["FigS09_mass_photometry_assay"], "FigS11_mass_photometry_assay"),
         12: (["FigS10"], "FigS12_apo_distributions"), 13: (["Supp_Apo_25"], "FigS13_apo_replicates_25nM"),
         14: (["Supp_Apo_50"], "FigS14_apo_replicates_50nM"), 15: (["Supp_Apo_100"], "FigS15_apo_replicates_100nM"),
         16: (["Supp_Apo_200"], "FigS16_apo_replicates_200nM"), 17: (["FigS11"], "FigS17_DNA_and_UTP"),
         18: (["Supp_Ligand_50"], "FigS18_ligand_replicates_50nM"), 19: (["FigS20_ligands"], "FigS19_mass_with_without_UTP"),
         20: (["Supp_Ligand_100"], "FigS20_ligand_replicates_100nM"), 21: (["FigS14_ligands"], "FigS21_ligand_conditioned"),
         22: (["FigS15_alanine"], "FigS22_alanine_panel"), 23: (["FigS16_profile"], "FigS23_aromatic_sites"),
         24: (["FigS17_distance", "FigS17_conservation"], "FigS24_cap_conservation"),
         25: (["FigS19"], "FigS25_usage_indices"), 26: (["Supp_fit_comparison"], "FigS26_model_comparison"),
         27: (["Fig_pocket_nucleotides"], "FigS27_pocket_nucleotides"), 28: (["Fig_cap_residue_roles"], "FigS28_proline_contacts"),
         29: (["Supp_pocket_contacts"], "FigS29_contacts_and_geometry")}
assert sorted(FILES) == list(range(2, N_FIG+1))

import re
from redline import qn
TOK = re.compile(r"\bS(\d+)(?!\d)"); KIND = re.compile(r"\b(Figures?|Tables?)\b")
def newtok(text, m):
    """(end offset, replacement) for one S token, by the nearest Figure/Table word before it"""
    kw = None
    for k in KIND.finditer(text[:m.start()]): kw = k.group(1)
    if kw is None: return None
    n, end = m.group(1), m.end()
    if kw.startswith("T"):
        if text[end:end+1] in ("a", "b"): n, end = n+text[end], end+1
        v = TAB.get(n)
    else:
        v = str(FIG[int(n)]) if int(n) in FIG else None
    return (end, "S"+v) if v and v != n else None
def renum(R, p):
    runs = [r for r in p.findall(qn("w:r")) if r.findall(qn("w:t"))]
    text = "".join(t.text or "" for r in runs for t in r.findall(qn("w:t")))
    reps = [(m.start(), *nt) for m in TOK.finditer(text) if (nt := newtok(text, m))]
    if not reps: return 0, 0
    pos, done = 0, 0
    for r in runs:
        rt = "".join(t.text or "" for t in r.findall(qn("w:t"))); a, b = pos, pos+len(rt); pos = b
        inside = [(s-a, e-a, w) for s, e, w in reps if s >= a and e <= b]
        if not inside: continue
        parts, last = [], 0
        for s, e, w in inside: parts += [(rt[last:s], None), (rt[s:e], w)]; last = e
        parts.append((rt[last:], None)); anchor = r
        for old, new in parts:
            if new is None:
                if old: nr = R._run(r, old); anchor.addnext(nr); anchor = nr
            else:
                dr = R._run(r, old); anchor.addnext(dr); anchor = R._dele(dr)
                mk = R.mark("w:ins"); anchor.addnext(mk); mk.append(R._run(r, new)); anchor = mk
                R.log.append(("renumber", old, new)); done += 1
        r.getparent().remove(r)
    return len(reps), done

def apply(R):
    """rewrite every S reference in the live text of R; inserted text must already carry the new numbers"""
    want = did = 0
    for p in list(R.body.iter(qn("w:p"))):
        w, d = renum(R, p); want += w; did += d
    assert want == did, f"{want-did} S references span runs and were not renumbered"
    return did
