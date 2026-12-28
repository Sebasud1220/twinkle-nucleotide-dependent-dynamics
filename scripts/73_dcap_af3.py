#!/usr/bin/env python3
"""Δcap AlphaFold3 hexamers (6 UTP + 6 Mg; 6 GTP + 6 Mg) measured against the wild-type predictions.

The construct deletes human 622-632 (NKNSLTFSIPP), one residue more than the manuscript's cap definition (623-632),
so F628, K623 and P631/P632 are all gone and 621 is joined straight to 633. These are predictions, not structures:
every number here is a property of a model, and the report says so.

  confidence  ranking scores, chain-pair ipTM, pLDDT by region and across the new junction
  geometry    subunit-to-subunit rotation, rise, the ring size each interface would close at, ring closure
  sites       nucleotide pocket: the contacts the cap made in WT, what remains, and how exposed the NTP is
  interface   buried surface per neighbour pair, by region
  rmsd        motor and hexamer core deviation from the matched wild-type prediction
Writes analysis/variants/dcap_*.csv. Idempotent: finished outputs are skipped unless --force.
"""
from common import *
import pandas as pd
import mdtraj as md, gemmi, json, argparse, itertools, collections, importlib
_v = importlib.import_module("70_variants"); kabsch, screw = _v.kabsch, _v.screw   # same superposition and screw decomposition as the other variants

OUT = ROOT/"analysis/variants"; OUT.mkdir(parents=True, exist_ok=True)
DEL = (622, 632)                                            # what this construct removes, human numbering
JOBS = {                                                    # label -> (directory, file stem, residues deleted)
    "Δcap UTP":  ("dcap_6utp_6mg", "fold_diff_6utp_6mg", True),
    "Δcap GTP":  ("dcap_6gtp_6mg", "fold_diff_6gtp_6mg_1", True),
    "WT UTP+fork": ("wt_6utp_6mg_fork", "fold_wt_6utp_6mg_fork", False),
    "WT GTP":    ("wt_6gtp_6mg", "fold_wt_6gtp_6mg", False),
    "WT CTP":    ("wt_6ctp_6mg", "fold_wt_6ctp_6mg", False)}
PAIRS = [("Δcap GTP", "WT GTP"), ("Δcap UTP", "WT UTP+fork"),
         ("WT GTP", "WT GTP"), ("WT CTP", "WT GTP")]    # the last two are the baseline: how far apart two predictions of the same protein sit
NTPS = ("UTP", "GTP", "CTP", "ATP", "DGT")
def done(p, force): return p.exists() and not force
def path(lab, i): d, s, _ = JOBS[lab]; return ROOT/f"inputs/af3/{d}/{s}_model_{i}.cif"
def conf_path(lab, i): d, s, _ = JOBS[lab]; return ROOT/f"inputs/af3/{d}/{s}_summary_confidences_{i}.json"
def hnum(lab):
    """AF3 label_seq_id -> human residue number, allowing for the internal deletion"""
    cut = DEL[0]-AF3_OFFSET                                 # last seqid before the deleted block
    return (lambda s: s+AF3_OFFSET if s < cut else s+AF3_OFFSET+(DEL[1]-DEL[0]+1)) if JOBS[lab][2] else (lambda s: s+AF3_OFFSET)

class Model:
    """one predicted hexamer, in human numbering"""
    def __init__(s, lab, i):
        s.lab, s.i, s.h = lab, i, hnum(lab); s.t = md.load(path(lab, i))
        s.prot = [c.chain_id for c in s.t.top.chains if sum(1 for r in c.residues if r.name not in NTPS+("MG", "HOH")) > 100]
        s.ca = {}
        for a in s.t.top.atoms:
            if a.name == "CA" and a.residue.chain.chain_id in s.prot: s.ca.setdefault(a.residue.chain.chain_id, {})[s.h(a.residue.resSeq)] = a.index
        s.at = {(a.residue.chain.chain_id, s.h(a.residue.resSeq), a.name): a.index for a in s.t.top.atoms if a.residue.chain.chain_id in s.prot}
        s.x = s.t.xyz[0]*10                                  # A
        s.ntp = [r for r in s.t.top.residues if r.name in NTPS]
        s.nb = {c: min((d for d in s.prot if d != c), key=lambda d: np.linalg.norm(s.x[s.at[(d, ARG_FINGER, "CZ")]]-s.x[s.at[(c, 421, "NZ")]])) for c in s.prot}
    def seq1(s):
        g = gemmi.read_structure(str(path(s.lab, s.i))); one = lambda r: gemmi.find_tabulated_residue(r.name).one_letter_code.upper()
        return "".join(one(r) for r in g[0][0] if r.find_atom("CA", "*"))

def ring_order(nb):
    """chains in ring order, following each subunit's own trans partner"""
    c = next(iter(nb)); out = [c]
    while nb[c] not in out: c = nb[c]; out.append(c)
    return out

def cycle(nb):
    """how many subunits the nearest-neighbour map walks through before repeating"""
    c0 = next(iter(nb)); seen = [c0]; c = nb[c0]
    while c not in seen and len(seen) < 12: seen.append(c); c = nb[c]
    return len(seen) if c == c0 else 0

def confidence(force=False):
    p = OUT/"dcap_confidence.csv"
    if done(p, force): return print(f"skip {p.name}")
    rows = []
    for lab in JOBS:
        h = hnum(lab)
        for i in range(5):
            if not conf_path(lab, i).exists(): continue
            d = json.load(open(conf_path(lab, i))); cp = np.array(d["chain_pair_iptm"], float)
            g = gemmi.read_structure(str(path(lab, i))); ch = [c for c in g[0] if sum(1 for r in c if r.find_atom("CA", "*")) > 100]
            pl = collections.defaultdict(list)
            for c in ch:
                for r in c:
                    a = r.find_atom("CA", "*")
                    if a is None: continue
                    n = h(r.seqid.num); pl[next((k for k, (lo, hi) in REGIONS.items() if lo <= n <= hi), "other")].append(a.b_iso)
                    if abs(n-DEL[0]) <= 8 or abs(n-(DEL[1]+1)) <= 8: pl["junction"].append(a.b_iso)
            n = len(ch); off = cp[:n, :n][~np.eye(n, dtype=bool)]
            rows.append(dict(job=lab, model=i, ranking_score=d["ranking_score"], ptm=d["ptm"], iptm=d["iptm"],
                             fraction_disordered=d["fraction_disordered"], has_clash=d["has_clash"],
                             protein_pair_iptm_mean=round(float(off.mean()), 3), protein_pair_iptm_min=round(float(off.min()), 3),
                             plddt_mean=round(float(np.mean(sum(pl.values(), []))), 1),
                             **{f"plddt_{k}": round(float(np.mean(v)), 1) for k, v in pl.items() if v}))
    pd.DataFrame(rows).to_csv(p, index=False); print(f"wrote {p.name}")

def geometry(force=False):
    p = OUT/"dcap_geometry.csv"
    if done(p, force): return print(f"skip {p.name}")
    rows = []
    for lab in JOBS:
        for i in range(5):
            if not path(lab, i).exists(): continue
            m = Model(lab, i)
            for c in m.prot:
                d = m.nb[c]; common = sorted(set(m.ca[c]) & set(m.ca[d]) & set(CORE))
                P, Q = m.x[[m.ca[c][r] for r in common]], m.x[[m.ca[d][r] for r in common]]
                R, tv = kabsch(P, Q); ang, ax, rise = screw(R, tv)
                rows.append(dict(job=lab, model=i, pair=f"{c}->{d}", rotation_deg=round(ang, 1), rise_A=round(abs(rise), 2),
                                 ring_size_if_closed=round(360/ang, 2) if ang > 1 else None,
                                 superposition_rmsd_A=round(float(np.sqrt((((P@R.T+tv)-Q)**2).sum(1).mean())), 2),
                                 ring_cycle=cycle(m.nb)))
    pd.DataFrame(rows).to_csv(p, index=False); print(f"wrote {p.name}")

def sites(force=False):
    p = OUT/"dcap_sites.csv"
    if done(p, force): return print(f"skip {p.name}")
    probe = {"K421_NZ-phosphate": (("K", 421, ("NZ",)), "phos"), "E445-PG": (("E", 445, ("OE1", "OE2")), "PG"),
             "D516-Mg": (("D", 516, ("OD1", "OD2")), "MG"), "H558-gamma": (("H", 558, ("ND1", "NE2")), "gamma"),
             "R601-base": (("R", 601, ("NE", "NH1", "NH2")), "base"), "F621-base": (("F", 621, ("CG", "CD1", "CE1", "CZ", "CE2", "CD2")), "base"),
             "F628-base": (("F", 628, ("CG", "CD1", "CE1", "CZ", "CE2", "CD2")), "base")}
    trans = {"R609t-gamma": (("R", 609, ("NE", "NH1", "NH2")), "gamma"), "K607t-gamma": (("K", 607, ("NZ",)), "gamma"),
             "D613t-K623": (("D", 613, ("OD1", "OD2")), None)}
    rows = []
    for lab in JOBS:
        for i in range(5):
            if not path(lab, i).exists(): continue
            m = Model(lab, i); sasa = md.shrake_rupley(m.t, mode="residue")[0]*100
            ridx = {r.index: k for k, r in enumerate(m.t.top.residues)}
            for lig in m.ntp:
                a = {at.name: at.index for at in lig.atoms}
                cis = min(m.prot, key=lambda c: np.linalg.norm(m.x[a["PB"]]-m.x[m.at[(c, 421, "NZ")]])); tr = m.nb[cis]
                grp = {"phos": [v for k, v in a.items() if k[0] in "PO" and (k[0] == "P" or k[-1] in "ABG")],
                       "gamma": [a[k] for k in ("O1G", "O2G", "O3G") if k in a], "PG": [a["PG"]] if "PG" in a else [],
                       "base": [v for k, v in a.items() if "'" not in k and k[0] in "NOC" and k[-1] not in "ABG" and k[0] != "H"]}
                mg = [at.index for at in m.t.top.atoms if at.residue.name == "MG"]
                grp["MG"] = [min(mg, key=lambda q: np.linalg.norm(m.x[q]-m.x[a["PG"]]))] if mg else []
                row = dict(job=lab, model=i, ligand=lig.name, cis=cis, trans=tr)
                for nme, ((_, num, names), g) in {**probe, **{k: v for k, v in trans.items() if v[1]}}.items():
                    ch = tr if nme.endswith("t-gamma") else cis
                    A = [m.at[(ch, num, k)] for k in names if (ch, num, k) in m.at]; B = grp.get(g, [])
                    row[nme] = round(float(np.linalg.norm(m.x[A][:, None]-m.x[B][None], axis=2).min()), 2) if A and B else np.nan
                nz = [m.at[(cis, 623, k)] for k in ("NZ",) if (cis, 623, "NZ") in m.at]
                od = [m.at[(tr, 613, k)] for k in ("OD1", "OD2") if (tr, 613, k) in m.at]
                row["K623-D613t"] = round(float(np.linalg.norm(m.x[nz][:, None]-m.x[od][None], axis=2).min()), 2) if nz and od else np.nan
                lone = md.shrake_rupley(m.t.atom_slice(sorted(a.values())), mode="residue")[0][0]*100
                row["ntp_sasa_A2"] = round(float(sasa[ridx[lig.index]]), 1); row["ntp_sasa_free_A2"] = round(float(lone), 1)
                row["ntp_exposed_pct"] = round(100*row["ntp_sasa_A2"]/lone, 1)
                near = md.compute_neighbors(m.t, 0.40, sorted(a.values()), haystack_indices=[at.index for at in m.t.top.atoms if at.residue.chain.chain_id in m.prot and at.element.symbol != "H"])[0]
                res = {(m.t.top.atom(q).residue.chain.chain_id, m.h(m.t.top.atom(q).residue.resSeq)) for q in near}
                row["contact_residues"] = len(res); row["contact_residues_cis"] = sum(1 for c, _ in res if c == cis)
                row["contact_residues_trans"] = sum(1 for c, _ in res if c == tr)
                rows.append(row)
    pd.DataFrame(rows).to_csv(p, index=False); print(f"wrote {p.name}")

def contacts(force=False):
    """which residues touch the nucleotide, over all 30 sites of each job: what the cap contributed, and what sits there without it"""
    p = OUT/"dcap_pocket_contacts.csv"
    if done(p, force): return print(f"skip {p.name}")
    cnt = collections.Counter(); tot = collections.Counter()
    for lab in JOBS:
        for i in range(5):
            if not path(lab, i).exists(): continue
            m = Model(lab, i); hv = [a.index for a in m.t.top.atoms if a.residue.chain.chain_id in m.prot and a.element.symbol != "H"]
            for lig in m.ntp:
                a = {at.name: at.index for at in lig.atoms if at.element.symbol != "H"}
                cis = min(m.prot, key=lambda c: np.linalg.norm(m.x[a["PB"]]-m.x[m.at[(c, 421, "NZ")]])); tr = m.nb[cis]; tot[lab] += 1
                near = md.compute_neighbors(m.t, 0.40, sorted(a.values()), haystack_indices=hv)[0]
                for q in {(m.t.top.atom(k).residue.chain.chain_id, m.h(m.t.top.atom(k).residue.resSeq)) for k in near}:
                    if q[0] in (cis, tr): cnt[(lab, "cis" if q[0] == cis else "trans", q[1])] += 1
    rows = [dict(job=j, role=r, residue=n, region=next((k for k, (lo, hi) in REGIONS.items() if lo <= n <= hi), "other"),
                 sites=v, pct_of_sites=round(100*v/tot[j], 1)) for (j, r, n), v in sorted(cnt.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2]))]
    pd.DataFrame(rows).to_csv(p, index=False); print(f"wrote {p.name}")

def interface(force=False):
    p = OUT/"dcap_interface.csv"
    if done(p, force): return print(f"skip {p.name}")
    REG = {r: k for k, (a, b) in REGIONS.items() for r in range(a, b+1)}
    rows = []
    for lab in JOBS:
      for mi in range(5):
        m = Model(lab, mi); t = m.t.atom_slice([a.index for a in m.t.top.atoms if a.residue.chain.chain_id in m.prot and a.element.symbol != "H"])
        key = lambda sub: [(r.chain.chain_id, m.h(r.resSeq)) for r in sub.top.residues]
        for c in m.prot:
            d = m.nb[c]; sub = {k: t.atom_slice([a.index for a in t.top.atoms if a.residue.chain.chain_id in k]) for k in (c, d, c+d)}
            sa = {k: md.shrake_rupley(v, mode="residue")[0]*100 for k, v in sub.items()}
            alone = dict(zip(key(sub[c]), sa[c])); alone.update(dict(zip(key(sub[d]), sa[d]))); pair = dict(zip(key(sub[c+d]), sa[c+d]))
            bur = collections.Counter()
            for k, a in alone.items(): bur[(k[0], REG.get(k[1], "other"))] += max(0.0, a-pair[k])
            for ch, role in ((c, "cis"), (d, "trans")):
                for reg in list(REGIONS)+["other"]:
                    if bur[(ch, reg)] >= 1: rows.append(dict(job=lab, model=mi, interface=f"{c}-{d}", role=role, region=reg, buried_A2=round(bur[(ch, reg)], 1)))
    pd.DataFrame(rows).to_csv(p, index=False); print(f"wrote {p.name}")

def rmsd(force=False):
    p = OUT/"dcap_rmsd.csv"
    if done(p, force): return print(f"skip {p.name}")
    rows = []
    for a, b in PAIRS:
        for i in range(5):
            if not path(a, i).exists(): continue
            if a == b and i == 0: continue
            M, W = Model(a, i), Model(b, 0); om, ow = ring_order(M.nb), ring_order(W.nb)
            sub = []
            for c in M.prot:
                ks = sorted(set(M.ca[c]) & set(W.ca["A"]) & set(CORE)); P, Q = M.x[[M.ca[c][r] for r in ks]], W.x[[W.ca["A"][r] for r in ks]]
                R, tv = kabsch(P, Q); sub.append(float(np.sqrt((((P@R.T+tv)-Q)**2).sum(1).mean())))
            best = 9e9; ks = sorted(set(CORE) & set(M.ca[om[0]]) & set(W.ca[ow[0]]))
            Q = np.vstack([W.x[[W.ca[c][r] for r in ks]] for c in ow])
            for lst in (om, om[::-1]):                        # best cyclic registration, either way round the ring
                for sft in range(6):
                    order = lst[sft:]+lst[:sft]; P = np.vstack([M.x[[M.ca[c][r] for r in ks]] for c in order])
                    R, tv = kabsch(P, Q); best = min(best, float(np.sqrt((((P@R.T+tv)-Q)**2).sum(1).mean())))
            rows.append(dict(job=a, model=i, reference=b, motor_core_rmsd_A=round(float(np.mean(sub)), 2),
                             motor_core_rmsd_sd=round(float(np.std(sub)), 2), hexamer_core_rmsd_A=round(best, 2)))
    pd.DataFrame(rows).to_csv(p, index=False); print(f"wrote {p.name}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--force", action="store_true"); ap.add_argument("--only", default="")
    A = ap.parse_args(); steps = dict(confidence=confidence, geometry=geometry, sites=sites, contacts=contacts, interface=interface, rmsd=rmsd)
    for k, f in steps.items():
        if not A.only or k in A.only.split(","): f(force=A.force)
