#!/usr/bin/env python
"""Nucleotide-pocket readouts for TWINKLE hexamer trajectories.

Residues are located by sequence motif, so the script works whatever numbering
the prepared topology carries. UniProt Q96RR1 positions used:
  Walker A GPTGSGKTT 415-423 (K421, T422), Walker B VIIDNL 513-518 (D516),
  base-contacting R601, trans arginine R609, aromatic pair F621 (Phi1) / F628 (Phi2), K623.

For every nucleotide site and frame it reports Mg first-shell composition,
Walker A lysine and trans-arginine contacts to the phosphates, Walker B
carboxylate to Mg, Phi1/Phi2 geometry relative to the base, K623 interchain
contact and the nucleotide pose drift. Global readouts: hexamer and per-chain
C-alpha RMSD, radius of gyration and per-residue RMSF.
"""
import argparse, json, re
from pathlib import Path
import numpy as np
import pandas as pd
import mdtraj as md

ANCHOR = ('GPTGSGKTT', 415)
SITES = {'K421': 'K', 'T422': 'T', 'D516': 'D', 'R601': 'R', 'R609': 'R', 'F621': 'F', 'K623': 'K', 'F628': 'F'}
RING = ['CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ']
PURINE = ['N9', 'C8', 'N7', 'C5', 'C6', 'N1', 'C2', 'N3', 'C4']
PYRIMIDINE = ['N1', 'C2', 'N3', 'C4', 'C5', 'C6']
NONBRIDGE = re.compile(r"^O[1-3][ABG]$")
WATER = {'HOH', 'WAT', 'TIP3', 'SOL', 'T3P', 'TIP3P'}
COORD_CUT = 0.25  # nm, Mg first shell


def chain_sequences(top):
    out = {}
    for ch in top.chains:
        res = [r for r in ch.residues if r.is_protein]
        if len(res) > 100:
            out[ch.index] = (res, ''.join(r.code or 'X' for r in res))
    return out


def locate(top):
    chains = chain_sequences(top)
    if len(chains) != 6:
        raise SystemExit(f'Expected 6 protein chains, found {len(chains)}')
    table = {}
    for ci, (res, seq) in chains.items():
        hit = seq.find(ANCHOR[0])
        if hit < 0:
            raise SystemExit(f'Walker A motif not found in chain {ci}')
        offset = hit - ANCHOR[1]
        table[ci] = {}
        for name, aa in SITES.items():
            pos = int(name[1:])
            r = res[pos + offset]
            if r.code != aa:
                raise SystemExit(f'Chain {ci}: expected {aa} at UniProt {pos}, found {r.name}{r.resSeq}')
            table[ci][name] = r
        table[ci]['_first_uniprot'] = 0 - offset  # UniProt number of first modelled residue
        table[ci]['_residues'] = res
    return table


def atoms(res, names):
    return [a.index for a in res.atoms if a.name in names]


def centroid(xyz, idx):
    return xyz[:, idx, :].mean(axis=1)


def plane_normal(xyz, idx):
    pts = xyz[:, idx, :]
    pts = pts - pts.mean(axis=1, keepdims=True)
    normals = []
    for frame in pts:
        _, _, vt = np.linalg.svd(frame, full_matrices=False)
        normals.append(vt[-1])
    return np.array(normals)


def angle_deg(n1, n2):
    c = np.abs(np.sum(n1 * n2, axis=1)) / (np.linalg.norm(n1, axis=1) * np.linalg.norm(n2, axis=1))
    return np.degrees(np.arccos(np.clip(c, 0, 1)))


def mindist(xyz, a, b):
    d = np.linalg.norm(xyz[:, a, None, :] - xyz[:, None, b, :], axis=-1)
    return d.reshape(len(xyz), -1).min(axis=1)


def build_sites(top, xyz0, table):
    nucs = [r for r in top.residues if any(a.name == 'PG' for a in r.atoms) and not r.is_protein]
    mgs = [a.index for a in top.atoms if a.element is not None and a.element.symbol == 'Mg']
    if len(nucs) != 6:
        raise SystemExit(f'Expected 6 nucleotides, found {len(nucs)}')
    sites = []
    for n in nucs:
        names = {a.name for a in n.atoms}
        base_names = PURINE if 'N9' in names else PYRIMIDINE
        info = {'nucleotide': f'{n.name}:{n.chain.index}', 'resname': n.name}
        info['pg'] = atoms(n, {'PG'})
        info['gamma_O'] = [a.index for a in n.atoms if NONBRIDGE.match(a.name) and a.name.endswith('G')]
        info['beta_gamma_O'] = [a.index for a in n.atoms if NONBRIDGE.match(a.name) and a.name[-1] in 'BG' and a.name not in ('O3B',)]
        info['phos_O'] = [a.index for a in n.atoms if NONBRIDGE.match(a.name) and a.name not in ('O3A', 'O3B')]
        info['base'] = atoms(n, set(base_names))
        info['heavy'] = [a.index for a in n.atoms if a.element.symbol != 'H']
        info['base_heavy'] = [a.index for a in n.atoms if a.element.symbol != 'H' and "'" not in a.name and not a.name.startswith('P') and not NONBRIDGE.match(a.name)]
        pg = xyz0[info['pg'][0]]
        # cis chain: Walker A lysine closest to the gamma phosphate
        cis = min(table, key=lambda c: np.linalg.norm(xyz0[atoms(table[c]['K421'], {'NZ'})[0]] - pg))
        others = [c for c in table if c != cis]
        trans = min(others, key=lambda c: np.linalg.norm(xyz0[atoms(table[c]['R609'], {'CZ'})[0]] - pg))
        info['cis_chain'], info['trans_chain'] = cis, trans
        mg = min(mgs, key=lambda m: np.linalg.norm(xyz0[m] - pg))
        info['mg'] = mg
        base_c = xyz0[info['base']].mean(axis=0)
        # which chain's aromatic pair faces this nucleotide
        def arom_dist(c):
            return np.linalg.norm(xyz0[atoms(table[c]['F621'], set(RING))].mean(axis=0) - base_c)
        info['arom_chain'] = min((cis, trans), key=arom_dist)
        def r601_dist(c):
            return np.linalg.norm(xyz0[atoms(table[c]['R601'], {'CZ'})[0]] - base_c)
        info['r601_chain'] = min(table, key=r601_dist)
        sites.append(info)
    return sites


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--top', required=True, help='PDB/CIF topology matching the trajectory atoms')
    ap.add_argument('--traj', nargs='+', required=True, help='trajectory files in time order (DCD/XTC/H5)')
    ap.add_argument('--labels', nargs='+', help='stage label per trajectory file')
    ap.add_argument('--dt-ps', nargs='+', type=float, help='time between saved frames per trajectory file (ps)')
    ap.add_argument('--condition', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--chunk', type=int, default=25)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    labels = a.labels or [Path(t).stem for t in a.traj]
    dts = a.dt_ps or [1.0] * len(a.traj)

    top = md.load_topology(a.top)
    table = locate(top)
    water_O = np.array([at.index for at in top.atoms if at.residue.name in WATER and at.element.symbol == 'O'])
    prot_O = np.array([at.index for at in top.atoms if at.residue.is_protein and at.element.symbol == 'O'])
    ca = top.select('protein and name CA')
    first = md.load_frame(a.traj[0], 0, top=top)
    sites = build_sites(top, first.xyz[0], table)
    pocket_ca = {}
    for s in sites:
        s['other_heavy'] = [at.index for ci in table if ci != s['arom_chain'] for r in table[ci]['_residues'] for at in r.atoms if at.element.symbol != 'H']
        near = md.compute_neighbors(first, 0.8, s['heavy'], haystack_indices=ca)[0]
        pocket_ca[s['nucleotide']] = near
    ref = first

    site_rows, glob_rows, prod_frames = [], [], []
    t_offset = 0.0
    for traj_file, label, dt in zip(a.traj, labels, dts):
        nframes_stage = 0
        chunks = md.iterload(traj_file, top=top, chunk=a.chunk) if traj_file.endswith(('.dcd', '.xtc', '.h5', '.nc')) else [md.load(traj_file, top=top)]
        for chunk in chunks:
            xyz = chunk.xyz
            n = len(xyz)
            times = t_offset + (nframes_stage + np.arange(n)) * dt
            nframes_stage += n
            # global
            rmsd_all = md.rmsd(chunk, ref, atom_indices=ca) * 10
            rg = md.compute_rg(chunk.atom_slice(ca)) * 10
            per_chain = {}
            for ci in table:
                sel = [r.atom('CA').index for r in table[ci]['_residues']]
                per_chain[ci] = md.rmsd(chunk, ref, atom_indices=sel) * 10
            for i in range(n):
                row = {'condition': a.condition, 'stage': label, 'time_ps': times[i], 'hexamer_CA_RMSD_A': rmsd_all[i], 'Rg_A': rg[i]}
                row.update({f'chain{ci}_CA_RMSD_A': per_chain[ci][i] for ci in table})
                glob_rows.append(row)
            if label.lower().startswith('prod'):
                prod_frames.append(chunk.atom_slice(ca))
            # per site
            for k, s in enumerate(sites):
                cis, trans, arom = table[s['cis_chain']], table[s['trans_chain']], table[s['arom_chain']]
                mg = [s['mg']]
                d_phos = np.linalg.norm(xyz[:, s['phos_O'], :] - xyz[:, mg, :], axis=-1)
                n_phos = (d_phos < COORD_CUT).sum(axis=1)
                n_wat = (np.linalg.norm(xyz[:, water_O, :] - xyz[:, mg, :], axis=-1) < COORD_CUT).sum(axis=1) if len(water_O) else np.full(n, np.nan)
                n_prot = (np.linalg.norm(xyz[:, prot_O, :] - xyz[:, mg, :], axis=-1) < COORD_CUT).sum(axis=1)
                base_c = centroid(xyz, s['base']); base_n = plane_normal(xyz, s['base'])
                f1 = atoms(arom['F621'], set(RING)); f2 = atoms(arom['F628'], set(RING))
                f1c, f2c = centroid(xyz, f1), centroid(xyz, f2)
                f1n, f2n = plane_normal(xyz, f1), plane_normal(xyz, f2)
                k623 = atoms(table[s['arom_chain']]['K623'], {'NZ'})
                # pose drift: superpose pocket C-alpha on the reference, then ligand RMSD without refit
                pc = pocket_ca[s['nucleotide']]
                sup = chunk.atom_slice(np.concatenate([pc, s['heavy']]))
                refsup = ref.atom_slice(np.concatenate([pc, s['heavy']]))
                sup.superpose(refsup, atom_indices=np.arange(len(pc)))
                lig = sup.xyz[:, len(pc):, :]; lig0 = refsup.xyz[0, len(pc):, :]
                pose = np.sqrt(((lig - lig0) ** 2).sum(-1).mean(-1)) * 10
                vals = {
                    'Mg_phosphateO_n': n_phos,
                    'Mg_water_n': n_wat,
                    'Mg_proteinO_n': n_prot,
                    'Mg_first_shell_n': n_phos + np.nan_to_num(n_wat) + n_prot,
                    'K421_NZ_to_betagammaO_A': mindist(xyz, atoms(cis['K421'], {'NZ'}), s['beta_gamma_O']) * 10,
                    'T422_OG1_to_Mg_A': mindist(xyz, atoms(cis['T422'], {'OG1'}), mg) * 10,
                    'D516_carboxylate_to_Mg_A': mindist(xyz, atoms(cis['D516'], {'OD1', 'OD2'}), mg) * 10,
                    'R601_to_base_A': mindist(xyz, atoms(table[s['r601_chain']]['R601'], {'NE', 'NH1', 'NH2', 'CZ'}), s['base_heavy']) * 10,
                    'R609trans_to_gammaO_A': mindist(xyz, atoms(trans['R609'], {'NE', 'NH1', 'NH2'}), s['gamma_O']) * 10,
                    'F621_ring_to_base_A': np.linalg.norm(f1c - base_c, axis=1) * 10,
                    'F628_ring_to_base_A': np.linalg.norm(f2c - base_c, axis=1) * 10,
                    'F621_base_angle_deg': angle_deg(f1n, base_n),
                    'F628_base_angle_deg': angle_deg(f2n, base_n),
                    'F621_F628_ring_A': np.linalg.norm(f1c - f2c, axis=1) * 10,
                    'F621_F628_angle_deg': angle_deg(f1n, f2n),
                    'K623_NZ_to_neighbour_A': mindist(xyz, k623, s['other_heavy']) * 10,
                    'nucleotide_pose_RMSD_A': pose,
                }
                for i in range(n):
                    row = {'condition': a.condition, 'stage': label, 'time_ps': times[i], 'site': k + 1,
                           'nucleotide': s['nucleotide'], 'cis_chain': s['cis_chain'], 'trans_chain': s['trans_chain'],
                           'aromatic_chain': s['arom_chain'], 'r601_chain': s['r601_chain']}
                    row.update({key: float(v[i]) for key, v in vals.items()})
                    site_rows.append(row)
        t_offset += nframes_stage * dt

    sdf = pd.DataFrame(site_rows); gdf = pd.DataFrame(glob_rows)
    sdf.to_csv(out / 'pocket_timeseries.csv', index=False)
    gdf.to_csv(out / 'global_timeseries.csv', index=False)
    if prod_frames:
        prod = md.join(prod_frames)
        prod.superpose(prod, 0)
        rmsf = md.rmsf(prod, prod, 0) * 10
        rows = []
        k = 0
        for ci in table:
            first_up = table[ci]['_first_uniprot']
            for j, r in enumerate(table[ci]['_residues']):
                rows.append({'chain': ci, 'uniprot': first_up + j, 'resname': r.name, 'RMSF_A': rmsf[k]}); k += 1
        pd.DataFrame(rows).to_csv(out / 'rmsf_production.csv', index=False)
    # summary over the last half of the final stage
    last = sdf[sdf.stage == labels[-1]]
    tail = last[last.time_ps >= last.time_ps.min() + 0.5 * (last.time_ps.max() - last.time_ps.min())]
    metrics = [c for c in sdf.columns if c.endswith(('_n', '_A', '_deg'))]
    summary = {
        'condition': a.condition,
        'window': f'{labels[-1]}, last half ({tail.time_ps.min():.0f}-{tail.time_ps.max():.0f} ps)',
        'site_map': [{k: s[k] for k in ('nucleotide', 'cis_chain', 'trans_chain', 'arom_chain', 'r601_chain')} for s in sites],
        'per_site_mean': tail.groupby('site')[metrics].mean().round(3).to_dict(orient='index'),
        'all_sites_mean': tail[metrics].mean().round(3).to_dict(),
        'all_sites_sd_of_site_means': tail.groupby('site')[metrics].mean().std().round(3).to_dict(),
    }
    (out / 'pocket_summary.json').write_text(json.dumps(summary, indent=2, default=float))
    print(json.dumps({'condition': a.condition, 'frames': int(len(gdf)), 'sites': summary['site_map']}, indent=1))


if __name__ == '__main__':
    main()
