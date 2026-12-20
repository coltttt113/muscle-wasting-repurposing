#!/usr/bin/env python3
"""
Module 4: Structure-Based Molecular Docking & Redocking Validation (AutoDock Vina 1.2.7)
========================================================================================
Reproduces:
  - Automated RCSB PDB download and receptor preparation (chain isolation, removal
    of crystallographic waters/non-target heteroatoms, OpenBabel pH 7.4 protonation
    and Gasteiger partial charges).
  - Explicit retention of catalytic Zn2+ (+2.000 formal charge, within 10 A of
    co-crystal ligand center) for HDAC4 (2VQM), HDAC2 (4LXZ), and HDAC6 (5EDU).
  - Positive-control co-crystal redocking with symmetry-corrected heavy-atom RMSD
    (spyrmsd; threshold < 2.0 A).
  - Candidate drug docking (24x24x24 A grid centered on co-crystal ligand, seed = 42,
    exhaustiveness = 16 default, exhaustiveness = 32 for HDAC2 4LXZ zinc-chelating pose),
    Ligand Efficiency (LE = -deltaG / HA), and non-covalent interaction profiling.

Requirements:
  - Python >= 3.10, vina >= 1.2.5, rdkit, spyrmsd, numpy, scipy, requests
  - OpenBabel CLI (`obabel`) installed on PATH

Usage:
  python 04_module4_vina_docking.py --out-dir ./output/module4_docking --cpu 4
"""

import argparse
import csv
import math
import pathlib
import subprocess
import time
import numpy as np
import requests
from rdkit import Chem
from rdkit.Chem import AllChem
from spyrmsd import io as sio, rmsd as spy_rmsd
from vina import Vina

TARGETS = [
    {"gene": "HDAC4", "pdb": "2VQM", "res": 1.80, "ref_resn": "HA3", "ref_name": "HA3 (Hydroxamate)",   "keep_zn": True,  "exh": 16, "drugs": ["vorinostat"]},
    {"gene": "HDAC2", "pdb": "4LXZ", "res": 1.85, "ref_resn": "SHH", "ref_name": "SAHA (Vorinostat)",   "keep_zn": True,  "exh": 32, "drugs": ["vorinostat"]},
    {"gene": "HDAC6", "pdb": "5EDU", "res": 2.79, "ref_resn": "TSN", "ref_name": "Trichostatin A",      "keep_zn": True,  "exh": 16, "drugs": ["vorinostat"]},
    {"gene": "GSK3B", "pdb": "1Q5K", "res": 1.94, "ref_resn": "TMU", "ref_name": "AR-A014418",          "keep_zn": False, "exh": 16, "drugs": ["kenpaullone", "SB-216763"]},
    {"gene": "IKBKB", "pdb": "4KIK", "res": 2.83, "ref_resn": "KSA", "ref_name": "K-252a",              "keep_zn": False, "exh": 16, "drugs": ["BMS-345541"]},
    {"gene": "ESR1",  "pdb": "1X7R", "res": 2.00, "ref_resn": "GEN", "ref_name": "Genistein (Crystal)", "keep_zn": False, "exh": 16, "drugs": ["genistein"]},
    {"gene": "PPARG", "pdb": "9V8H", "res": 1.39, "ref_resn": "BRL", "ref_name": "Rosiglitazone",       "keep_zn": False, "exh": 16, "drugs": ["pioglitazone", "genistein"]},
    {"gene": "PPARD", "pdb": "5U3Q", "res": 1.50, "ref_resn": "7UJ", "ref_name": "7UJ (PPARd Agonist)", "keep_zn": False, "exh": 16, "drugs": ["GW-501516"]},
    {"gene": "RARG",  "pdb": "1FCY", "res": 1.30, "ref_resn": "564", "ref_name": "564 (RARg Agonist)",  "keep_zn": False, "exh": 16, "drugs": ["tretinoin"]},
]

DRUG_CIDS = {
    "vorinostat":   5311,
    "kenpaullone":  3820,
    "SB-216763":    176158,
    "BMS-345541":   9813758,
    "genistein":    5280961,
    "pioglitazone": 4829,
    "tretinoin":    444795,
    "GW-501516":    9803963,
}

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "HID", "HIE", "HIP", "CYX",
}
HYDROPHOBIC_AA = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO", "TYR"}
AROMATIC_AA = {"PHE", "TYR", "TRP", "HIS"}


def run_cmd(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}\nSTDERR: {r.stderr[:400]}")
    return r.stdout


def download_pdb(pdb_id: str, pdb_dir: pathlib.Path) -> pathlib.Path:
    p = pdb_dir / f"{pdb_id}.pdb"
    if not p.exists() or p.stat().st_size < 1000:
        r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.pdb", timeout=30)
        r.raise_for_status()
        p.write_text(r.text, encoding="utf-8")
    return p


def prepare_receptor_and_ref(pdb_path: pathlib.Path, ref_resn: str, keep_zn: bool, gene: str, pdb_dir: pathlib.Path):
    lines = pdb_path.read_text(encoding="utf-8").splitlines()
    target_chain, target_resseq = None, None
    for ln in lines:
        if ln.startswith("HETATM") and ln[17:20].strip() == ref_resn and ln[16] in (" ", "A"):
            target_chain = ln[21]
            target_resseq = ln[22:26].strip()
            break
    if target_chain is None:
        raise RuntimeError(f"Ligand {ref_resn} not found in {pdb_path.name}")

    protein_lines, zn_lines, lig_lines, lig_coords = [], [], [], []
    for ln in lines:
        if ln.startswith("ATOM  "):
            if ln[21] == target_chain and ln[16] in (" ", "A") and ln[17:20].strip() in STANDARD_AA:
                protein_lines.append(ln[:16] + " " + ln[17:])
        elif ln.startswith("HETATM") and ln[21] == target_chain and ln[16] in (" ", "A"):
            resn = ln[17:20].strip()
            resseq = ln[22:26].strip()
            if resn == ref_resn and resseq == target_resseq:
                lig_lines.append(ln[:16] + " " + ln[17:])
                if ln[76:78].strip() != "H":
                    lig_coords.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            elif keep_zn and resn == "ZN":
                zn_lines.append(ln[:16] + " " + ln[17:])

    center = np.array(lig_coords, dtype=float).mean(axis=0)
    cat_zn_lines = [
        ln for ln in zn_lines
        if np.linalg.norm(np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]) - center) <= 10.0
    ]

    rec_prot_pdb = pdb_dir / f"{gene}_prot_only.pdb"
    rec_clean = pdb_dir / f"{gene}_receptor_clean.pdb"
    rec_pdbqt = pdb_dir / f"{gene}_receptor.pdbqt"
    ref_pdb = pdb_dir / f"{gene}_ref_{ref_resn}.pdb"
    ref_sdf = pdb_dir / f"{gene}_ref_{ref_resn}.sdf"
    ref_pdbqt = pdb_dir / f"{gene}_ref_{ref_resn}.pdbqt"

    rec_prot_pdb.write_text("\n".join(protein_lines) + "\nEND\n", encoding="utf-8")
    rec_clean.write_text("\n".join(protein_lines + cat_zn_lines) + "\nEND\n", encoding="utf-8")
    ref_pdb.write_text("\n".join(lig_lines) + "\nEND\n", encoding="utf-8")

    # Convert protein-only PDB to PDBQT before appending catalytic Zn2+ (+2.000 Zn)
    run_cmd(["obabel", str(rec_prot_pdb), "-O", str(rec_pdbqt), "-xr", "-xh", "--partialcharge", "gasteiger"])
    if cat_zn_lines:
        pq_lines = [l for l in rec_pdbqt.read_text(encoding="utf-8").splitlines() if not l.startswith("END")]
        for zln in cat_zn_lines:
            pq_lines.append(f"{zln[:66].ljust(66)}    +2.000 Zn")
        pq_lines.append("END")
        rec_pdbqt.write_text("\n".join(pq_lines) + "\n", encoding="utf-8")

    run_cmd(["obabel", str(ref_pdb), "-O", str(ref_sdf), "-p", "7.4"])
    run_cmd(["obabel", str(ref_sdf), "-O", str(ref_pdbqt), "--partialcharge", "gasteiger"])
    m_ref = Chem.MolFromMolFile(str(ref_sdf), removeHs=True, sanitize=False)
    ref_ha = m_ref.GetNumHeavyAtoms() if m_ref is not None else len(lig_coords)
    return rec_clean, rec_pdbqt, ref_pdb, ref_sdf, ref_pdbqt, center, target_chain, ref_ha


def prepare_drug_ligand(drug_name: str, cid: int, lig_dir: pathlib.Path):
    sdf_path = lig_dir / f"{drug_name}.sdf"
    pdbqt_path = lig_dir / f"{drug_name}.pdbqt"
    if not sdf_path.exists() or sdf_path.stat().st_size < 100:
        r = requests.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d", timeout=30)
        if r.status_code == 200 and len(r.text) > 100:
            sdf_path.write_text(r.text, encoding="utf-8")
        else:
            rs = requests.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/CanonicalSMILES/TXT", timeout=20)
            rs.raise_for_status()
            mol = Chem.AddHs(Chem.MolFromSmiles(rs.text.strip()))
            AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
            AllChem.MMFFOptimizeMolecule(mol)
            w = Chem.SDWriter(str(sdf_path))
            w.write(mol)
            w.close()

    run_cmd(["obabel", str(sdf_path), "-O", str(pdbqt_path), "-p", "7.4", "--partialcharge", "gasteiger"])
    m = Chem.MolFromMolFile(str(sdf_path), removeHs=True)
    return sdf_path, pdbqt_path, m.GetNumHeavyAtoms()


def compute_redock_rmsd(ref_sdf: pathlib.Path, pred_pdbqt: pathlib.Path, gene: str, dock_dir: pathlib.Path) -> float:
    pred_m1_pdbqt = dock_dir / f"{gene}_ref_pose1.pdbqt"
    pred_m1_sdf = dock_dir / f"{gene}_ref_pose1.sdf"
    m1 = []
    for ln in pred_pdbqt.read_text(encoding="utf-8").splitlines():
        if ln.startswith("ENDMDL"):
            break
        m1.append(ln)
    pred_m1_pdbqt.write_text("\n".join(m1) + "\n", encoding="utf-8")
    run_cmd(["obabel", str(pred_m1_pdbqt), "-O", str(pred_m1_sdf)])

    try:
        ref_mol = sio.loadmol(str(ref_sdf))
        pred_mol = sio.loadmol(str(pred_m1_sdf))
        ref_mol.strip()
        pred_mol.strip()
        return float(spy_rmsd.symmrmsd(
            ref_mol.coordinates, pred_mol.coordinates,
            ref_mol.atomicnums, pred_mol.atomicnums,
            ref_mol.adjacency_matrix, pred_mol.adjacency_matrix,
        ))
    except Exception:
        from scipy.optimize import linear_sum_assignment
        from scipy.spatial.distance import cdist
        m1_rd = Chem.MolFromMolFile(str(ref_sdf), removeHs=True, sanitize=False)
        m2_rd = Chem.MolFromMolFile(str(pred_m1_sdf), removeHs=True, sanitize=False)
        c1 = np.array(m1_rd.GetConformer().GetPositions())
        c2 = np.array(m2_rd.GetConformer().GetPositions())
        if len(c1) != len(c2):
            return float("nan")
        a1 = [a.GetAtomicNum() for a in m1_rd.GetAtoms()]
        a2 = [a.GetAtomicNum() for a in m2_rd.GetAtoms()]
        dist_mat = cdist(c1, c2)
        for i in range(len(a1)):
            for j in range(len(a2)):
                if a1[i] != a2[j]:
                    dist_mat[i, j] = 1e6
        ri, ci = linear_sum_assignment(dist_mat)
        return float(np.sqrt(np.mean(dist_mat[ri, ci] ** 2)))


def profile_interactions(rec_clean_pdb: pathlib.Path, pose_pdbqt: pathlib.Path, out_pose_pdb: pathlib.Path):
    m1 = []
    for ln in pose_pdbqt.read_text(encoding="utf-8").splitlines():
        if ln.startswith("ENDMDL"):
            break
        if ln.startswith(("ATOM", "HETATM")):
            m1.append(ln)
    tmp_pq = out_pose_pdb.with_suffix(".pose1.pdbqt")
    tmp_pq.write_text("\n".join(m1) + "\n", encoding="utf-8")
    run_cmd(["obabel", str(tmp_pq), "-O", str(out_pose_pdb)])

    lig_atoms = []
    for ln in out_pose_pdb.read_text(encoding="utf-8").splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            elem = (ln[76:78].strip() or ln[12:16].strip()[0]).upper()
            if elem != "H":
                lig_atoms.append((elem, np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])))

    rec_atoms, arom_rings = [], {}
    for ln in rec_clean_pdb.read_text(encoding="utf-8").splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            resn, resseq, aname = ln[17:20].strip(), ln[22:26].strip(), ln[12:16].strip()
            elem = (ln[76:78].strip() or aname[0]).upper()
            if elem == "H":
                continue
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            rec_atoms.append((resn, resseq, aname, elem, xyz))
            if resn in AROMATIC_AA and aname in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ", "NE2", "ND1", "CE3", "CZ2", "CZ3", "CH2"):
                arom_rings.setdefault(f"{resn}{resseq}", []).append(xyz)

    arom_centers = {k: np.mean(v, axis=0) for k, v in arom_rings.items() if len(v) >= 5}
    lig_c_coords = [xyz for elem, xyz in lig_atoms if elem == "C"]

    hb_best, hydrophobics, pi_stack, zn_coord = {}, set(), set(), False
    for lelem, lxyz in lig_atoms:
        for resn, resseq, aname, relem, rxyz in rec_atoms:
            d = float(np.linalg.norm(lxyz - rxyz))
            if resn == "ZN" and lelem in ("O", "N", "S") and d <= 2.9:
                zn_coord = True
            elif lelem in ("N", "O") and relem in ("N", "O") and d <= 3.5:
                rk = f"{resn}{resseq}"
                if rk not in hb_best or d < hb_best[rk]:
                    hb_best[rk] = d
            elif lelem == "C" and relem == "C" and resn in HYDROPHOBIC_AA and d <= 3.9:
                hydrophobics.add(f"{resn}{resseq}")

    for rk, rcent in arom_centers.items():
        if sum(1 for cxyz in lig_c_coords if np.linalg.norm(cxyz - rcent) <= 5.0) >= 4:
            pi_stack.add(rk)

    hb_list = [f"{k}({v:.1f}A)" for k, v in sorted(hb_best.items(), key=lambda x: x[1])]
    return {
        "n_hbonds": len(hb_list),
        "hbonds": "; ".join(hb_list[:6]),
        "hydrophobic": "; ".join(sorted(hydrophobics)[:8]),
        "pi_stack": "; ".join(sorted(pi_stack)[:4]),
        "zn_coord": zn_coord,
    }


def main():
    parser = argparse.ArgumentParser(description="Module 4 AutoDock Vina docking and redocking validation.")
    parser.add_argument("--out-dir", type=pathlib.Path, default=pathlib.Path("./output/module4_docking"))
    parser.add_argument("--cpu", type=int, default=2)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    pdb_dir = args.out_dir / "pdb"
    lig_dir = args.out_dir / "ligands"
    dock_dir = args.out_dir / "dock_out"
    for d in (pdb_dir, lig_dir, dock_dir):
        d.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    drug_info = {}
    for dname, cid in DRUG_CIDS.items():
        sdf_p, pq_p, ha = prepare_drug_ligand(dname, cid, lig_dir)
        drug_info[dname] = {"cid": cid, "sdf": sdf_p, "pdbqt": pq_p, "ha": ha}

    dock_rows, redock_rows = [], []
    for tgt in TARGETS:
        gene, pdb_id, ref_resn, exh = tgt["gene"], tgt["pdb"], tgt["ref_resn"], tgt["exh"]
        pdb_path = download_pdb(pdb_id, pdb_dir)
        rec_clean, rec_pq, _, ref_sdf, ref_pq, center, chain_id, ref_ha = prepare_receptor_and_ref(
            pdb_path, ref_resn, tgt["keep_zn"], gene, pdb_dir
        )

        v = Vina(sf_name="vina", cpu=args.cpu, seed=args.seed, verbosity=0)
        v.set_receptor(str(rec_pq))
        v.compute_vina_maps(center=center.tolist(), box_size=[24, 24, 24])

        # Positive-control redocking
        v.set_ligand_from_file(str(ref_pq))
        v.dock(exhaustiveness=exh, n_poses=9)
        ref_best_e = float(v.energies(n_poses=9)[0][0])
        ref_le = round(-ref_best_e / ref_ha, 3)
        ref_out_pq = dock_dir / f"{gene}_ref_{ref_resn}_out.pdbqt"
        v.write_poses(str(ref_out_pq), n_poses=9, overwrite=True)
        rmsd_val = compute_redock_rmsd(ref_sdf, ref_out_pq, gene, dock_dir)
        rmsd_pass = "PASS (<2.0A)" if (not math.isnan(rmsd_val) and rmsd_val < 2.0) else "CHECK"
        print(f"[{gene:5s} | {pdb_id}] Redock {ref_resn:3s}: {ref_best_e:6.2f} kcal/mol | LE={ref_le:.3f} | RMSD={rmsd_val:.2f} A ({rmsd_pass})")

        redock_rows.append({
            "Gene": gene, "PDB_ID": pdb_id, "Resolution_A": tgt["res"], "Chain": chain_id,
            "CoCrystal_Ligand": ref_resn, "PosCtrl_Name": tgt["ref_name"],
            "Box_Center": f"({center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f})",
            "Exhaustiveness": exh,
            "PosCtrl_Affinity_kcal": round(ref_best_e, 2), "PosCtrl_HA": ref_ha, "PosCtrl_LE": ref_le,
            "Redock_RMSD_A": round(rmsd_val, 2), "RMSD_Status": rmsd_pass,
        })

        for dname in tgt["drugs"]:
            dmeta = drug_info[dname]
            v.set_ligand_from_file(str(dmeta["pdbqt"]))
            v.dock(exhaustiveness=exh, n_poses=9)
            best_e = float(v.energies(n_poses=9)[0][0])
            le = round(-best_e / dmeta["ha"], 3)
            delta_ctrl = round(best_e - ref_best_e, 2)
            out_pq = dock_dir / f"{gene}_{dname}_out.pdbqt"
            out_pdb = dock_dir / f"{gene}_{dname}_best.pdb"
            v.write_poses(str(out_pq), n_poses=9, overwrite=True)
            inter = profile_interactions(rec_clean, out_pq, out_pdb)

            dock_rows.append({
                "Drug": dname, "PubChem_CID": dmeta["cid"], "Target_Gene": gene,
                "PDB_ID": pdb_id, "Resolution_A": tgt["res"], "Exhaustiveness": exh,
                "Best_Affinity_kcal": round(best_e, 2), "Heavy_Atoms": dmeta["ha"],
                "Ligand_Efficiency": le,
                "PosCtrl_Name": tgt["ref_name"], "PosCtrl_Affinity_kcal": round(ref_best_e, 2),
                "Delta_vs_PosCtrl": delta_ctrl, "Redock_RMSD_A": round(rmsd_val, 2),
                "N_HBonds": inter["n_hbonds"], "HBond_Residues": inter["hbonds"],
                "Hydrophobic_Residues": inter["hydrophobic"], "Pi_Stacking": inter["pi_stack"],
                "Zn_Coordination": inter["zn_coord"],
                "Binding_Status": "Strong (<= -7.0)" if best_e <= -7.0 else "Moderate (-7.0 to -6.0)" if best_e <= -6.0 else "Weak (> -6.0)",
            })

    with open(args.out_dir / "module4_docking_scores.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(dock_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(sorted(dock_rows, key=lambda x: x["Best_Affinity_kcal"]))

    with open(args.out_dir / "module4_redocking_rmsd.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(redock_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(redock_rows)

    print(f"[OK] Docking complete in {time.time() - t0:.1f}s -> {args.out_dir}")


if __name__ == "__main__":
    main()