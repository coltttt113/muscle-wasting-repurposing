#!/usr/bin/env python3
"""
Module 5A: Physicochemical ADMET, Structural Alert, and ClinicalTrials.gov Audit
================================================================================
Reproduces:
  - PubChem PUG-REST retrieval (Canonical SMILES, MolecularFormula, XLOGP3).
  - RDKit physicochemical descriptors (MW, HBD, HBA, RotBonds, TPSA, WLOGP,
    Moriguchi MLOGP, QED, SA Score, Lipinski Rule-of-5 violations).
  - Exact SwissADME BOILED-Egg elliptical boundaries (Daina & Zoete, 2016) for
    human intestinal absorption (HIA) and blood-brain barrier (BBB) permeation.
  - RDKit PAINS and Brenk structural alert screening.
  - ClinicalTrials.gov v2 REST API query for skeletal muscle / sarcopenia /
    atrophy / frailty / cachexia / myopathy / immobilization clinical trials.

Requirements:
  - Python >= 3.10, rdkit

Usage:
  python 05a_module5_admet_clinical_audit.py --out-dir ./output/module5
"""

import argparse
import csv
import json
import math
import os
import pathlib
import sys
import time
import urllib.parse
import urllib.request
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, Lipinski, QED, RDConfig

CANDIDATES = [
    {"Drug": "tretinoin",    "CID": 444795,  "Targets": "RARG, RARA",      "MoA": "RAR agonist",                   "Status": "FDA-Approved (Phase 4)",                  "Primary_Indication": "Acute promyelocytic leukemia (APL); acne vulgaris"},
    {"Drug": "vorinostat",   "CID": 5311,    "Targets": "HDAC1,2,3,4,5,6", "MoA": "Pan-HDAC inhibitor",            "Status": "FDA-Approved (Phase 4)",                  "Primary_Indication": "Cutaneous T-cell lymphoma (CTCL)"},
    {"Drug": "dantrolene",   "CID": 6914273, "Targets": "RYR1",            "MoA": "RYR1 inhibitor (NAM)",          "Status": "FDA-Approved (Phase 4)",                  "Primary_Indication": "Malignant hyperthermia; chronic spasticity"},
    {"Drug": "pioglitazone", "CID": 4829,    "Targets": "PPARG",           "MoA": "PPARG agonist (TZD)",           "Status": "FDA-Approved (Phase 4)",                  "Primary_Indication": "Type 2 diabetes mellitus"},
    {"Drug": "genistein",    "CID": 5280961, "Targets": "ESR1, PPARG",     "MoA": "ESR1 agonist / SERM; PPARG",    "Status": "Investigational / Nutraceutical (Phase 3)", "Primary_Indication": "Osteopenia, menopausal symptoms, metabolic syndrome (trials)"},
    {"Drug": "kenpaullone",  "CID": 3820,    "Targets": "GSK3B",           "MoA": "GSK3B / CDK inhibitor",         "Status": "Preclinical",                             "Primary_Indication": "Preclinical tool compound (no approved indication)"},
    {"Drug": "SB-216763",    "CID": 176158,  "Targets": "GSK3B",           "MoA": "Selective GSK3B inhibitor",     "Status": "Preclinical",                             "Primary_Indication": "Preclinical tool compound (no approved indication)"},
    {"Drug": "BMS-345541",   "CID": 9813758, "Targets": "IKBKB, CHUK",     "MoA": "Selective IKK2/IKK1 inhibitor", "Status": "Preclinical",                             "Primary_Indication": "Preclinical tool compound (no approved indication)"},
    {"Drug": "GW-501516",    "CID": 9803963, "Targets": "PPARD",           "MoA": "PPARD agonist (PosCtrl)",       "Status": "Discontinued (Phase 2)",                  "Primary_Indication": "Dyslipidemia (discontinued due to rodent carcinogenicity; WADA-banned)"},
]


def fetch_json(url: str, timeout: int = 20):
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "MuscleRepurposingAudit/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def boiled_egg(wlogp: float, tpsa: float):
    """SwissADME BOILED-Egg (Daina & Zoete, ChemMedChem 2016) elliptical boundaries."""
    ang_w = math.radians(-1.0313)
    dx_w, dy_w = tpsa - 71.051, wlogp - 2.292
    xr_w = dx_w * math.cos(ang_w) + dy_w * math.sin(ang_w)
    yr_w = -dx_w * math.sin(ang_w) + dy_w * math.cos(ang_w)
    in_hia = (xr_w / (142.081 / 2.0)) ** 2 + (yr_w / (8.740 / 2.0)) ** 2 <= 1.0

    ang_y = math.radians(-0.1719)
    dx_y, dy_y = tpsa - 38.117, wlogp - 3.177
    xr_y = dx_y * math.cos(ang_y) + dy_y * math.sin(ang_y)
    yr_y = -dx_y * math.sin(ang_y) + dy_y * math.cos(ang_y)
    in_bbb = (xr_y / (82.061 / 2.0)) ** 2 + (yr_y / (5.557 / 2.0)) ** 2 <= 1.0
    return ("High" if in_hia else "Low"), ("Yes" if in_bbb else "No")


def calc_mlogp_approx(mol) -> float:
    cx = sum(1.0 for a in mol.GetAtoms() if a.GetAtomicNum() == 6)
    cx += sum(
        0.5 if a.GetAtomicNum() == 9 else 1.0 if a.GetAtomicNum() == 17 else 1.5 if a.GetAtomicNum() == 35 else 2.0 if a.GetAtomicNum() == 53 else 0.0
        for a in mol.GetAtoms()
    )
    no = sum(1.0 for a in mol.GetAtoms() if a.GetAtomicNum() in (7, 8))
    ub = sum(1 for b in mol.GetBonds() if b.GetBondTypeAsDouble() > 1.0)
    rng = 1 if mol.GetRingInfo().NumRings() > 0 else 0
    return round(1.244 * (cx ** 0.6) - 1.017 * (no ** 0.9) - 0.145 * (ub ** 0.8) + 0.511 * rng - 1.041, 2)


def main():
    parser = argparse.ArgumentParser(description="Module 5A ADMET and ClinicalTrials.gov v2 audit.")
    parser.add_argument("--out-dir", type=pathlib.Path, default=pathlib.Path("./output/module5"))
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    sa_scorer = None
    try:
        sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
        import sascorer
        sa_scorer = sascorer.calculateScore
    except Exception:
        pass

    results, trial_records = [], []
    cond_q = "sarcopenia OR muscle atrophy OR muscle weakness OR skeletal muscle OR frailty OR cachexia OR myopathy OR immobilization"

    for c in CANDIDATES:
        drug, cid = c["Drug"], c["CID"]
        url_pc = (
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/"
            "MolecularFormula,MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,"
            "RotatableBondCount,CanonicalSMILES,ConnectivitySMILES/JSON"
        )
        pc = fetch_json(url_pc)["PropertyTable"]["Properties"][0]
        smi = pc.get("CanonicalSMILES") or pc.get("ConnectivitySMILES")
        mol = Chem.MolFromSmiles(smi)

        mw = round(Descriptors.MolWt(mol), 2)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        rot = Lipinski.NumRotatableBonds(mol)
        tpsa = round(Descriptors.TPSA(mol), 2)
        wlogp = round(Crippen.MolLogP(mol), 2)
        xlogp3 = round(float(pc["XLogP"]), 2) if "XLogP" in pc else None
        mlogp = calc_mlogp_approx(mol)
        qed = round(QED.qed(mol), 3)
        sa = round(sa_scorer(mol), 2) if sa_scorer else None
        lip_v = sum([mw > 500, (xlogp3 if xlogp3 is not None else wlogp) > 5, hbd > 5, hba > 10])
        gi, bbb = boiled_egg(wlogp, tpsa)
        pains_matches = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
        brenk_matches = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]

        ct_url = "https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode({
            "query.intr": drug, "query.cond": cond_q, "pageSize": 20, "countTotal": "true",
        })
        ct_data = fetch_json(ct_url)
        ct_total = ct_data.get("totalCount", 0)
        nct_list = []
        for st in ct_data.get("studies", []):
            ps = st.get("protocolSection", {})
            idm = ps.get("identificationModule", {})
            stm = ps.get("statusModule", {})
            dsm = ps.get("designModule", {})
            cdm = ps.get("conditionsModule", {})
            nct = idm.get("nctId", "")
            nct_list.append(nct)
            trial_records.append({
                "Drug": drug, "NCT_ID": nct,
                "Phase": ",".join(dsm.get("phases", [])) or "NA",
                "Status": stm.get("overallStatus", ""),
                "Conditions": "; ".join(cdm.get("conditions", [])[:3]),
                "Title": idm.get("briefTitle", ""),
            })

        results.append({
            "Drug": drug, "PubChem_CID": cid, "Formula": pc.get("MolecularFormula", ""),
            "Targets": c["Targets"], "MoA": c["MoA"], "Clinical_Status": c["Status"],
            "Primary_Indication": c["Primary_Indication"],
            "MW": mw, "HBD": hbd, "HBA": hba, "RotBonds": rot, "TPSA": tpsa,
            "XLOGP3": xlogp3, "WLOGP": wlogp, "MLOGP": mlogp,
            "Lipinski_Violations": lip_v, "GI_Absorption": gi, "BBB_Permeant": bbb,
            "QED": qed, "SA_Score": sa,
            "PAINS_Alerts": len(pains_matches), "PAINS_Detail": "; ".join(pains_matches) if pains_matches else "None",
            "Brenk_Alerts": len(brenk_matches), "Brenk_Detail": "; ".join(brenk_matches[:3]) if brenk_matches else "None",
            "Muscle_Trials_Count": ct_total, "Muscle_NCT_Top5": ", ".join(nct_list[:5]) if nct_list else "None",
            "SMILES": smi,
        })
        print(f"{drug:13s} | MW={mw:6.1f} | LipV={lip_v} | GI={gi:4s} BBB={bbb:3s} | PAINS={len(pains_matches)} | Trials={ct_total}")
        time.sleep(0.25)

    with open(args.out_dir / "module5_admet_clinical.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(results)

    with open(args.out_dir / "module5_clinical_trials_detail.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["Drug", "NCT_ID", "Phase", "Status", "Conditions", "Title"], delimiter="\t")
        w.writeheader()
        w.writerows(trial_records)

    print(f"[OK] Saved ADMET and ClinicalTrials tables to {args.out_dir}")


if __name__ == "__main__":
    main()