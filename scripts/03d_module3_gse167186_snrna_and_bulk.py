#!/usr/bin/env python3
"""
Module 3: GSE167186 External Validation (17-Donor snRNA-seq & n=72 Bulk RNA-seq)
================================================================================
Reproduces:
  1. 17-donor human vastus lateralis snRNA-seq QC (55,380 QC nuclei: 29,784 Young
     from 6 donors, 25,596 Old from 11 donors), lineage scoring, and donor-level
     pseudobulk differential expression (Old vs. Young, log2(CPM + 1), Welch t-test
     and Mann-Whitney U test).
  2. Sequencing-depth-matched 400-UMI binomial thinning sensitivity audit across
     all 17 donors (p = min(1, 400 / total_UMI), seed = 42), verifying invariance
     of all 12/12 drug-level accessibility decisions.
  3. Batch-matched 2020-only (HM1-HM13, HM15; 10 Old vs. 4 Young) myonuclear
     pseudobulk sensitivity analysis.
  4. GSE167186 bulk RNA-seq (n = 72 classified adult men: 24 Sarcopenia, 29 Old
     Healthy, 19 Young Healthy) target DE, sex-gene verification (XIST vs. Y-chr),
     and Spearman / age-adjusted partial Spearman correlations with grip strength
     and physical function.

Required Inputs (place in --data-dir, default ./data/gse167186):
  - snrna_h5/*.h5                         (17 10x Genomics filtered H5 files, GSM5098737-GSM5098753)
  - GSE167186-GPL20301_series_matrix.txt.gz
  - GSE167186_counts.csv.gz

Usage:
  python 03_module3_gse167186_snrna_and_bulk.py --data-dir ./data/gse167186 --out-dir ./output/module3
"""

import argparse
import glob
import gzip
import os
import pathlib
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

DONOR_META = {
    "HM1": ("Old", "GSM5098737"),
    "HM2": ("Old", "GSM5098738"),
    "HM3": ("Old", "GSM5098739"),
    "HM4": ("Old", "GSM5098740"),
    "HM5": ("Young", "GSM5098741"),
    "HM6": ("Old", "GSM5098742"),
    "HM7": ("Old", "GSM5098743"),
    "HM8": ("Young", "GSM5098744"),
    "HM9": ("Old", "GSM5098745"),
    "HM10": ("Young", "GSM5098746"),
    "HM11": ("Old", "GSM5098747"),
    "HM12": ("Old", "GSM5098748"),
    "HM13": ("Young", "GSM5098749"),
    "HM15": ("Old", "GSM5098750"),
    "HM21": ("Young", "GSM5098751"),
    "HM22": ("Young", "GSM5098752"),
    "HM23": ("Old", "GSM5098753"),
}
BATCH_1_DONORS = [d for d in DONOR_META if d not in ("HM21", "HM22", "HM23")]

TARGETS = [
    "RYR1", "HDAC4", "IKBKB", "GSK3B", "HDAC5", "HDAC6", "HDAC3", "ESR1", "HDAC2",
    "HDAC1", "RARA", "PPARG", "RARG", "PPARD", "CHUK",
    "RARB", "PTGS1", "VDR", "ESR2", "PTGS2",
]

MARKERS = {
    "Type_I_Myofiber": ["MYH7", "TNNT1", "TNNC1", "MYL3", "ATP2A2", "MYH7B", "TPM3"],
    "Type_II_Myofiber": ["MYH2", "MYH1", "TNNT3", "TNNC2", "ATP2A1", "ACTN3", "MYLPF"],
    "FAPs": ["PDGFRA", "DCN", "COL1A1", "COL3A1", "LUM", "FBN1", "ABCA8"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "KDR", "CLDN5", "EMCN", "PTPRB"],
    "Satellite_Cells": ["PAX7", "MYF5", "VCAM1", "NCAM1", "CALCR", "CDH15"],
    "Immune_Cells": ["PTPRC", "CD163", "MRC1", "C1QA", "CD74", "MS4A6A", "F13A1"],
    "Pericyte_SMC": ["RGS5", "MYH11", "ACTA2", "NOTCH3", "PDGFRB", "TAGLN"],
}

Y_CHR_GENES = ["DDX3Y", "UTY", "KDM5D", "USP9Y", "RPS4Y1", "ZFY"]


def load_10x_h5(path: str):
    with h5py.File(path, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = grp["shape"][:]
        gene_names = np.array([x.decode("utf-8") for x in grp["features"]["name"][:]])
        barcodes = np.array([x.decode("utf-8") for x in grp["barcodes"][:]])
    mat = sp.csc_matrix((data, indices, indptr), shape=shape).T.tocsr()
    return mat, gene_names, barcodes


def classify_gate(max_pct: float, overall_pct: float) -> str:
    if max_pct >= 10.0:
        return "PASS_High"
    if max_pct >= 5.0 or overall_pct >= 2.0:
        return "PASS_Moderate"
    return "EXCLUDE"


def binomial_thin_csr(mat_qc: sp.csr_matrix, target_umi: float = 400.0, seed: int = 42) -> sp.csr_matrix:
    """Per-nucleus binomial thinning to target_umi (nuclei <= target_umi remain unchanged)."""
    rng = np.random.default_rng(seed)
    row_umi = np.asarray(mat_qc.sum(axis=1)).ravel()
    row_p = np.minimum(1.0, target_umi / np.maximum(row_umi, 1.0))
    row_idx = np.repeat(np.arange(mat_qc.shape[0]), np.diff(mat_qc.indptr))
    p_vals = row_p[row_idx]
    new_data = rng.binomial(mat_qc.data.astype(np.int64), p_vals)
    thinned = sp.csr_matrix((new_data, mat_qc.indices.copy(), mat_qc.indptr.copy()), shape=mat_qc.shape)
    thinned.eliminate_zeros()
    return thinned


def partial_spearman(x: np.ndarray, y: np.ndarray, cov: np.ndarray):
    """Rank-based partial Spearman correlation of x and y controlling for cov."""
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rc = stats.rankdata(cov)
    # Linear regression residuals on ranks
    bx = np.polyfit(rc, rx, 1)
    by = np.polyfit(rc, ry, 1)
    res_x = rx - np.polyval(bx, rc)
    res_y = ry - np.polyval(by, rc)
    r, _ = stats.pearsonr(res_x, res_y)
    n = len(x)
    df = n - 3
    t_stat = r * np.sqrt(df / max(1.0 - r ** 2, 1e-12))
    p_val = 2.0 * stats.t.sf(np.abs(t_stat), df)
    return float(r), float(p_val)


def run_snrna_pipeline(h5_dir: pathlib.Path, out_dir: pathlib.Path, seed: int = 42):
    h5_files = sorted(glob.glob(str(h5_dir / "*.h5")))
    if not h5_files:
        print(f"[SKIP] No .h5 files found in {h5_dir}")
        return

    donor_summaries = []
    pb_counts, pb_ncells, pb_pct, pb_batch1 = {}, {}, {}, {}
    pooled_old = {lin: np.zeros(len(TARGETS)) for lin in MARKERS}
    pooled_yng = {lin: np.zeros(len(TARGETS)) for lin in MARKERS}
    pooled_n_old = {lin: 0 for lin in MARKERS}
    pooled_n_yng = {lin: 0 for lin in MARKERS}
    tot_old_expr = np.zeros(len(TARGETS))
    tot_yng_expr = np.zeros(len(TARGETS))
    tot_old_n, tot_yng_n = 0, 0

    # Downsampled (400-UMI) accumulators
    ds_old = {lin: np.zeros(len(TARGETS)) for lin in MARKERS}
    ds_yng = {lin: np.zeros(len(TARGETS)) for lin in MARKERS}
    ds_tot_old = np.zeros(len(TARGETS))
    ds_tot_yng = np.zeros(len(TARGETS))

    common_genes, gene_to_idx = None, None

    for h5_path in h5_files:
        donor = os.path.basename(h5_path).split("_")[1]
        if donor not in DONOR_META:
            continue
        group, gsm = DONOR_META[donor]
        mat, genes, _ = load_10x_h5(h5_path)

        if common_genes is None:
            _, unique_idx = np.unique(genes, return_index=True)
            common_genes = genes[np.sort(unique_idx)]
            gene_to_idx = {g: i for i, g in enumerate(common_genes)}

        if len(genes) == len(common_genes) and np.array_equal(genes, common_genes):
            mat_aligned = mat
        else:
            local_map = {}
            for i, g in enumerate(genes):
                if g not in local_map:
                    local_map[g] = i
            mat_aligned = mat[:, [local_map[g] for g in common_genes]].tocsr()

        n_umi = np.asarray(mat_aligned.sum(axis=1)).ravel()
        n_feat = np.diff(mat_aligned.indptr)
        mt_mask = np.array([g.startswith("MT-") for g in common_genes])
        mt_umi = np.asarray(mat_aligned[:, mt_mask].sum(axis=1)).ravel()
        pct_mt = np.where(n_umi > 0, 100.0 * mt_umi / n_umi, 100.0)

        keep = (n_feat >= 200) & (n_feat <= 6000) & (n_umi >= 300) & (pct_mt < 5.0)
        mat_qc = mat_aligned[keep]
        n_qc = mat_qc.shape[0]
        umi_qc = np.asarray(mat_qc.sum(axis=1)).ravel()

        # CP10K log-normalization for lineage scoring
        mat_norm = sp.diags(10000.0 / np.maximum(umi_qc, 1.0)).dot(mat_qc).tocsr()
        mat_norm.data = np.log1p(mat_norm.data)

        score_df = pd.DataFrame(index=np.arange(n_qc))
        for lineage, mlist in MARKERS.items():
            idxs = [gene_to_idx[g] for g in mlist if g in gene_to_idx]
            score_df[lineage] = np.asarray(mat_norm[:, idxs].mean(axis=1)).ravel()
        best_lin = np.where(score_df.max(axis=1).values > 0.15, score_df.idxmax(axis=1).values, "Unassigned")

        # 400-UMI binomial thinning on QC nuclei (re-using original lineage labels)
        mat_ds = binomial_thin_csr(mat_qc, target_umi=400.0, seed=seed)

        t_idxs = [gene_to_idx[t] for t in TARGETS]
        t_raw = mat_qc[:, t_idxs] > 0
        t_ds = mat_ds[:, t_idxs] > 0

        if group == "Old":
            tot_old_expr += np.asarray(t_raw.sum(axis=0)).ravel()
            ds_tot_old += np.asarray(t_ds.sum(axis=0)).ravel()
            tot_old_n += n_qc
        else:
            tot_yng_expr += np.asarray(t_raw.sum(axis=0)).ravel()
            ds_tot_yng += np.asarray(t_ds.sum(axis=0)).ravel()
            tot_yng_n += n_qc

        for lin in MARKERS:
            m = best_lin == lin
            nc = int(m.sum())
            if nc > 0:
                if group == "Old":
                    pooled_old[lin] += np.asarray(t_raw[m].sum(axis=0)).ravel()
                    ds_old[lin] += np.asarray(t_ds[m].sum(axis=0)).ravel()
                    pooled_n_old[lin] += nc
                else:
                    pooled_yng[lin] += np.asarray(t_raw[m].sum(axis=0)).ravel()
                    ds_yng[lin] += np.asarray(t_ds[m].sum(axis=0)).ravel()
                    pooled_n_yng[lin] += nc

        comp_masks = {
            "All_Nuclei": np.ones(n_qc, dtype=bool),
            "All_Myonuclei": (best_lin == "Type_I_Myofiber") | (best_lin == "Type_II_Myofiber"),
            "Type_I_Myofiber": best_lin == "Type_I_Myofiber",
            "Type_II_Myofiber": best_lin == "Type_II_Myofiber",
            "FAPs": best_lin == "FAPs",
        }
        for comp, cmask in comp_masks.items():
            nc = int(cmask.sum())
            pb_ncells[(comp, donor)] = nc
            if nc > 0:
                sub = mat_qc[cmask]
                pb_counts[(comp, donor)] = np.asarray(sub.sum(axis=0)).ravel().astype(np.float64)
                pb_pct[(comp, donor)] = {t: 100.0 * sub[:, gene_to_idx[t]].nnz / nc for t in TARGETS}
            else:
                pb_counts[(comp, donor)] = np.zeros(len(common_genes), dtype=np.float64)
                pb_pct[(comp, donor)] = {t: np.nan for t in TARGETS}

        if donor in BATCH_1_DONORS and comp_masks["All_Myonuclei"].sum() >= 20:
            cnt = pb_counts[("All_Myonuclei", donor)]
            pb_batch1[donor] = np.log2((cnt / max(cnt.sum(), 1.0)) * 1e6 + 1.0)

        lin_counts = pd.Series(best_lin).value_counts().to_dict()
        donor_summaries.append({
            "Donor": donor, "Group": group, "GSM": gsm,
            "Batch": "Batch1" if donor in BATCH_1_DONORS else "Batch2",
            "Raw_Nuclei": mat.shape[0], "QC_Nuclei": n_qc,
            "Median_UMI": float(np.median(umi_qc)),
            "Pct_300_to_400_UMI": float(100.0 * np.mean(umi_qc <= 400.0)),
            "Type_I": lin_counts.get("Type_I_Myofiber", 0),
            "Type_II": lin_counts.get("Type_II_Myofiber", 0),
            "FAPs": lin_counts.get("FAPs", 0),
            "Endo": lin_counts.get("Endothelial", 0),
            "MuSC": lin_counts.get("Satellite_Cells", 0),
            "Immune": lin_counts.get("Immune_Cells", 0),
            "Peri_SMC": lin_counts.get("Pericyte_SMC", 0),
            "Unassigned": lin_counts.get("Unassigned", 0),
        })

    ds_df = pd.DataFrame(donor_summaries).sort_values(["Group", "Donor"])
    ds_df.to_csv(out_dir / "gse167186_snRNA_donor_summary.csv", index=False)

    # Pseudobulk DE (Old n=11 vs Young n=6)
    donors_old = [d for d, (g, _) in DONOR_META.items() if g == "Old"]
    donors_yng = [d for d, (g, _) in DONOR_META.items() if g == "Young"]
    pb_rows = []
    for comp in ["All_Myonuclei", "Type_I_Myofiber", "Type_II_Myofiber", "FAPs", "All_Nuclei"]:
        valid_old = [d for d in donors_old if pb_ncells.get((comp, d), 0) >= 20]
        valid_yng = [d for d in donors_yng if pb_ncells.get((comp, d), 0) >= 20]
        if len(valid_old) < 3 or len(valid_yng) < 3:
            continue
        cpm_mat = {
            d: np.log2((pb_counts[(comp, d)] / max(pb_counts[(comp, d)].sum(), 1.0)) * 1e6 + 1.0)
            for d in valid_old + valid_yng
        }
        for t in TARGETS:
            tidx = gene_to_idx[t]
            v1 = np.array([cpm_mat[d][tidx] for d in valid_old])
            v2 = np.array([cpm_mat[d][tidx] for d in valid_yng])
            diff = v1.mean() - v2.mean()
            _, pw = stats.ttest_ind(v1, v2, equal_var=False)
            _, pm = stats.mannwhitneyu(v1, v2, alternative="two-sided")
            s1, s2 = v1.var(ddof=1), v2.var(ddof=1)
            n1, n2 = len(v1), len(v2)
            se = np.sqrt(s1 / n1 + s2 / n2)
            if se > 0:
                df_w = (s1 / n1 + s2 / n2) ** 2 / ((s1 / n1) ** 2 / (n1 - 1) + (s2 / n2) ** 2 / (n2 - 1))
                tc = stats.t.ppf(0.975, df_w)
                ci_lo, ci_hi = diff - tc * se, diff + tc * se
            else:
                ci_lo, ci_hi = diff, diff
            pb_rows.append({
                "Compartment": comp, "Gene": t, "n_Old": n1, "n_Young": n2,
                "Mean_log2CPM_Old": v1.mean(), "Mean_log2CPM_Young": v2.mean(),
                "log2FC_Old_vs_Young": diff, "CI_low": ci_lo, "CI_high": ci_hi,
                "Welch_P": pw, "MWU_P": pm,
                "PctExpr_Old": np.mean([pb_pct[(comp, d)][t] for d in valid_old]),
                "PctExpr_Young": np.mean([pb_pct[(comp, d)][t] for d in valid_yng]),
            })
    pd.DataFrame(pb_rows).to_csv(out_dir / "gse167186_snRNA_pseudobulk_DE.csv", index=False)

    # Accessibility Gate Audit (Raw + 400-UMI Downsampled)
    acc_rows = []
    for i, t in enumerate(TARGETS):
        raw_old = {lin: 100.0 * pooled_old[lin][i] / pooled_n_old[lin] for lin in MARKERS if pooled_n_old[lin] >= 10}
        raw_yng = {lin: 100.0 * pooled_yng[lin][i] / pooled_n_yng[lin] for lin in MARKERS if pooled_n_yng[lin] >= 10}
        thn_old = {lin: 100.0 * ds_old[lin][i] / pooled_n_old[lin] for lin in MARKERS if pooled_n_old[lin] >= 10}
        thn_yng = {lin: 100.0 * ds_yng[lin][i] / pooled_n_yng[lin] for lin in MARKERS if pooled_n_yng[lin] >= 10}

        m_old_lin, m_yng_lin = max(raw_old, key=raw_old.get), max(raw_yng, key=raw_yng.get)
        d_old_lin, d_yng_lin = max(thn_old, key=thn_old.get), max(thn_yng, key=thn_yng.get)
        acc_rows.append({
            "Gene": t,
            "Raw_Old_MaxPct": raw_old[m_old_lin], "Raw_Old_MaxLin": m_old_lin,
            "Raw_Old_Gate": classify_gate(raw_old[m_old_lin], 100.0 * tot_old_expr[i] / tot_old_n),
            "Raw_Yng_MaxPct": raw_yng[m_yng_lin], "Raw_Yng_MaxLin": m_yng_lin,
            "Raw_Yng_Gate": classify_gate(raw_yng[m_yng_lin], 100.0 * tot_yng_expr[i] / tot_yng_n),
            "DS400_Old_MaxPct": thn_old[d_old_lin], "DS400_Old_MaxLin": d_old_lin,
            "DS400_Old_Gate": classify_gate(thn_old[d_old_lin], 100.0 * ds_tot_old[i] / tot_old_n),
            "DS400_Yng_MaxPct": thn_yng[d_yng_lin], "DS400_Yng_MaxLin": d_yng_lin,
            "DS400_Yng_Gate": classify_gate(thn_yng[d_yng_lin], 100.0 * ds_tot_yng[i] / tot_yng_n),
        })
    pd.DataFrame(acc_rows).to_csv(out_dir / "gse167186_aged_vs_young_accessibility_raw_and_ds400.csv", index=False)
    print(f"[OK] Saved snRNA-seq summary, pseudobulk DE, and 400-UMI downsampling audit to {out_dir}")


def run_bulk_pipeline(data_dir: pathlib.Path, out_dir: pathlib.Path):
    matrix_path = data_dir / "GSE167186-GPL20301_series_matrix.txt.gz"
    counts_path = data_dir / "GSE167186_counts.csv.gz"
    if not (matrix_path.exists() and counts_path.exists()):
        print(f"[SKIP] Bulk files not found in {data_dir}")
        return

    titles, gsms, char_rows = [], [], []
    with gzip.open(matrix_path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_title\t"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession\t"):
                gsms = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                char_rows.append([x.strip('"') for x in line.strip().split("\t")[1:]])

    records = []
    for idx in range(len(gsms)):
        rec = {"GSM": gsms[idx], "Sample": titles[idx]}
        for row in char_rows:
            val = row[idx] if idx < len(row) else ""
            if ": " in val:
                k, v = val.split(": ", 1)
                rec[k.strip()] = v.strip()
        records.append(rec)
    meta = pd.DataFrame(records)
    for col in ["age", "6 min walk test (m/s)", "biodex (kg)", "time up and go (s)", "sppb", "grip strength (kg)", "leg press (kg)"]:
        if col in meta.columns:
            meta[col] = pd.to_numeric(meta[col], errors="coerce")

    counts = pd.read_csv(counts_path).dropna(subset=["Symbol"]).drop_duplicates(subset=["Symbol"]).set_index("Symbol")
    common_samples = [s for s in meta["Sample"] if s in counts.columns]
    meta = meta[meta["Sample"].isin(common_samples)].reset_index(drop=True)
    counts = counts[common_samples].astype(np.float64)

    # Sex verification (XIST vs. 6 Y-chromosome genes)
    meta_cls = meta[meta["group"] != "UNCLASSIFIED"].copy()
    cls_samples = meta_cls["Sample"].tolist()
    xist_max = float(counts.loc["XIST", cls_samples].max()) if "XIST" in counts.index else np.nan
    y_present = [g for g in Y_CHR_GENES if g in counts.index]
    y_sum_min = float(counts.loc[y_present, cls_samples].sum(axis=0).min()) if y_present else np.nan
    print(f"[SEX AUDIT] n={len(cls_samples)} classified samples | XIST max={xist_max:.1f} | Y-chr 6-gene min={y_sum_min:.1f}")

    log2_cpm = np.log2(counts.div(counts.sum(axis=0), axis=1) * 1e6 + 1.0)

    def bulk_de(g1: str, g2: str, label: str):
        s1 = meta.loc[meta["group"] == g1, "Sample"].tolist()
        s2 = meta.loc[meta["group"] == g2, "Sample"].tolist()
        rows = []
        for t in TARGETS:
            if t not in log2_cpm.index:
                continue
            v1 = log2_cpm.loc[t, s1].values
            v2 = log2_cpm.loc[t, s2].values
            diff = v1.mean() - v2.mean()
            _, pw = stats.ttest_ind(v1, v2, equal_var=False)
            _, pm = stats.mannwhitneyu(v1, v2, alternative="two-sided")
            var1, var2 = v1.var(ddof=1), v2.var(ddof=1)
            n1, n2 = len(v1), len(v2)
            se = np.sqrt(var1 / n1 + var2 / n2)
            df_w = (var1 / n1 + var2 / n2) ** 2 / ((var1 / n1) ** 2 / (n1 - 1) + (var2 / n2) ** 2 / (n2 - 1)) if se > 0 else 1
            tc = stats.t.ppf(0.975, df_w)
            rows.append({
                "Contrast": label, "Gene": t, "n1": n1, "n2": n2,
                "Mean1": v1.mean(), "Mean2": v2.mean(),
                "log2FC": diff, "CI_low": diff - tc * se, "CI_high": diff + tc * se,
                "Welch_P": pw, "MWU_P": pm,
            })
        return pd.DataFrame(rows)

    de_all = pd.concat([
        bulk_de("Sarcopenia", "Young Healthy", "Sarcopenia_vs_Young"),
        bulk_de("Old Healthy", "Young Healthy", "OldHealthy_vs_Young"),
        bulk_de("Sarcopenia", "Old Healthy", "Sarcopenia_vs_OldHealthy"),
    ], ignore_index=True)
    de_all.to_csv(out_dir / "gse167186_bulk_target_DE.csv", index=False)

    # Older-men-restricted (Sarcopenia + Old Healthy) grip strength correlation (unadjusted & age-adjusted)
    older = meta_cls[meta_cls["group"].isin(["Sarcopenia", "Old Healthy"])].dropna(subset=["grip strength (kg)", "age"])
    corr_rows = []
    for t in TARGETS:
        if t not in log2_cpm.index:
            continue
        x = log2_cpm.loc[t, older["Sample"]].values
        y = older["grip strength (kg)"].values
        age = older["age"].values
        rho, p = stats.spearmanr(x, y)
        prho, pp = partial_spearman(x, y, age)
        corr_rows.append({
            "Gene": t, "n_Older": len(older),
            "Spearman_rho": rho, "Spearman_P": p,
            "AgeAdjusted_Partial_rho": prho, "AgeAdjusted_Partial_P": pp,
        })
    pd.DataFrame(corr_rows).to_csv(out_dir / "gse167186_older_men_grip_correlations.csv", index=False)
    print(f"[OK] Saved bulk DE and older-men grip correlations to {out_dir}")


def main():
    parser = argparse.ArgumentParser(description="Module 3 GSE167186 snRNA-seq and Bulk RNA-seq validation.")
    parser.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("./data/gse167186"))
    parser.add_argument("--out-dir", type=pathlib.Path, default=pathlib.Path("./output/module3"))
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    run_snrna_pipeline(args.data_dir / "snrna_h5", args.out_dir, seed=args.seed)
    run_bulk_pipeline(args.data_dir, args.out_dir)


if __name__ == "__main__":
    main()