# Accessibility-Gated Drug Repurposing Framework for Muscle Wasting

Reproducible analysis code and environment records accompanying the manuscript:

> **An Accessibility-Gated Drug Repurposing Framework for Muscle Wasting: Convergent Transcriptomic Evidence from Disuse Atrophy and Sarcopenia**

---

## Overview

This repository implements a five-module computational audit framework designed to prioritize and de-risk transcriptome-driven drug repurposing candidates across human immobilization/bed-rest disuse atrophy and age-related sarcopenia:

1. **Module 1 (Consensus Signatures):** Curation of 31 unique human skeletal muscle GEO datasets (35 non-overlapping contrasts) from MetaMEx v1 defining chronic exercise training (`S1`, 18 contrasts), nested resistance training (`S2`, 9 contrasts), disuse atrophy (`S3`, 6 cohorts), and isolated acute exercise (`S4`, 11 contrasts) via platform-specific probe mapping, `limma`/`DESeq2` differential expression, and Robust Rank Aggregation (`RobustRankAggreg`).
2. **Module 2 (Dual-Pathway Connectivity Mapping):** NIH SigCom LINCS (`l1000_cp`) signature reversal/mimicry screen with sign harmonization, cytotoxic triage (`307` non-cytotoxic compounds), and ranking by `Dual_score = s1_mimic + |s3_rev|` (restricted to `net_consistent = TRUE`).
3. **Module 3 & Module B (Single-Nucleus Target-Expression Detectability & Donor Sensitivity Audit):** Curated young-muscle snRNA-seq gating (`GSE167186`, `8,681` nuclei), marker-validated bed-rest deconvolution (`GSE113165`, `28` paired subjects / `56` biopsies), full 17-donor aged reprocessing (`55,380` QC nuclei), equal-weight per-donor medians/threshold counts, excluding-`HM23` aged re-audit, 17-donor leave-one-donor-out (LODO), and 5-seed `400`-UMI binomial thinning (seeds `42, 101, 202, 303, 404`).
4. **Module 4 (Network Topology & Structure-Based Docking):** STRING v12.0 protein interaction topology/enrichment and AutoDock Vina v1.2.7 docking + native-ligand redocking RMSD verification across nine human holo-PDB structures (`1FCY`, `5U3Q`, `1X7R`, `1Q5K`, `4KIK`, `9V8H`, `4LXZ`, `5EDU`, `2VQM`).
5. **Module 5 (External Replication, Cross-Tissue MR/Colocalization/SMR–HEIDI & Translational Audit):** External evaluation across `GSE111016`, `GSE1428`, `GSE111006`, `GSE111010`, and `GSE167186` bulk RNA-seq (`n = 72` men); two-sample drug-target MR (`eQTLGen` whole blood and exploratory `GTEx v8` skeletal muscle vs. UK Biobank ALM, right-hand grip strength, and usual walking pace), `±500 kb` `coloc.abf`, `SMR–HEIDI`, `SuSiE-coloc`, RDKit physicochemical/ADMET descriptors, and ClinicalTrials.gov v2 audit.

---

## Repository Structure

```text
.
├── README.md
├── LICENSE
├── .gitignore
├── sessionInfo.txt
└── scripts/
    ├── 01a_module1_microarray_deg_S1_S2.R               # Affymetrix/RefSeq/Brainarray probe mapping & limma DEG extraction (S1/S2)
    ├── 01b_module1_rnaseq_deg_GSE97084.R                # DESeq2 RNA-seq differential expression (GSE97084 resistance training)
    ├── 01c_module1_rra_consensus_signatures.R           # RobustRankAggreg consensus signature generation (S1/S2/S3)
    ├── 02a_module2_sigcom_lincs_query.R                 # NIH SigCom LINCS (l1000_cp) API query & directional filtering
    ├── 02b_module2_sign_fix_and_merge.R                 # S1/S2/S3 perturbation sign harmonization & Dual_score merge
    ├── 02c_module2_cytotoxic_triage.R                   # Antineoplastic/cytotoxic exclusion & 307-compound pool export
    ├── 02d_module2_top12_and_fig2.R                     # Top 12 candidate summary & Figure 2 generation
    ├── 03a_module3_gse167186_curated_atlas.R            # Curated 8,681-nucleus GSE167186 atlas & GSE113165 verification
    ├── 03b_module3_music_deconv_and_gating.R            # MuSiC + NNLS bed-rest deconvolution, paired DE & 20-target gating
    ├── 03c_module3_fig3.R                               # Figure 3 generation (deconvolution & target accessibility gate)
    ├── 03d_module3_gse167186_snrna_and_bulk.py          # 17-donor GSE167186 snRNA-seq QC/pseudobulk & bulk RNA-seq/clinical correlations
    ├── 03e_moduleB_donor_sensitivity_and_audit.R        # Per-donor medians, excluding-HM23, LODO, 5-seed 400-UMI thinning & GSE113165 audit
    ├── 04a_module4_string_ppi_enrichment.R              # STRING v12.0 PPI centrality & KEGG/GO-BP/Reactome enrichment
    ├── 04b_module4_fig4.R                               # Figure 4 generation (PPI network & enrichment bubble plot)
    ├── 04c_module4_vina_docking.py                      # AutoDock Vina v1.2.7 docking & native redocking RMSD validation (9 holo-PDBs)
    ├── 05a_module5_external_sarcopenia.R                # External sarcopenia cohorts (GSE111016 / GSE111006 / GSE111010)
    ├── 05b_module5_external_fig6.R                      # External validation visualization (GSE111016, n = 39)
    ├── 05c_module5_eqtlgen_mr_coloc.R                   # Primary eQTLGen blood drug-target MR (39 tests) & ±500 kb coloc.abf
    ├── 05d_module5_mr_coloc_fig7.R                      # MR forest plot, sensitivity & colocalization visualization
    ├── 05e_module5_gse1428_sensitivity.R                # Independent healthy muscle-aging cohort (GSE1428) sensitivity check
    ├── 05f_module5_gtex_muscle_mr_smr_heidi_susie.R     # Exploratory GTEx v8 skeletal muscle MR (15 tests), SMR–HEIDI & SuSiE-coloc
    └── 05g_module5_admet_clinical_audit.py              # RDKit ADMET/PAINS/QED descriptors & ClinicalTrials.gov v2 audit
```

---

## Public Data Sources

All input datasets are publicly available (no raw large matrices or `.h5` files are redistributed in this repository):

| Resource / Accession | Description | Used In |
| :--- | :--- | :--- |
| **MetaMEx v1** | Human skeletal muscle exercise & inactivity meta-analysis resource (31 GEO datasets, 35 contrasts) | Module 1 |
| **NIH SigCom LINCS (`l1000_cp`)** | 2021 chemical perturbation transcriptomic signatures | Module 2 |
| **NCBI GEO `GSE167186`** | Human vastus lateralis snRNA-seq (`GPL24676`, 17 donors) & bulk RNA-seq (`GPL20301`, `n = 72` men) | Modules 3, 5A, B |
| **NCBI GEO `GSE113165`** | Human bed-rest vastus lateralis bulk RNA-seq (28 complete pairs, `n = 56` biopsies) | Modules 1, 3, B |
| **NCBI GEO `GSE111016`, `GSE1428`, `GSE111006`, `GSE111010`** | Independent sarcopenia and healthy muscle-aging external cohorts | Module 5A |
| **STRING v12.0 & RCSB PDB** | Human PPI network and 9 holo crystal structures (`1FCY`, `5U3Q`, `1X7R`, `1Q5K`, `4KIK`, `9V8H`, `4LXZ`, `5EDU`, `2VQM`) | Module 4 |
| **eQTLGen & GTEx v8** | Whole-blood (`n = 31,684`) and skeletal-muscle (`n = 706`) cis-eQTL summary statistics | Module 5B |
| **UK Biobank (IEU OpenGWAS)** | ALM (`ebi-a-GCST90000025`), Right-Hand Grip Strength (`ukb-b-10215`), Usual Walking Pace (`ukb-b-4711`) | Module 5B |
| **ClinicalTrials.gov v2** | Clinical trial registration audit | Module 5C |

---

## Software Environment

All analyses were executed on **Windows 11 x64** (`x86_64-w64-mingw32/x64`):

* **R 4.6.2 (2026-10-29 ucrt):** `limma v4.0.0`, `edgeR v5.0.0`, `GSVA v3.0.5`, `pROC v1.19.1`, `MuSiC v1.0.0`, `nnls v1.6`, `TwoSampleMR v0.7.15`, `ieugwasr v1.2.1`, `coloc v5.2.3`, `susieR v0.14.2`, `ggplot2 v4.0.5`, `patchwork v1.3.2` (full manifest in `sessionInfo.txt`).
* **Python 3 & Docking:** `AutoDock Vina v1.2.7`, `RDKit`, `pandas`, `numpy`, `scipy`, `statsmodels`.

---

## Reproducibility Notes

* **Single-nucleus thinning & donor audit:** Run `scripts/03e_moduleB_donor_sensitivity_and_audit.R` to reproduce the unified `seed = 42` 400-UMI values (`S10A`), equal-weight donor medians/threshold counts (`S10D`), 340-row per-donor table (`S10E`), `GSE113165` 56-sample pairing audit (`S10F`), and 200-row 5-seed matrix (`S10G`) with `0/40` discrepancies.
* **MR & Fine-mapping:** `scripts/05c_module5_eqtlgen_mr_coloc.R` and `scripts/05f_module5_gtex_muscle_mr_smr_heidi_susie.R` require an active IEU OpenGWAS API token (`OPENGWAS_JWT`) and API-accessible or local 1000 Genomes Phase 3 EUR LD reference panels.

---

## Submission Filename Mapping

The supplementary tables and manuscript documents are deposited with the submission (not redistributed in this code repository). The working filenames used in the analysis map to the submission filenames as follows:

**Supplementary tables**

| Working filename | Submission filename |
| :--- | :--- |
| `Supplementary_Table1_Module1_Cohort_Audit.xlsx` | `Table S1 Cohorts.xlsx` |
| `Table1_Module2_Repurposing_Candidates.xlsx` | `Table S2 Drug Screening.xlsx` |
| `Supplementary_Tables_S2_S3_Module3.xlsx` | `Table S3 S4 Single Nucleus.xlsx` |
| `Supplementary_Tables_S4_to_S7_Module4.xlsx` | `Table S5 S8 Network Docking.xlsx` |
| `Tables_Module5_MR_ADMET_Evidence.xlsx` | `Table S9 S10 MR Validation.xlsx` |
| `Supplementary_Table_S10.xlsx` | `Table S11 Sensitivity HPA.xlsx` |

**Manuscript documents**

| Working filename | Submission filename |
| :--- | :--- |
| `Supplementary_Methods_GeroScience_Final.docx` | `Supplementary Methods.docx` |
| `Manuscript_GeroScience_Final(1).docx` | `Main Manuscript.docx` |
| `Cover_Letter_GeroScience_Final.docx` | `Cover Letter.docx` |

## License & Citation

This codebase is released under the **MIT License** (see `LICENSE`). If you use these scripts or workflows, please cite the accompanying manuscript and archived Zenodo snapshot (v1.0.0; DOI: [10.5281/zenodo.25453829](https://doi.org/10.5281/zenodo.25453829); Repository: https://github.com/coltttt113/muscle-wasting-repurposing).
