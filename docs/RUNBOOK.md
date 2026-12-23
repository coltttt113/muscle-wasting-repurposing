# Runbook

## 0. Public code-only release: obtaining the data inputs

The current public repository contains analysis code, documentation, manifests and validation records, but **not** the 87 frozen derived files normally held under `data/` (approximately 17.5 MB). The offline workflow in Section 1 therefore cannot complete in a code-only clone until the matching `data/` snapshot is obtained from the authors or a later data release and restored at the repository root.

Expected subdirectories are `data/evidence/`, `data/module2_audit/`, `data/module3_plot/`, `data/module4_plot/`, `data/plot_inputs/` (including `signatures/`, `external/`, `mr/` and `module3/`) and `data/reference_outputs/`. Verify restored files against `validation/DATA_SHA256SUMS.tsv` and `DATA_MANIFEST.tsv`. Until the data are restored, the reports and pixel/table comparisons under `validation/` remain archived execution evidence; a missing-input error from `reproduce/run_offline.R` reflects the absent data snapshot, not a failure of the analysis code. The live/raw stages in Section 2 additionally require their own original inputs, external services and credentials as described.

## 1. Tested offline reproduction (recommended)
Run these commands from this repository's root, where README.md and the restored `data/` inputs are present (see Section 0; `data/` is not included in the code-only public release):

```
Rscript --vanilla environment/install_offline_dependencies.R
Rscript --vanilla reproduce/run_offline.R
```

The first command uses the network only if a required CRAN package is missing; skip it if already installed. The second runs entirely offline. It runs 00_check_frozen.R, 02e's independent selection audit, figure scripts 03/04/06, then compares generated derived tables with the frozen reference outputs. Output folders are created if needed. It writes only into reproduced/, not the source inputs.

RStudio equivalent: set the working directory to the extracted code-package root, install missing packages if needed, and execute `source("reproduce/run_offline.R")`. The runner launches separate Rscript processes for isolation. For a clean terminal, using Rscript as above is recommended.

`reproduce/04_figure4_5.R` recalculates network topology and archived enrichment hypergeometric arithmetic but does not redo GO/Reactome annotation retrieval or native redocking. It uses the verified retrospective table and explicitly fixes legend order to match the archived figure. `reproduce/06_final_figures.R` uses the reduced RDS where the Singapore 24 selected gene expression rows, cohort-group labels and archived signature scores are preserved. The compact data were generated with `reproduce/prepare_compact_external.R` from the prior plot-specific data; source RDSs are not required for the offline runner.

## 2. Raw-stage and historical audit source: separate scratch project
Use an empty scratch project separate from the manuscript/results directory. These scripts have independent dependencies. They can install packages, make network requests, and overwrite relative output names. Inspect headers and set working directory/inputs before execution. Keep outputs from distinct analytical versions separate.

### Discovery
- Starting sources for S1/S2, S3 and S4 are in analysis/01_discovery/source/. The repaired S1/S2 source includes the historical GSE58249 treatment-specific paired branch. 01c/01e are archived layer-specific RRA sources.
- To reproduce local microarray comparisons, create a scratch copy of analysis/01_discovery/replay, set BIOINFO_GEO_CACHE to the location of the previously downloaded GEO series matrices and GPL*.soft.gz files, and run 00_extract_platform_annotations.ps1 in PowerShell (explicit -Cache parameter). From that scratch replay folder run 01h, 01i, 01j and 01k; 01j's generic GSE58249 branch is known to fail and is NOT the final branch. 01k outputs the separately recovered historical arms in deg_S12_history. Supply BIOINFO_ARCHIVE_ROOT for 01l_compare_archive.R to compare with preserved historical deg_S12, deg_S3, deg_S4. It compares only available tables; verify counts against data/evidence/module1/contrast_inventory.tsv.
- The separate targeted count-matrix replay scripts 01d_GSE97084_raw_replay.R and 01f_GSE113165_raw_replay.R require archived GEO count files and metadata. Pass the original project-root path as the first argument from a new scratch output folder. For 01d, set MUSCLE_RNASEQ_SCRIPT to the full path of source/01b_module1_rnaseq_deg_GSE97084.R. The process does not rebuild counts from FASTQ.
- For 01b_replay_signatures.R, 01c_signature_sensitivity.R and 01g_GSE59088 sensitivity, the archive root must contain the 35 distinct DE tables (18 S1 including nested S2, six S3, eleven S4) and signatures/. Execute 01c beside 01b; 01c uses its helper definitions. The frozen audit tables are supplied for comparison, not as stand-ins for the per-contrast inputs.

### Connectivity
- 02a/02b/02c use signatures and original SigCom queries/results, and 02d contains the historical manual candidate list. Online services can change. The offline 02e reproduces exact historical direction and name exclusion logic, not a new manual selection.
- The independent audit expects the exact frozen files below under `data/`. In the code-only public release they are not bundled and must first be restored as described in Section 0:
```
Rscript analysis/02_connectivity/02e_module2_selection_audit.R data/plot_inputs/CMap_S1_S2_S3_merged_fixed.tsv data/module2_audit/Table1_NonCytotoxic_DualPathway_Pool.tsv data/module2_audit/Table1_Top12_Star_Candidates.tsv reproduced/module2
```

### Single nuclei and deconvolution
- Raw GSE167186 H5 and expression metadata plus GSE113165 series matrix/counts are not redistributed. The curated reference objects under sc_ref/GSE167186 and original module3_results, ModuleB_Audit_Outputs and older S10 workbook were required by the retrospective audits.
- 03e_replay_local_only.R takes the original source/03e_moduleB_donor_sensitivity_and_audit.R path, local H5 input directory (including GSE113165_series_matrix.txt.gz), and a NEW output directory. 03f takes the ModuleB directory, module3_results directory, new audit output directory and optional replay output.
- 03g takes the original project root and a new audit output directory; 03h uses the same root and reads 03g's MuSiC table in that audit folder. 03i takes the original ModuleB directory, historical S10 workbook, and audit output directory. This last script checks reported statistics; it does not refit all historical regression models.

### Network and docking
- 04a historical STRING/enrichment source requires external annotation resources. 04d_module4_audit.R from the historical module package requires inputs/ with original TSVs and the old workbook, plus clusterProfiler, org.Hs.eg.db and ReactomePA. That historical workbook with unverified contacts is not in this release. Use the portable plot replay instead to reproduce the archived Figure 4/5.
- 04c Python source is only a historical record. Original receptor/ligand PDBQT, output poses and logs must be recovered or re-generated and independently validated before claiming accurate pose recovery. No docking run is required for the frozen replay.

### External cohorts and genetics
- Copy the signature lists from data/plot_inputs/signatures to signatures/ in a new analytical project root before running 05a-external-cohort-validation.R. This stage requires GEOquery, limma, GSVA, pROC, annotation dependencies, and external cohort files/caches.
- Run 05c-blood-cis-mr.R from that analytical root after setting OPENGWAS_JWT securely in a local environment. This queries OpenGWAS using eQTLGen and GWAS IDs and creates module5_results_v3/mr/. Do not paste credentials into scripts or commit .Renviron. Network/API permissions and current data availability are required.
- 05f-gtex-muscle-mr.R requires completed 05c output, GTEx access and where applicable LD_BFILE/PLINK_BIN. Only its exploratory GTEx muscle MR output is retained as the main result; preliminary approximate SMR is not final.
- 05g-alm-fine-mapping.R requires 05c output, access to eQTLGen/GWAS summary data and compatible 1000 Genomes EUR LD files and PLINK; it also has tool-download/fallback paths. Prefer explicitly installed, verified tools and LD reference rather than automatic downloads; see environment variables in source.
- 05h-official-smr-heidi.R uses cached 05fB inputs, LD_tools/EUR.{bed,bim,fam} and archived official SMR 1.3.1 Windows zip. 05i-ld-diagnostics.R uses the same local LD data and cached locus summaries. M5_PROJECT and output variables allow explicit paths. 05j-muscle-colocalization.R retrieves nominal GTEx muscle data from the eQTL catalogue, or uses M5_MUSCLE_TSV/local cache and related summary inputs.
- No live MR, SuSiE, SMR, LD or GTEx runs are executed by the offline runner. Historic technical failures are preserved as statuses. Verify archive availability and data versions before any fresh analysis.

## 3. Verify before upload
Check `CODE_MANIFEST.tsv`, `DATA_MANIFEST.tsv`, `validation/` and the public-file `SHA256SUMS.tsv`. Hashes for the 87 currently undisclosed `data/` files are preserved separately in `validation/DATA_SHA256SUMS.tsv`. Confirm data-provider redistribution permissions and the final code license; the earlier MIT `LICENSE` file is retained unchanged pending author confirmation. Do not upload tokens, .Rhistory, large caches, original clinical spreadsheets, raw genotype files, or executables. Run the offline workflow on a separate machine with the complete `data/` snapshot if feasible. Any future archive should use an explicit new tagged revision and its own Zenodo deposit; the original v1.0.0 tag and DOI 10.5281/zenodo.25453829 remain tied to that earlier snapshot and are not reassigned to this branch.
