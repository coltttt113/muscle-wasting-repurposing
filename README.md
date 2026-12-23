# Integrating Human Muscle Transcriptomics and Genetic Associations to Prioritize Drug Repurposing Candidates for Muscle Wasting

Analysis code and supporting data accompanying the manuscript (23 December 2026). This is an exploratory, five-module drug-repurposing study, not a demonstration of clinical efficacy or target engagement.

## Reproducing the reported figures and derived results

The offline runner uses archived, derived study tables. It requires R with Cairo and the packages listed below, but does **not** query GEO, LINCS, STRING, GTEx or OpenGWAS, download raw data, or need an API token.

```sh
# From the extracted repository root:
Rscript --vanilla environment/install_offline_dependencies.R # Only if packages are missing; uses CRAN
Rscript --vanilla reproduce/run_offline.R
```

Outputs are written under `reproduced/` (gitignored). The runner checks the frozen results, recomputes the original Module 2 selection audit from the archived ranked inputs, recalculates designated topology and enrichment arithmetic, and redraws Figures 1–8. Figure 6 uses compact, plot-specific data including only the 24 discovery-selected genes in the Singapore cohort and archived signature scores and group labels for the three cohorts; no full expression matrix or original sample identifier is included in this figure input.

This runner is an **offline figure/derived-result reproduction**, not an end-to-end reanalysis from raw GEO data or live GWAS services. Separate analytical source and audit scripts are provided for that purpose with their original input requirements; see [Runbook](docs/RUNBOOK.md).

## Repository structure

| Path | Purpose |
|---|---|
| `analysis/01_discovery/` | Original differential expression, repaired GSE58249 branch, local replay and RRA audit scripts |
| `analysis/02_connectivity/` | Historical LINCS stages and executable selection audit |
| `analysis/03_single_nucleus/` | Single-nucleus/reference source, donor, depth and deconvolution audit scripts |
| `analysis/04_network_docking/` | Network/enrichment and historical docking source and audit |
| `analysis/05_external_genetics/` | Current external cohort, cis-MR, GTEx muscle MR and follow-up coloc/SMR/LD scripts |
| `reproduce/` | Offline audit and all main-figure entry points |
| `archive/` | Superseded historical source files retained for provenance; no longer recommended entry points |
| `data/` | Frozen plot inputs and reference/audit tables, not complete raw inputs |
| `environment/` | Historical session records and explicit offline dependency installer |
| `validation/` | Syntax and executed offline checks |
| `CODE_MANIFEST.tsv` / `DATA_MANIFEST.tsv` | Source provenance, file hashes, scope and version status |

## Analytical scope and interpretation

- **Discovery:** 31 distinct GEO accessions and 35 contrasts; S2 is nested within S1. Direction-specific RRA signatures have 150 genes per direction for S1–S3 and 100 for S4. The 33 microarray comparisons and two count-matrix comparisons were audited separately against the archived DE results. This is not raw CEL or FASTQ reprocessing.
- **Connectivity:** 339 compounds satisfying the joint eligibility criteria (nonmissing S1/S2 mimicry and S3 reversal extrema, positive mean S1, negative mean S3, and exclusion of BRD-prefixed names), 32 historical name-list exclusions, 307 retained; 12 manually curated compounds, five overlapping the pure score top 12. The selection is retrospective/manual and the name-list is not a safety assessment. GW-501516 is a mechanistic reference, not a recommended therapeutic.
- **Single-nucleus:** 20 nominated target transcripts, 15 retained after exploratory transcript-detection gating; five-seed and donor sensitivity reported. Deconvolution measures relative RNA mixtures, not measured absolute cell fractions or protein accessibility.
- **Network/docking:** STRING functional associations and archived enrichment, including HDAC-family sensitivity. Docking scores and reported 4/9 native pose-recovery results are historical only; original raw poses and contact geometry were not independently verified.
- **External/genetics:** Three external sarcopenia cohorts with heterogeneous AUCs. 36 primary blood cis-MR tests, one BH-FDR signal (GSK3B–ALM), no strong shared-signal regional colocalization among the ten estimated pairs. No muscle MR BH-FDR signal. Official SMR/HEIDI and SuSiE status remain separate; failed/unestimated analyses are not negative findings.

See [Data sources](docs/DATA_SOURCES.md) for accession IDs, [Version map](docs/VERSION_MAP.md) for preferred scripts, and [Release limitations](docs/LIMITATIONS.md) for analytical scope.

## Environment

The local verified offline run used R 4.6.2 on Windows with data.table, ggplot2, ggrepel, patchwork, pROC, scales and igraph; see `validation/offline_replay_sessionInfo.txt`. Historical online and raw-data stages require additional packages, external executables and the corresponding data snapshots. The repository includes recorded environments rather than a tested full-platform dependency lock; a different R/package/device version can affect graphics.

## Access, permissions and citation

No credentials, raw genotype files, full expression matrices of external cohorts, personal clinical files, or executables are bundled. Review the data-provider terms and author/coauthor approval before making the release public; see [release checklist](docs/RELEASE_CHECKLIST.md). A license is not newly assigned in this candidate: the former README stated MIT, but its bundled LICENSE file was absent. Confirm the original repository license/rights before applying it. Cite the accompanying manuscript once its final citation is available. This local archive has not been deposited or assigned a DOI.
