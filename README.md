# Integrating Human Muscle Transcriptomics and Genetic Associations to Prioritize Drug Repurposing Candidates for Muscle Wasting

Analysis code and supporting data accompanying the manuscript (23 December 2026). This is an exploratory, five-module drug-repurposing study, not a demonstration of clinical efficacy or target engagement.

> **Current public-release scope:** this branch publishes analysis code, documentation, manifests and archived validation records only. The 87 frozen/derived data files normally held under `data/` are **not included** pending confirmation of their redistribution terms. The offline figure runner therefore cannot complete in a code-only clone until those data inputs are obtained and restored at the documented paths. See [Data availability, permissions and license](#data-availability-permissions-and-license) and the [Runbook](docs/RUNBOOK.md).

## Reproducing the reported figures and derived results

> **Data prerequisite:** the commands below require the archived derived tables under `data/`. Those inputs are absent from the current code-only public release; see [Data availability, permissions and license](#data-availability-permissions-and-license). The commands describe the intended complete environment and will not run end-to-end without the matching data snapshot. Archived execution evidence is retained under `validation/`.

The offline runner uses archived, derived study tables. It requires R with Cairo and the packages listed below, but does **not** query GEO, LINCS, STRING, GTEx or OpenGWAS, download raw data, or need an API token.

```sh
# From the extracted repository root:
Rscript --vanilla environment/install_offline_dependencies.R # Only if packages are missing; uses CRAN
Rscript --vanilla reproduce/run_offline.R
```

Outputs are written under `reproduced/` (gitignored). The runner checks the frozen results, recomputes the original Module 2 selection audit from the archived ranked inputs, recalculates designated topology and enrichment arithmetic, and redraws Figures 1–8. Figure 6 uses compact, plot-specific data including only the 24 discovery-selected genes in the Singapore cohort and archived signature scores and group labels for the three cohorts; no full expression matrix or original sample identifier is included in this figure input. This compact input is itself part of the excluded `data/` snapshot and is not present in a code-only clone.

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
| `data/` | Frozen plot inputs and reference/audit tables, not complete raw inputs. **Not included in the current code-only public release**; the 87 expected files, sizes and hashes are recorded in `DATA_MANIFEST.tsv` and `validation/DATA_SHA256SUMS.tsv` |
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

## Data availability, permissions and license

**Data availability.** The current public branch contains analysis code, documentation, manifests and validation records, but not the 87 derived data files normally held under `data/` (approximately 17.5 MB). These are frozen derived, plot-specific and audit tables rather than raw genotypes or full expression matrices, but their upstream sources (including GEO, LINCS/SigCom, STRING, GTEx, eQTLGen/OpenGWAS and related resources) may impose attribution or redistribution conditions. Publication of `data/` therefore remains pending data-provider and author/coauthor confirmation. Expected relative paths, sizes and SHA-256 hashes are preserved in `DATA_MANIFEST.tsv` and `validation/DATA_SHA256SUMS.tsv`; data obtained from the authors or a later data release should be restored at the same paths and verified against those hashes.

**Credentials and privacy.** No credentials, API tokens, `.Renviron` files, raw genotype files, full expression matrices of external cohorts, personal clinical files or executables are bundled. `OPENGWAS_JWT` is read only from the local environment when a live genetics script is explicitly run.

**License.** The existing MIT `LICENSE` file from the earlier public release is retained unchanged, including its copyright notice; this update does not change the copyright holder. The final license for the reorganized release and the redistribution terms for third-party/derived data still require author confirmation, and retaining the prior MIT text does not by itself clear those data terms. See the [release checklist](docs/RELEASE_CHECKLIST.md).

**Releases and DOI.** The original **v1.0.0** release (tag [`v1.0.0`](https://github.com/coltttt113/muscle-wasting-repurposing/releases/tag/v1.0.0), archived commit `b7b34bc`) was deposited on Zenodo and is assigned DOI **[10.5281/zenodo.25453829](https://doi.org/10.5281/zenodo.25453829)**. That DOI identifies the earlier v1.0.0 archived snapshot and **must not be described as the DOI of the reorganized update branch or its latest commit**. This pull request creates no new tag, release or Zenodo deposit. If the authors later choose to archive a merged version, it should use a deliberate new version tag and a separate Zenodo DOI.

**Citation.** Cite the accompanying manuscript using its final citation. Cite DOI 10.5281/zenodo.25453829 only when referring specifically to the original v1.0.0 archived snapshot.
