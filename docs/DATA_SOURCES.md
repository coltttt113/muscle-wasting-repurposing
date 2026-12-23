# Data sources and prerequisites

## Discovery GEO series

31 distinct public GEO accessions contributing 35 contrasts (see data/evidence/module1/contrast_inventory.tsv for the exact inventory and layer labels). S2 is a nested subset, not an independent cohort.

GSE104999, GSE106865, GSE111551, GSE113165, GSE117525, GSE14798, GSE14901, GSE16907, GSE1786, GSE19062, GSE20319, GSE21496, GSE23697, GSE24215, GSE27285, GSE27536, GSE28422, GSE33603, GSE41769, GSE43219, GSE43760, GSE43856, GSE47881, GSE48278, GSE58249, GSE59088, GSE59363, GSE72462, GSE8479, GSE9103, GSE97084

GEO entry point: https://www.ncbi.nlm.nih.gov/geo/ . Use the specific series matrices, supplementary count matrices, and original GPL probe annotation versions recorded by the scripts. Raw microarray scans and sequencing reads were not reprocessed in the archive workflow.

## Other data sources

| Source | Role / exact identifier |
|---|---|
| MetaMEx v1 and GEO | discovery curation |
| NIH SigCom LINCS | 2021 chemical perturbation release, l1000_cp |
| GSE167186 | human muscle snRNA reference and donor sensitivity |
| GSE113165 | bed-rest bulk muscle counts and paired deconvolution |
| GSE111016 / GSE111006 / GSE111010 | Singapore, Hertfordshire, Jamaica external cohorts |
| STRING v12.0, GO, KEGG, Reactome | historical functional association / enrichment |
| RCSB PDB and PubChem | nine historical holo structures, nominated ligands; pose files not recovered |
| eQTLGen whole blood | cis-eQTL exposure, eqtl-a- Ensembl IDs in target boundaries table |
| GTEx v8 skeletal muscle / eQTL Catalogue | exploratory tissue-specific genetic summaries |
| OpenGWAS ebi-a-GCST90000025 | appendicular lean mass (ALM) |
| OpenGWAS ukb-b-10215 | right hand grip strength |
| OpenGWAS ukb-b-4711 | usual walking pace |
| 1000 Genomes Phase 3 EUR | local LD reference, not bundled |

Use archived input snapshots where possible. Query endpoints can change, and their provider terms govern reuse. Frozen derived tables in this candidate are not a full raw-data mirror. Public availability does not by itself establish redistribution permission; verify before public release.
