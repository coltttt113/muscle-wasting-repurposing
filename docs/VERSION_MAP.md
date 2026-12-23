# Version map

Use `reproduce/run_offline.R` first. It is the only combined workflow tested here. Do not run every historical script in filename order.

| Stage | Preferred source / audit version | What is excluded or conditional |
|---|---|---|
| Module 1 differential expression | `analysis/01_discovery/source/01a_module1_microarray_deg_S1_S2_REPRODUCED.R` + original RNA-seq and S3/S4 source scripts | Generic old GSE58249 branch fails. Local 01j replay is historical for that branch; use 01k independent history replay or repaired source. Do not combine duplicate outputs. |
| Module 1 RRA | `analysis/01_discovery/audit/01b_replay_signatures.R`, 01c and 01g sensitivities | Requires per-contrast archived DE tables; frozen RRA and ranked lists bundled for plots. |
| Module 2 | 02a–02d upstream provenance + `analysis/02_connectivity/02e_module2_selection_audit.R` (tested offline) | 02d curated list and its original plot are historical, not an automatic top-k screen. New Figure 2 comes from 06. |
| Module 3 | 03a/03b/03d/03e upstream + 03e local replay and 03f–03i audits | Original Figure 3 superseded. Old clinical association regression not independently reconstructed; HPA provenance not confirmed. |
| Module 4 | 04a upstream, 04d full historical audit; `reproduce/04_figure4_5.R` tested for frozen figures | Historical docking .py provided only for provenance; pose matching/geometry not independently verified. Do not execute as a validated dosing/binding method. |
| External cohorts | `05a-external-cohort-validation.R` | Older 05a files superseded; no GSE1428 result required for revised main evidence. |
| Blood MR | `05c-blood-cis-mr.R` | Earlier 39-test primary analysis superseded; current 36 primary, 36 strict LD, 36 wider window and 39 relaxed threshold tests. |
| GTEx muscle MR | `05f-gtex-muscle-mr.R` for exploratory muscle MR only | Its approximate SMR and preliminary SuSiE portions are not final SMR/HEIDI or reliable positive coloc claims. |
| ALM follow-up | `05g-alm-fine-mapping.R`, `05h-official-smr-heidi.R`, `05i-ld-diagnostics.R`, `05j-muscle-colocalization.R` | 05g creates input caches and preliminary SuSiE diagnostics; 05h runs official SMR/HEIDI; 05i assesses LD consistency; 05j runs the muscle eQTL colocalization prior grid. PPARG/PPARD SuSiE retry states retained. |
| Figures | `reproduce/03_figure3.R`, `04_figure4_5.R`, `06_final_figures.R` | Only these portable, audited-table figure entry points correspond to the revised manuscript. |

The CODE_MANIFEST enumerates source and release SHA-256 fingerprints. A path normalization or figure-output adaptation does not establish that a raw-data script was executed on a clean computer. The current raw-stage scripts are archived/provenance versions with their specific dependencies, not one continuous workflow.
