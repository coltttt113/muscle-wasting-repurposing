# Local verification report (2026-12-23)

| Check | Result |
|---|---|
| R syntax parse | 59 scripts, zero syntax errors |
| Python AST parse | 3 scripts, zero syntax errors |
| PowerShell syntax | validated separately (see PowerShell report) |
| Offline consistency assertions | 35 passed |
| Independent archived selection audit and regenerated reference tables | 9 comparisons matched (relative numeric tolerance 1e-12) |
| Main figures | all eight PDFs and PNGs generated |
| Pixel comparison against the audited PNG files | 8/8 same dimensions, pixel-identical |
| Credential/path scan | no matching personal path or likely credential-literal pattern |
| Full raw GEO / GWAS / LD rerun | not performed here |
| Remote repository update | not performed |

The first Figure 4 replay displayed the same data with reversed legend order; the portable figure source now explicitly orders the guides to match the archived figure. The archived Figure 4 and Figure 5 PNGs were exported at 220 dpi and the others at 300 dpi. Preserve the current audited PDF/vector output; if the target journal requires 300 dpi or higher raster exports, change only the export dpi at the submission-format stage. No new biological calculation is needed for that change.

The syntax checks do not imply every historical/online script can execute independently. Validation of the frozen inputs, figures and selected derived numerical checks is not a raw-data rerun. No result was changed to obtain a positive finding.

## Publication-format preparation (23 December 2026)

The current archive uses descriptive paths for seven genetics scripts and the historical archive. Thirteen active scripts had comments or diagnostic messages standardized. All 59 R files were parsed again, and all non-comment, non-string tokens matched their preceding versions. Sixteen changed string literals are confined to diagnostic messages, headings and file-reference error messages. Archived source scripts and analytical data remain byte-identical; the offline reproduction scripts are unchanged. The offline runner was executed again: 35 assertions and nine result-table comparisons passed, and all eight regenerated PNGs were pixel-identical to the audited reference figures. No new raw-data or live API analysis was undertaken. Original output paths and analysis-family identifiers remain stable.
