# Author checklist before public upload

- [ ] Confirm code release license and the rights of all authors/third-party material (the old README described MIT but no LICENSE file was present in the local release snapshot).
- [ ] Confirm each public-data provider's redistribution terms for derived aggregate tables and compact plot inputs. The full Supplementary Tables S1–S10 workbooks/TSV package is separate.
- [ ] Review README and code/data version map against the final submitted manuscript.
- [ ] Review Git changes before committing. Do not commit `.Renviron`, `.Rhistory`, `.RData`, personnel or patient records, access tokens, full raw/cache datasets, or executables.
- [ ] If possible, run the offline workflow from a clean checkout using recorded package versions. Review graphics and numeric validation.
- [ ] Add the final citation/DOI once known; create a Git tag only after final manuscript and figure checks.

This is a local, upload-ready draft package subject to author approval, not an already published code release.
