# 15. Other modules

| Module | Change |
|:--|:--------|
| PLOTR, VIEWR | Array sizes (`mmax` 50 000, `maxaa` 5×10^5^ / 5×10^6^, `lenxyz` 10 000), consistent between the two modules |
| LEAPR | Two write formats and an early return |
| SAMM | Precision of `bigeta`; background R-matrix (LRF=7, KBK > 0) |
| MATHM | New routine `eigsym` (eigenvalues of a symmetric matrix), used by ERRORR and COVR |
| UTIL | `sigfig` rounding; `openz` closes an open scratch unit; buffer checks of `loada`/`finda` |
| ENDF | `tpidio` rewinds the input tape before reading the tape identification |
| MAINIO | Units 5, 6 and 7 fixed (compiler portability) |
| ACECM, ACEPA, ACEDO | Size of the ACE array (`nxss` 5×10^7^ → 10^8^) and index formats (i9) |
