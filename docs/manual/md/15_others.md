# 15. Other modules

| Module | Change |
|:--|:--------|
| UNRESR | l=3 penetrability and phase shift of the ENDF-6 manual (Appendix D; the l=2 formulas were used); energy-dependent parameters interpolated with the INT law of the evaluation (forced to 2 before; PURR uses it) and with the end interval outside their grid (the previous values were kept); error for degrees of freedom above 4 and for more than 150 energies. Messages, values unchanged: σ~0~ plus the effective background ≤ 0; overlapping resonances, (⟨Γ⟩+Δ)/D > 0.3 for a significant sequence, where the ETOX method (isolated resonances) is not reliable at small σ~0~ and PURR should be used; parameters outside their grid; negative or NaN values |
| PLOTR, VIEWR | Array sizes (`mmax` 50 000, `maxaa` 5×10^5^ / 5×10^6^, `lenxyz` 10 000), consistent between the two modules |
| LEAPR | Two write formats and an early return |
| SAMM | Precision of `bigeta`; background R-matrix (LRF=7, KBK > 0) |
| MATHM | New routine `eigsym` (eigenvalues of a symmetric matrix), used by ERRORR and COVR |
| UTIL | `sigfig` rounding; `openz` closes an open scratch unit; buffer checks of `loada`/`finda` |
| ENDF | `tpidio` rewinds the input tape before reading the tape identification |
| MAINIO | Units 5, 6 and 7 fixed (compiler portability) |
| ACECM, ACEPA, ACEDO | Size of the ACE array (`nxss` 5×10^7^ → 10^8^) and index formats (i9) |
