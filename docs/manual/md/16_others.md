# 16. Other modules

| Module | Change |
|:--|:--------|
| PLOTR, VIEWR | Array sizes (`mmax` 50 000, `maxaa` 5×10^5^ / 5×10^6^, `lenxyz` 10 000), consistent between the two modules. VIEWR: a 2-d curve with more than 50 000 points is truncated with a message (NJOY2016 draws it wrong); on logarithmic axes the values that are zero or negative are not used for the automatic limits and are drawn below the frame, and limits that are not positive are an error (NJOY2016 does not end, or writes NaN); a constant curve has limits that are not equal |
| LEAPR | Two write formats and an early return |
| SAMM | Precision of `bigeta`; background R-matrix (LRF=7, KBK > 0) |
| MATHM | New routine `eigsym` (eigenvalues of a symmetric matrix), used by ERRORR and COVR |
| UTIL | `sigfig` rounding; `openz` closes an open scratch unit; buffer checks of `loada`/`finda` |
| ENDF | `tpidio` rewinds the input tape before reading the tape identification; `gral` (integral of a table interval): laws 3–5 exact to 10^−10^ (4×10^−5^ before); `terp1` and `gral`: an interval with laws 4 or 5 and a zero end point (or a change of sign) is taken as linear in x |
| MAINIO | Units 5, 6 and 7 fixed (compiler portability) |
| ACECM, ACEPA, ACEDO | Size of the ACE array (`nxss` 5×10^7^ → 10^8^) and index formats (i9) |
