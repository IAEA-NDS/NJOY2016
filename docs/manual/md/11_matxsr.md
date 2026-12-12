# 11. MATXSR and WIMSR

## 11.1 MATXSR

MATXSR has no new input. The MATXS files keep the format of the TRANSX 2 manual; they are read by BBC 2.7 and TRANSX 2.17 as distributed with NJOY2016-IAEA/NDS.

- **Constant sub-blocks.** The fission and capture constant sub-blocks (10d) of the non-reference submaterials are stored as differences from the reference one, as the vectors and the matrix sub-blocks (MATXS format); differences below 10^−5^ of the reference value are set to zero. TRANSX results are unchanged.
- **Long records.** A first vector or band of 5000 words or more is written alone in its record, without an empty 7d/9d record before it (about 1000 groups or more).
- **Up to 9999 groups.** `nbmax` 2000 → 20000 (2500 groups wrote past the array), with an error message if the MF1/MT451 record is longer.
- **Names.** The triton continuum MT749/759 is named `tcn` (was `tcd`). The ASCII header is written without the 1p scale factor (group bounds were corrupted).

The 192 FENDL-3.2d MATXS files were checked against the GENDF and GAMINR tapes (46 552 items within 5×10^−6^).

## 11.2 WIMSR

- MT51–91 are treated as scattering; elastic correction σ~b~σ~s~/(σ~b~+σ~a~).
- WIMS-D Library Update Project conventions for WIMSD-5 libraries (`iverw`=5): fission and initialization fixes.
