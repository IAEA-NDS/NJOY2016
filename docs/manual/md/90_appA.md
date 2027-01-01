# Appendix A. Output formats

The records are written in the notation of the endf-parserpy recipes [3]: `[MAT, MF, MT/ C1, C2, L1, L2, N1, N2/ list] TYPE`, with `for … endfor` for repeated records and `SEND` for the end of a section. Only the sections that are new or changed are given; the others are as in the NJOY2016 manual [1].

## A.1 ERRORR output tape

The tape starts with MF1/MT451 as in NJOY2016 (`[MAT, 1, 451/ ZA, AWR, iverf, 0, -11, 0] HEAD` followed by the group bounds); the value −14 in N1 identifies an MF40 tape. Sections follow in ascending MF and MT.

### MF3 and MF34, Legendre moments (MT291–294) and σ·a~l~ (MT295–298)

| MT | Quantity | Reaction |
|:--|:--|:--|
| 251 | laboratory μ̄ (= a~1~) | elastic (MT2) |
| 254 | laboratory μ̄ | first inelastic level (MT51) |
| 291, 292 | a~l~, l = l~0~…`legord` | MT2, MT51 |
| 295, 296 | S~l~ = σ·a~l~ (barn), l = 0…`legord` | MT2, MT51 |

These MT numbers are not used by ENDF-6 nor by NJOY. MT293–294 and MT297–298 are reserved for MT52 and MT53 (not coded). l~0~ = 1, except with `il0`=2, where l~0~ = 0 (a~0~ = 1).

```
MF3/MT (291-298): one LIST per order
  for l = l0 to legord:
    [MAT, 3, MT/ ZA, 0.0, l, legord, NG, 0/ {value[l,g]}{g=1 to NG}] LIST
  endfor
  SEND

MF34/MT (251, 254, 291-298):
  [MAT, 34, MT/ ZA, AWR, 0, irelco, legord, NBLK] HEAD
  for each block (l, l1), l0 <= l <= l1 <= legord:
    [MAT, 34, MT/ 0.0, 0.0, MT, l, l1, NG] CONT
    for each row ig with nonzero values:
      [MAT, 34, MT/ 0.0, 0.0, NG2, IG2LO, NG2, ig/ {cov[ig,ig2]}{ig2=IG2LO to IG2LO+NG2-1}] LIST
    endfor
  endfor
  SEND
```

- For MT251 and MT254, L2 of the HEAD is 1 and NBLK = 1: the (1,1) block, as in NJOY2016.
- With `il0`=1 the (0,l) blocks, cov(a~0~,a~l~), come first; with `il0`=2 the (0,0) block too.
- `irelco` = 1: relative covariances (divided by the two group values); 0: absolute. For MT295–298 with `irelco`=0 the unit is barn².
- The last row of each block is written even when it is zero.

### MF3 and MF40, radionuclide production

```
for each product (MT, IZAP, LFS):
  [MAT, 3, MT/ ZA, IZAM, IZAP, LFS, NG, 0/ {sigma[g]}{g=1 to NG}] LIST
  SEND
  [MAT, 40, MT/ ZA, IZAM, IZAP, LFS, 0, NK] HEAD
  for k = 1 to NK:
    [MAT, 40, MT/ 0.0, IZAM1, MAT1, MT1, 0, NG] CONT
    rows as in MF34
  endfor
  SEND
endfor
```

IZAM is copied from C2 of the GROUPR GENDF section of the product: ZA·10+LFS, ZZZAAA.SSS, or −1 for fission products. IZAM1 is that of the second reaction (0 for an MF3 cross section). In NJOY2016 L1, L2 and IZAM1 were 0; one-product tapes are otherwise unchanged and older readers work with them.
