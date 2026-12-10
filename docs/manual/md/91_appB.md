# Appendix B. ERRORR examples with MF34 and MF40

The examples were run with NJOY2016-IAEA/NDS vers(05Dec26) on single evaluations from ENDF/B-VIII.1, except the `il0`=2 examples, which use ENDF/B-VIII.0 U-235 and U-238: in ENDF/B-VIII.1 the MF34 blocks with L=0 of these nuclides are numerically zero (below 10^−18^), so `il0`=2 would only add the MF33 term. All examples use the LANL 30-group structure (`ign`=3), the weight function `iwt`=6 and RECONR data at 0 K. The plots are made with COVR and VIEWR; in each plot the upper panel gives the group values, the left panel the relative standard deviation and the central panel the correlation matrix. The warnings printed in the plots come from the checks of Section 9.8 and report issues of the evaluated matrices.

## B.1 Laboratory Legendre moments with L=0 blocks (`il0`=1) and first inelastic level (`mt34`=51)

ENDF/B-VIII.1 U-238. The first ERRORR run gives the elastic moments a~1~ and a~2~ with the (0,l) blocks (`legord`=2, `il0`=1); the second one gives the laboratory μ̄ of the first inelastic level (MT254).

```
moder
 20 -21 /
reconr
 -21 -22 /
 'U-238 ENDF/B-VIII.1' /
 9237 0 /
 0.001 /
 0 /
errorr
 -21 -22 0 25 0 0 /
 9237 3 6 1 1 /
 0 0. /
 0 34 1 2 1 0. 0. 0 2 1 /
errorr
 -21 -22 0 26 0 0 /
 9237 3 6 1 1 /
 0 0. /
 0 34 1 1 1 0. 0. 0 51 /
covr
 25 0 31 /
 1 /
 1.e-5 /
 1 2 0 1 1 /
 9237 251 /
 9237 291 /
covr
 26 0 33 /
 1 /
 1.e-5 /
 1 1 0 1 1 /
 9237 254 /
viewr
 31 32 /
viewr
 33 34 /
stop
```

Listing, first run (extracts):

```
 mf34/mt02 sub-subsections used for mt251:  3 (lab, l=l1=1)
 l=0 sub-subsections processed (il0=1, blocks (0,l) of mt291):  3; largest |(0,0)| value 0.000E+00 (null by convention)
 il0=1: blocks (0,l), l=1 to  2 of mt291, cov(a_0,a_l(lab)), a_0 = relative magnitude of mt 2; largest |value| 2.146E-19
 eigenvalues of the joint correlation matrix (user groups) of mt291 (l=1 to  2;   36 entries with variance>0): min -7.888E-01, max  6.828E+00, negative   2
 ---message from cov34j---invalid covariance matrix (evaluation issue),
 eigenvalues of the correlation matrix (user groups) of mt 251 (  18 groups with variance>0): min  2.042E-01, max  3.979E+00, negative   0
```

Listing, second run (extracts):

```
 mf34/mt51 -> mt254 (mu-bar of mt51, laboratory system)
   level .............. qi=-4.49160E+04 eV; cm->lab mass ratio a(E)=awr*sqrt(1+(awr+1)*qi/(awr*E))
   mf4/mt51 ........... ltt=1, lct=2 (cm)
   mf34/mt51 .......... nl= 2, lct(1,1)=1 -> lab
   covariance ......... mf34 (1,1) in lab: relative covariance applied to the lab mu-bar
   weighting .......... a_l and mu-bar averaged with sigma(mt51)*phi in each union group
   mean (mt254) ....... path A: from mf4 and pendf, exact cm->lab
 eigenvalues of the correlation matrix (user groups) of mt 254 (  17 groups with variance>0): min -1.849E+00, max  9.757E+00, negative   2
 ---message from covout---invalid covariance matrix (evaluation issue),
```

Output tape 25 (extracts): the first LIST of MF3/MT291 (l=1) and the CONT records of the five blocks of MF34/MT291, (0,1), (0,2), (1,1), (1,2) and (2,2). The (0,l) values are of order 10^−20^.

```
 9.223800+4 0.000000+0          1          2         30          09237 3291    1
 2.864708-3 2.864823-3 2.865100-3 2.865849-3 2.868386-3 2.876563-39237 3291    2
 9.223800+4 2.360058+2          0          1          2          5923734291    1
 0.000000+0 0.000000+0        291          0          1         30923734291    2
 0.000000+0 0.000000+0        291          0          2         30923734291   75
 0.000000+0 0.000000+0        291          1          1         30923734291  148
 0.000000+0 0.000000+0        291          1          2         30923734291  221
 0.000000+0 0.000000+0        291          2          2         30923734291  294
```

COVR does not plot the (0,l) blocks of an `il0`=1 tape (message); they are part of the σ·a~l~ covariance of `il0`=2.

![](fig/appE/u238_81a_01.png){width=7.5cm} ![](fig/appE/u238_81a_02.png){width=7.5cm}

*Figure B.1a. MT251, laboratory μ̄ of the elastic scattering. Figure B.1b. MT291, a~1~ (block (1,1), equal to MT251).*

![](fig/appE/u238_81a_03.png){width=7.5cm} ![](fig/appE/u238_81a_04.png){width=7.5cm}

*Figure B.1c. MT291, block (1,2). Figure B.1d. MT291, a~2~ (block (2,2)).*

![](fig/appE/u238_81b_01.png){width=7.5cm}

*Figure B.2. ENDF/B-VIII.1 U-238, MT254: laboratory μ̄ of the first inelastic level (MT51). The MF34/MT51 matrix of the evaluation is not positive semi-definite (warning in the plot).*

## B.2 Covariance of σ·a~l~ (`il0`=2): ENDF/B-VIII.0 U-235

```
moder
 20 -21 /
reconr
 -21 -22 /
 'U-235 ENDF/B-VIII.0' /
 9228 0 /
 0.001 /
 0 /
errorr
 -21 -22 0 26 0 0 /
 9228 3 6 0 1 /
 0 0. /
 0 33 1 1 -1000 0. 0. 0 2 2 /
errorr
 -21 -22 0 27 26 0 /
 9228 3 6 0 1 /
 0 0. /
 0 34 1 2 1 0. 0. 0 2 2 /
covr
 27 0 31 /
 1 /
 1.e-5 /
 1 3 0 1 1 /
 9228 251 /
 9228 295 /
 9228 291 /
viewr
 31 32 /
stop
```

The first run gives a union grid of 574 groups. Listing of the second run (extract): relative standard deviation of S~0~ and S~1~ and fractions of the variance of S~1~ from the cross-section term (x), the cross terms (c) and the shape term (s) of Eq. (9.11).

```
 mt295: relative sd (%) of sigma*a_l and fractions of the variance
 (x: mf33 sigma term; c: cross terms (0,l); s: shape term (l,l)); l=0 is the mf33 sd
 group  lower energy   sd(l=0)   sd(l=1)  x(l=1)  c(l=1)  s(l=1)
    1   1.3900E-04     2.415     7.181   0.113   0.522   0.365
    2   1.5200E-01     2.259     6.631   0.116   0.612   0.272
    3   4.1400E-01     2.028     5.920   0.117   0.768   0.114
    4   1.1300E+00     1.708     5.818   0.086   0.796   0.118
    5   3.0600E+00     1.389     6.645   0.044   0.610   0.346
    6   8.3200E+00     1.153     5.680   0.041   0.835   0.124
    7   2.2600E+01     1.177     6.547   0.032   0.629   0.339
    8   6.1400E+01     1.169     7.076   0.027   0.530   0.443
    9   1.6700E+02     1.241     6.977   0.032   0.528   0.440
   10   4.5400E+02     1.548     7.127   0.048   0.498   0.454
   11   1.2350E+03     3.074     8.108   0.157   0.395   0.448
   12   3.3500E+03     4.295     9.149   0.224   0.324   0.451
   13   9.1200E+03     4.035     9.140   0.185   0.300   0.515
   14   2.4800E+04     2.683     7.771   0.117   0.269   0.614
   15   6.7600E+04     2.457     6.644   0.137   0.292   0.571
   16   1.8400E+05     2.710     5.980   0.207   0.303   0.491
   17   3.0300E+05     2.835     5.600   0.255   0.310   0.435
   18   5.0000E+05     2.867     5.508   0.272   0.311   0.417
   19   8.2300E+05     3.282     6.656   0.244   0.322   0.433
   20   1.3530E+06     3.911     8.437   0.215   0.332   0.453
   21   1.7380E+06     3.949     8.169   0.234   0.334   0.432
   22   2.2320E+06     3.593     7.188   0.250   0.329   0.421
   23   2.8650E+06     3.327     6.550   0.258   0.325   0.418
   24   3.6800E+06     3.282     6.141   0.286   0.367   0.347
   25   6.0700E+06     3.991     8.807   0.205   0.362   0.432
   26   7.7900E+06     4.196     8.972   0.219   0.372   0.409
   27   1.0000E+07     4.490     8.963   0.251   0.379   0.370
   28   1.2000E+07     4.615     9.198   0.252   0.368   0.380
   29   1.3500E+07     4.513     9.267   0.237   0.367   0.395
   30   1.5000E+07     4.404     9.212   0.229   0.375   0.397
 largest |fraction| of the l=1 variance from the cross terms:   0.835

```

![](fig/appE/u235_80_01.png){width=7.5cm} ![](fig/appE/u235_80_02.png){width=7.5cm}

*Figure B.3a. MT251, laboratory μ̄. Figure B.3b. MT295, S~0~ = σ~el~ (block (0,0)).*

![](fig/appE/u235_80_03.png){width=7.5cm} ![](fig/appE/u235_80_04.png){width=7.5cm}

*Figure B.3c. MT295, block (0,1). Figure B.3d. MT295, block (0,2).*

![](fig/appE/u235_80_05.png){width=7.5cm} ![](fig/appE/u235_80_06.png){width=7.5cm}

*Figure B.3e. MT295, S~1~ = σ~el~a~1~ (block (1,1)). Figure B.3f. MT295, block (1,2).*

![](fig/appE/u235_80_07.png){width=7.5cm} ![](fig/appE/u235_80_08.png){width=7.5cm}

*Figure B.3g. MT295, S~2~ = σ~el~a~2~ (block (2,2)). Figure B.3h. MT291, a~0~ = 1 (block (0,0): relative covariance of σ~el~).*

![](fig/appE/u235_80_09.png){width=7.5cm} ![](fig/appE/u235_80_10.png){width=7.5cm}

*Figure B.3i. MT291, block (0,1). Figure B.3j. MT291, block (0,2).*

![](fig/appE/u235_80_11.png){width=7.5cm} ![](fig/appE/u235_80_12.png){width=7.5cm}

*Figure B.3k. MT291, a~1~ (block (1,1)). Figure B.3l. MT291, block (1,2).*

![](fig/appE/u235_80_13.png){width=7.5cm}

*Figure B.3m. MT291, a~2~ (block (2,2)).*

## B.3 Covariance of σ·a~l~ (`il0`=2): ENDF/B-VIII.0 U-238

The input is that of Section B.2 with MAT 9237 and the U-238 evaluation on tape 20. The first run gives a union grid of 135 groups. In the resolved range below 61 eV the (0,l) blocks of this evaluation are zero, and the variance of S~1~ comes from MF33 and the shape term only.

```
 mt295: relative sd (%) of sigma*a_l and fractions of the variance
 (x: mf33 sigma term; c: cross terms (0,l); s: shape term (l,l)); l=0 is the mf33 sd
 group  lower energy   sd(l=0)   sd(l=1)  x(l=1)  c(l=1)  s(l=1)
    1   1.3900E-04     0.492     1.291   0.145   0.000   0.855
    2   1.5200E-01     0.496     1.692   0.086   0.000   0.914
    3   4.1400E-01     0.508     2.064   0.061   0.000   0.939
    4   1.1300E+00     0.545     2.073   0.069   0.000   0.931
    5   3.0600E+00     1.439     2.125   0.458   0.000   0.542
    6   8.3200E+00     3.965     4.441   0.797   0.000   0.203
    7   2.2600E+01     6.261     6.545   0.915   0.000   0.085
    8   6.1400E+01     3.506     5.570   0.396   0.295   0.309
    9   1.6700E+02     4.073    21.829   0.035   0.504   0.462
   10   4.5400E+02     4.022    14.567   0.076   0.498   0.426
   11   1.2350E+03     3.688     8.441   0.184   0.514   0.303
   12   3.3500E+03     3.834     6.248   0.377   0.408   0.215
   13   9.1200E+03     3.101     5.336   0.288   0.285   0.427
   14   2.4800E+04     2.339     4.979   0.212   0.265   0.523
   15   6.7600E+04     2.099     4.698   0.201   0.298   0.502
   16   1.8400E+05     2.292     4.898   0.220   0.276   0.504
   17   3.0300E+05     2.615     4.937   0.283   0.276   0.441
   18   5.0000E+05     3.123     4.702   0.444   0.299   0.257
   19   8.2300E+05     3.381     4.629   0.534   0.319   0.147
   20   1.3530E+06     3.376     5.881   0.330   0.338   0.332
   21   1.7380E+06     3.450     5.776   0.358   0.313   0.329
   22   2.2320E+06     3.648     7.673   0.226   0.337   0.437
   23   2.8650E+06     3.509     7.620   0.212   0.338   0.450
   24   3.6800E+06     3.445     7.931   0.189   0.361   0.450
   25   6.0700E+06     3.706     8.219   0.203   0.368   0.429
   26   7.7900E+06     3.937     8.422   0.219   0.384   0.398
   27   1.0000E+07     4.185     8.626   0.235   0.381   0.383
   28   1.2000E+07     4.182     8.717   0.230   0.367   0.403
   29   1.3500E+07     3.968     8.542   0.216   0.364   0.420
   30   1.5000E+07     3.934     8.348   0.222   0.372   0.406
 largest |fraction| of the l=1 variance from the cross terms:   0.514

```

![](fig/appE/u238_80_01.png){width=7.5cm} ![](fig/appE/u238_80_02.png){width=7.5cm}

*Figure B.4a. MT251, laboratory μ̄. Figure B.4b. MT295, S~0~ = σ~el~ (block (0,0)).*

![](fig/appE/u238_80_03.png){width=7.5cm} ![](fig/appE/u238_80_04.png){width=7.5cm}

*Figure B.4c. MT295, block (0,1). Figure B.4d. MT295, block (0,2).*

![](fig/appE/u238_80_05.png){width=7.5cm} ![](fig/appE/u238_80_06.png){width=7.5cm}

*Figure B.4e. MT295, S~1~ = σ~el~a~1~ (block (1,1)). Figure B.4f. MT295, block (1,2).*

![](fig/appE/u238_80_07.png){width=7.5cm} ![](fig/appE/u238_80_08.png){width=7.5cm}

*Figure B.4g. MT295, S~2~ = σ~el~a~2~ (block (2,2)). Figure B.4h. MT291, a~0~ = 1 (block (0,0): relative covariance of σ~el~).*

![](fig/appE/u238_80_09.png){width=7.5cm} ![](fig/appE/u238_80_10.png){width=7.5cm}

*Figure B.4i. MT291, block (0,1). Figure B.4j. MT291, block (0,2).*

![](fig/appE/u238_80_11.png){width=7.5cm} ![](fig/appE/u238_80_12.png){width=7.5cm}

*Figure B.4k. MT291, a~1~ (block (1,1)). Figure B.4l. MT291, block (1,2).*

![](fig/appE/u238_80_13.png){width=7.5cm}

*Figure B.4m. MT291, a~2~ (block (2,2)).*

## B.4 Radionuclide production (MF40): ENDF/B-VIII.1 In-115

In-115(n,n′)In-115m (MT4, IZAP=49115, LFS=1) and In-115(n,2n)In-114m (MT16, IZAP=49114, LFS=1). GROUPR gives the production cross sections from MF10 with card 9a (`mfd`=−1, then `10 MT IZAP LFS`); ERRORR reads each product from the GENDF section with the same IZAP and LFS. Without them ERRORR stops and names the GROUPR card to add.

```
moder
 20 -21 /
reconr
 -21 -22 /
 'In-115 ENDF/B-VIII.1' /
 4931 0 /
 0.001 /
 0 /
groupr
 -21 -22 0 -23 /
 4931 3 0 6 0 1 1 0 /
 'In-115 ENDF/B-VIII.1, LANL 30 groups' /
 0. /
 1.e10 /
 3 /
 -1 /
 10 4 49115 1 /
 -1 /
 10 16 49114 1 /
 0 /
 0 /
errorr
 -21 -22 -23 24 0 0 /
 4931 3 6 1 1 /
 0 0. /
 0 40 1 1 /
covr
 24 0 31 /
 1 /
 1.e-5 /
 1 2 0 1 1 /
 4931 4 /
 4931 16 /
viewr
 31 32 /
stop
```

Output tape 24 (extracts): MF1 (N1 = −14, MF40 tape), the first record of MF3/MT4 and the HEAD and first CONT of MF40/MT4 (IZAM = 49115.001, IZAP = 49115, LFS = 1).

```
 4.911500+4 1.139170+2          6          1        -14          04931 1451    1
 4.911500+4 49115.0010      49115          1         30          04931 3  4    1
 4.911500+4 49115.0010      49115          1          0          2493140  4    1
 0.000000+0 49115.0010          0          4          0         30493140  4    2
```

![](fig/appE/in115_01.png){width=7.5cm} ![](fig/appE/in115_02.png){width=7.5cm}

*Figure B.5a. MT4, In-115m production (IZAM 49115.001). Figure B.5b. MT16, In-114m production (IZAM 49114.001).*

