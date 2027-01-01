# 9. ERRORR

ERRORR is the module with the largest changes. Every covariance file is processed differently from NJOY2016.80: MF31 (ν̄), MF32 + MF33 (resonance parameters and cross sections), MF34 (angular distributions), MF35 (energy distributions) and MF40 (radionuclide production). The processed covariance matrices are checked, and new optional entries give Doppler-broadened resonance sensitivities, all the laboratory Legendre moments of an angular distribution, and the covariance of the Legendre components σ·a~l~ of the differential cross section. With the default input the output tape has the same sections and layout as in NJOY2016.80; the numbers change only where an issue was fixed.

**Infinite dilution only.** ERRORR gives the covariances of the infinitely dilute cross sections. It is not intended for the covariances of self-shielded cross sections: a GENDF tape given as input must have infinitely dilute averages (only its first σ~0~ is used), and the resonance covariances of MF32 are used accordingly (Section 9.4).

## 9.1 Summary of changes

| File | Issues fixed (always active) | New input |
|:--|:----------|:-----|
| All | Covariance sections taken from the tape, not only from the MF1/MT451 dictionary; union-group averages from the PENDF with Gauss–Legendre panels (the trapezoid was about 1 % high on the fusion tail of iwt=6); temperature and dilution of the GENDF and PENDF checked; relative covariances divided by σ·σ′ without the 10^−20^ floor; checks of every processed matrix and of every pair of reactions (Section 9.8); with both a PENDF and a GENDF tape, the PENDF shape inside each GENDF group normalized to the GENDF averages (Section 9.2) | `ireg`=1, 2 (card 7) |
| MF31 | ν̄ weighted with σ~f~·φ (it was φ); no GENDF tape required; spontaneous fission printed only | – |
| MF32 + MF33 | Total–partial terms of MT1; SAMMY (LRF=7) cross-reaction matrices (they were transposed), LCOMP=1 spin groups; resolved range: resonances of MF32 identified in MF2, all the sensitivities with the parameters of MF2 on a grid that resolves every resonance (Section 9.4); contribution of MF32 to MT3; covariances above the energy range of the derivation formulas; unresolved range: MF32 only where MF33 gives no variance, with the average parameters of MF2 (Section 9.4); MT1 derived from the MF33 partials when it is missing; relative sensitivities at the temperature of the run; group averages of the ERRORJ derivatives; step and grid of the resonance-energy derivative; scattering radius and NLS; SLBW (LRF=1) cross sections | `ndop`, `npg` (card 3) |
| MF34 | Covariance of the laboratory μ̄ (MT251) by any path: frame of MF34 (LCT) used, all Legendre orders and cross terms, weighting with σ~el~·φ, negative μ̄ kept; first inelastic level (MT51), its laboratory moments calculated at every energy | `legord` > 1, `mt34`, `il0` (card 7) |
| MF35 | χ at the incident energy `efmean`; zero-sum test; spectra from MF6 (LAW=1 and LAW=7); absolute values down to 10^−38^; χ of a GENDF tape on any user groups (Section 9.7) | – |
| MF40 | Several subsections (final states) per MT; product identification as in the GROUPR GENDF tape; flux of the groups without an MT1 record | – |

**MAT1 of the material itself.** ENDF-6 (Sections 33.3.1 and 40.3) says that MAT1=0 shall be used for the material itself. Some evaluations give their own MAT number in MAT1. NJOY2016.80 took these subsections as covariances with another material and, with `iread`=0, dropped them without a message, so their cross-reaction covariances were lost (for instance ENDF/B-VIII.1 Np-237, FENDL-3.2 O-17, JEFF-4.0 Be-9). MAT1 equal to the MAT being processed is now taken as MAT1=0 (MF31, MF33, MF34 and MF40), with a message giving the number of such subsections. The new cross-reaction blocks may show issues of the evaluation that were hidden before (JEFF-4.0 Be-9: negative variances of the derived elastic cross section above 3.7 MeV).

## 9.2 Input

New entries are marked with ►. All of them are optional and their default gives the NJOY2016.80 result with the issues fixed.

```
card 1   nendf npend ngout nout nin nstan
card 2   matd ign iwt iprint irelco
card 3   mprint tempin ►ndop ►npg
card 7   iread mfcov irespr legord ifissp efmean dap ►ireg ►mt34 ►il0
         (cards 4-6 for ENDF/B-IV, 8-13 as in NJOY2016)
```

**Card 2, `ign`.** `ign`=19 is the ECCO 33-group structure, as in GROUPR; `ign`=−1 reads the groups of the user (cards 12a and 12b) and adds the energies of the covariance file. The ERRORR chapter of the NJOY2016 manual still gives this second meaning to `ign`=19 in some places, but it was changed in NJOY2016.57. A message says it. NJOY2016.80 also imposed `iwt`=6 with `ign`=19; now the weight function asked for is used.
**Card 1.** For `mfcov`=31, `ngout`=0 is now allowed: ν̄ comes from MF1 and σ~f~ from the PENDF tape `npend`. For `mfcov`=34, `ngout` is optional for any MF4 representation.

ERRORR works on a union grid: the user groups plus all the energies of the covariance file. Even when GROUPR and ERRORR use the same groups, each user group is split into several union groups with different evaluated covariances, and the collapse to the user group weights them with σ·φ. With a GENDF tape alone, σ is taken constant in each GENDF group and φ proportional to the width of the union group: the group averages are exact, but the collapsed covariances are an approximation, poor where σ changes much inside a group (thresholds, resonances). For JENDL-3.3 U-238 in the LANL 30 groups (`iwt`=6, the data of NJOY test 17) the relative standard deviations differ from the PENDF ones by up to 39 % for MT102 and up to 89 % for the threshold reactions MT51–MT91; for the ENDF/B-VIII.0 U-235 laboratory μ̄ by up to 8 % (`iwt`=3). The tapes can be combined as follows (`mfcov`=33 and 34):

| Tapes given | Group averages | Weights inside the user groups |
|:--|:--|:--|
| PENDF only | PENDF | σ·φ of the union groups (exact) |
| GENDF only | GENDF | σ constant in each GENDF group, φ proportional to the width (NJOY2016 result); a message is given |
| PENDF + GENDF | GENDF | PENDF shape of σ and φ inside each GENDF group, normalized to the GENDF averages |

With both tapes (not with `iread`=2) the result equals the PENDF one within 10^−6^ when both tapes come from the same data and weight, and the group averages are those of the GENDF tape (for instance computed with another weight function). The PENDF tape should therefore always be given; MF31 follows the same rule (Section 9.3).

**Card 3** and **card 7** are read from their own line, so that the new entries never take the next card when the card has no `/`. Values that are not given keep their defaults.

- `ndop` — Doppler broadening of the MF32 sensitivities (Section 9.4). 0: sensitivities at 0 K, relative covariance at 0 K (default). > 0: sensitivities broadened to `tempin` with the free-gas kernel of BROADR, extended to ± `ndop` Doppler widths. < 0: `ndop`=6, `npg`=20.
- `npg` — minimum number of integration points per group when `ndop` > 0 (default 20, at most 100).

**Card 7.**

- `legord` — for `mfcov`=34, the highest laboratory Legendre order of the output. 1 (default) gives MT251, the laboratory μ̄, as in NJOY2016. > 1 adds the moments a~l~, l = 1…`legord`, and all their covariance blocks (MT291). `ifissp` is not used for `mfcov`=34.
- `ireg` (8th entry) — 0: invalid matrices are reported only (default). 1: the joint matrix of the independent reactions (`mfcov`=31, 33, 40) or of the Legendre orders (`mfcov`=34) is regularized by an eigenvalue shift. 2: the same matrix is replaced by its nearest correlation matrix (Section 9.8, Example 9.5). Not applied for `mfcov`=35. Whatever `ireg`, the correlations |r| > 1 between every pair of reactions are listed.
- `mt34` (9th entry) — reaction of MF34 to process: 2 (elastic, output MT251, default) or 51 (first inelastic level, output MT254).
- `il0` (10th entry) — use of the MF34 blocks with L=0 (magnitude–shape covariances): 0 not used (default); 1 the (0,l) blocks are written in MT291; 2 covariance of σ·a~l~ (Section 9.6), which needs two ERRORR runs.


## 9.3 MF31: ν̄ covariances

The group ν̄ and its covariance are averages weighted with σ~f~(E)φ(E), as the multigroup ν̄ of GROUPR:

$$\bar{\nu}_G=\frac{\int_G \nu(E)\,\sigma_f(E)\,\phi(E)\,dE}{\int_G \sigma_f(E)\,\phi(E)\,dE}. \qquad (9.1)$$

NJOY2016.80 used φ alone from the union grid to the user groups; for ENDF/B-VIII.1 U-235 MT456 the elements of the matrix differed by up to 5.4 %. Three combinations of tapes are possible:

| Tapes given | Group ν̄ | Weight inside the user groups |
|:--|:--|:--|
| GENDF only | GENDF | σ~f~ of the GENDF, constant in each GENDF group (NJOY2016 result) |
| GENDF + PENDF | GENDF | σ~f~·φ from the PENDF and MF1 |
| PENDF only | MF1 and PENDF, Eq. (9.1) | σ~f~·φ from the PENDF and MF1 |

The PENDF path is exact. A GENDF tape should have the ERRORR groups. For spontaneous fission (no energy dependence) ν̄ and its relative standard deviation are printed, and no multigroup output is written.

## 9.4 MF32 + MF33: resonance parameters and cross sections

### Relative sensitivities at temperature

The covariance of the group cross sections due to the resonance parameters p~i~ is the sandwich product

$$\mathrm{cov}(\sigma_G,\sigma_{G'})=\sum_{i,j}\frac{\partial\sigma_G}{\partial p_i}\,\mathrm{cov}(p_i,p_j)\,\frac{\partial\sigma_{G'}}{\partial p_j}. \qquad (9.2)$$

The derivatives are computed from MF2 at 0 K by both methods of NJOY (ERRORJ for LRF=1–3, SAMMY for LRF=7). In NJOY2016.80 the ERRORJ derivatives at 0 K were divided by the group cross sections at `tempin`, and the SAMMY ones by the resonance cross section without the MF3 background. With `ndop`=0 (default) the relative sensitivity is now the 0 K one in both methods, with the background included,

$$S_{G,i}=\frac{p_i}{\sigma_G(0)}\,\frac{\partial\sigma_G(0)}{\partial p_i}, \qquad (9.3)$$

and the relative covariance is that of 0 K. A message gives the groups where σ~G~(`tempin`)/σ~G~(0) differs from 1 by more than 1 %.

### Doppler-broadened sensitivities (`ndop` > 0)

With `ndop` > 0 the derivatives are broadened to `tempin` with the free-gas kernel K(E,E′) of BROADR. Instead of broadening each derivative, the group weight is broadened once (adjoint form):

$$W_G(E')=\int_G \phi(E)\,K(E,E')\,dE,\qquad \frac{\partial\sigma_G}{\partial p_i}=\frac{\int W_G(E')\,\frac{\partial\sigma(E')}{\partial p_i}\,dE'}{\int_G\phi(E)\,dE}. \qquad (9.4)$$

W~G~ is integrated with 6-point Gauss–Legendre in √E over sub-intervals of one Doppler width; the kernel extends to ± `ndop` Doppler widths around each group bound, with at least `npg` points per group. As in BROADR, the kernel is applied only up to the top of the resolved range (largest EH of the LRU=1 ranges, at most 6.5 MeV): above it the data are not pointwise, and their temperature effects belong to UNRESR and PURR.

The method was checked against brute-force derivatives (a resonance parameter changed in MF2, then RECONR, BROADR and GROUPR at the same temperature) for 263 cases of 12 nuclides at 0–1200 K.

### Resolved range: sensitivities to the parameters of MF2

The covariances of the group cross sections are

$$\mathrm{cov}(\sigma_{x,g},\sigma_{y,g'})=\sum_{i,j}\frac{\partial\sigma_{x,g}}{\partial p_i}\,\mathrm{cov}(p_i,p_j)\,\frac{\partial\sigma_{y,g'}}{\partial p_j}, \qquad \text{added to those of MF33 (ENDF-102, Section 32.3, item 3c).}$$

In the range of the formalisms LRF=1, 2 and 3 (LCOMP=0, 1 and 2; LRF=7 uses the SAMMY routines) the sensitivities are calculated as follows:

- **Identification.** Every resonance of MF32 is found in MF2 by its energy (relative difference 10^−5^, ENDF-102, Section 32.3) and J, by l when MF32 gives it, and by the closest widths when several resonances of MF2 agree; two resonances of MF32 never take the same one of MF2. The previous search stopped at the first resonance with the same energy and J: resonances given with the same energy in two l-values took the parameters of the wrong one (Pb-208, Ne-22, Y-89, Ti-49).
- **Parameters.** All the parameters, and AP, NAPS, SPI and AWRI, are those of MF2. MF32 gives only the uncertainties and the correlations.
- **Resonances of MF32 that are not in MF2.** ENDF-102 asks for the same energy in both files. Where it is not, the only reason that leads to a rule is rounding, or a former version of the same set: the nearest resonance of MF2 with the same J (and l, when MF32 gives it) that is not used is taken, when it is closer than half the distance of that resonance to its neighbours of the same J (and l), and than half its energy; of two resonances of MF32 near the same one, the closest. The others are left out, because they have no effect on the cross sections, which are calculated with MF2. Messages give both numbers, and the bound levels among those left out (their uncertainty near thermal is not used); the listing gives every resonance. Cases: U-236, Pu-238, Am-243 and Sm-151 of JEFF-4.0 and Np-237 of JENDL-5 (rounded or older energies; 44 of the 356 resonances of Am-243, and one of Np-237, have none near) and Ce-140 of JEFF-4.0 (a resonance given twice, with two spins). NJOY2016 takes them as isolated resonances with the parameters of MF32 for LCOMP=0, and stops for LCOMP=1 and 2.
- **Cross sections.** The sensitivities are derivatives of the cross section with all the resonances of the same l, J and channel spin, so the interference between levels is included for every LCOMP (it was not for LCOMP=0).
- **Energy grid.** The derivative of a narrow resonance with respect to its energy or widths changes sign inside the resonance. The common grid of every (l, J) group has steps of 1/6 of the width at the centre of each resonance, growing with the distance; the resonance that is perturbed has steps of 1/50 of its width within 20 widths. With LRF=1 and 2 the level shift of a bound level (E~r~ < 0, l > 0) can produce a narrow peak at a positive energy, where E~r~′(E) = E; the grid has energies there too (seven files with MF32: Ar-36, Ar-39, Xe-135m and O-17 of JEFF-4.0; Pm-144, Pm-146 and Tb-158 of ENDF/B-VIII.1). With LRF=3 two levels of the same l and J closer than their widths give one broad and one narrow pole of the collision matrix, and the capture has a peak with the width of the narrow one (Kr-86 of JEFF-4.0: neutron widths of 1260 and 2140 eV at 567.3 and 567.5 keV, narrow pole of 11 eV); the grid has energies at the narrow poles. The energies are symmetric around the perturbed resonance, because the derivative with respect to E~r~ is the difference of two nearly equal lobes: its integral is about Γ/E~r~ of one of them. The group averages are the exact integrals of these linear tables.
- **Scattering radius.** The contribution is the derivative (a central difference of at most 1 % of the radius) times the uncertainty. With NAPS=0 the uncertainty of AP does not change the penetrability radius. 79 files of JEFF-4.0 give DAP equal to AP, probably AP written in the place of DAP (in the other files DAP is 10 % of AP or less, with few exceptions). The value of the file is used, as the format says: their elastic uncertainties are of about 200 % at low energy (P-33: 233 %; before, 676 %, calculated with twice the radius). A message says it, and *dap* of card 7 replaces the value of the file (P-33 with *dap*=0.05: 11.7 %).
- **Correlation records outside the matrix.** Records of LCOMP=2 with an index larger than the number of parameters (14 files of JEFF-4.0) are not used, with a message.
- **Groups.** User groups that end inside the resonance range are allowed.

The method was compared with an independent calculation of the same expression (derivatives of the MF2 cross sections on their own grids, programmed apart) in the files with resolved MF32 of ENDF/B-VIII.1, JEFF-4.0 and JENDL-5: 635 files, all the pairs of MT1, MT2, MT18 and MT102. The largest difference, relative to the product of the standard deviations, is below 0.1 % in 619 files and below 2 % in all of them. Relative standard deviations before and after:

| Material, reaction, energy | Before | This version |
|:--|:--|:--|
| Pb-208 (ENDF/B-VIII.1), MT2, thermal | 2.25 % | 0.175 % |
| V-49 (ENDF/B-VIII.1), MT2, thermal | 116 % | 82.3 % |
| P-33 (JEFF-4.0, DAP = AP), MT2, thermal | 676 % | 233 % |
| Ne-22 (JEFF-4.0), MT102, 15–25 keV | 18.7 % | 4.32 % |
| Pu-240 (JENDL-5), MT18, below 0.1 eV | 23.6 % | 21.2 % |
| Pt-192 (JEFF-4.0, 1825 resonances) | stop | processed (6 min) |

### Nonelastic cross section and charged-particle channels

- **MT3.** MF32 is added to the covariances of MT3 (nonelastic) as the sum of fission and radiative capture, in both resonance ranges. Before, only MT1, MT2, MT18 and MT102 received it, and the uncertainty of MT3 was that of MF33 alone, which is zero in the resonance range of most evaluations (Pt-194 of JEFF-4.0).
- **LRF=7 with charged particles.** When MF33 gives the covariances of the total channel (MT103–MT107) and not of the levels, the contribution of the level channel of MF2 is added to the total channel.

### Energies outside the derivation formulas

**Pairs of reactions.** The covariances of two reactions of the same material are used once. ENDF-102 (Section 33.3.1) says that only the subsections with MT1 ≥ MT need to be given. The other order is not forbidden, but MT1 ≥ MT is the recommended practice, and most processing codes assume it. A pair given only with MT1 < MT is used, transposed; a pair already read, in either order, is not used again. A message gives the number of both. Np-237 of ENDF/B-VIII.1 and JEFF-4.0 gives 22 pairs with MT1 < MT: the correlations of MT1 with the partials were zero (total–capture 0.91 now). Be-9 of JEFF-4.0 gives 130 pairs in both orders, and they were added twice (correlations two times too large; elastic scattering at 1.35–20 MeV 1.26 % instead of 1.15 %).

A reaction may be derived in MF33 from others by formulas (NC sub-subsections, LTY=0) valid in an energy range. The covariances of all the reactions above the highest range were lost: the relative standard deviation of the fission cross section of Pu-240 (JENDL-5) above 20 MeV was 0.02 %, and is now 3.1 %, the value of MF33. The same was found in the fission of U-235, U-238, Pu-239 and Pu-241 of JENDL-5 and in U-233 of JEFF-4.0.

ENDF-102 (Section 33.2) asks for formulas whose components have their own covariance data. In five files a component is itself derived in the same energy range, and it entered with zero covariance (the same in NJOY2016.80). The formula is now expanded until all its components have their own data, because a formula means that the evaluator wants the covariances *as if this expression were valid*. Only the coefficients that combine the covariances change; the cross sections are those of the PENDF or GENDF tape. A message gives the reaction, the component and the energies; two formulas that need each other are an error. Elastic scattering of Pb-204 (ENDF/B-VIII.1) at 6.5–8 MeV: 8.1 % before, 10.0 % now. In O-16 of ENDF/B-VIII.1 the formula of MT1 (MT2 + MT800 up to 150 MeV) is not the sum of the open reactions: the covariances of MT4 and MT5 that depend on it are not reliable (evaluation issue).

**Reactions of MF33 without MF3.** Cl-35, Cl-37 and Cr-50 of JEFF-4.0 give covariances for reactions that have no cross section in MF3 (12, 13 and 1 reactions). With a PENDF tape ERRORR stopped (the same in NJOY2016.80). Now they are treated as with a GENDF tape: zero cross section, zero covariances and a message for each reaction; the rest of the file is processed. The reaction is not removed, because a formula may use it (MT22 in the MT4 of Cr-50).

**Components of the formulas without covariances.** If a component of a formula (LTY=0) has a cross section but no covariances in the file, or if its MT is not an integer, ERRORR stops: taking the component as zero would give wrong uncertainties of the derived reaction. All these components are now listed (before, only the first one), and an MT such as 1.02 is no longer rounded to MT1 without a message. The only case in ENDF/B-VIII.1, JEFF-4.0 and JENDL-5 is Fe-57 of JEFF-4.0: MT3, 22, 28 and 107 are not in its MF33 and MT102 is written 1.02. The reactions without formulas can still be processed with `iread`=1 (MT16, 51, 91, 102 and 103 of Fe-57).

**Other corrections of the same review** (the first four are also in NJOY2016.80):

- Weight function `iwt`=9 and 10: up to 20 MeV as in GROUPR; it ended at 17 MeV, and with a PENDF tape the groups above had zero cross sections and covariances (Fe-56, 17.33–19.64 MeV, elastic scattering 0 instead of 0.98 b).
- More than 2501 groups with MF32: the run ended in a crash.
- GENDF tape with the sections in any order: the sections that came after a file with a higher number were lost (`6 2/` before `3/`: all the cross sections zero; `3 251` after `6 2/`: stop).
- GENDF tape finer than the user groups: flux of the whole user group in the group that contains a threshold (Al-27 inelastic scattering: 1.43 times the right value in one group) and μ̄ of MT251 weighted with σ·φ (1.3 % in O-16).
- Listing of the contribution of MF32: the pairs elastic–fission, elastic–capture and fission–capture were wrong or missing (the output tape was right).
- MF33 subsections in any order of MT1. A reaction given twice in a formula: the coefficients are added.

**Reactions chosen by the user (`iread`=1).** As in NJOY2016.80, the formulas of the file (NC sub-subsections with LTY=0) are not used: the user must ask for all the reactions of the formula and give the energy ranges and coefficients (cards 8–9), in increasing order of MT. A reaction that the file derives with a formula, asked without it, has zero covariances in that range: 280 of the 919 files with MF33 of ENDF/B-VIII.1, JEFF-4.0 and JENDL-5 have one (mostly MT4, MT1 and MT2). ERRORR now gives a message with these reactions and lists their formulas; with `iread`=0 the formulas are used.

**Data that are not coded.** ERRORR now stops with a message, instead of giving wrong numbers, for: formulas with LTY=1, 2 or 3 and weights of the standard different from 1; MF34 with LB=0 or 8 in the centre-of-mass system; MF34 with missing (*l*, *l*~1~) blocks when `il0`≥1; more than one LRF=7 range or isotope in MF32; an unresolved range of MF2 before the range of MF32 of another isotope; user coefficients (card 9) with a non-zero coefficient of the derived reaction itself. No file of ENDF/B-VIII.1, JEFF-4.0 or JENDL-5 has them.

### Unresolved range: MF33, and MF32 only where MF33 is zero

ENDF-102 (2023), Section 32.3 ("Obtaining Cross Section Covariances From File 32 and File 33", p. 271), treats the two resonance ranges in a different way:

- **Resolved range** (item 3c): the covariances derived from MF32 are summed with those of MF33. ERRORR always does it.
- **Unresolved range** (item 4): MF33 represents the covariances of the average cross sections at infinite dilution (4a); the parameter covariances of MF32 are combined with it to obtain the covariances of self-shielded cross sections (4b). Section 32.1 (p. 251) asks for the unresolved range to be given entirely by MF33, unless self-shielding is of practical significance.

This agrees with the meaning of the flag LSSF of MF2 (Section 2.3.1, p. 78). With LSSF=1 MF3 is the whole dilute cross section and MF2 serves only for the self-shielding factors, so the dilute cross section does not depend on the unresolved parameters.

The rule of ERRORR, energy by energy and reaction by reaction (MT2, MT18, MT102), is:

| MF33 in the unresolved range | Covariance of the group cross sections |
|:------|:-----|
| gives a variance | MF33 alone |
| zero, or no section | MF32, the only information of the evaluation |

MT1 is the sum of its parts, except where MF33 gives MT1 itself. A reaction that MF33 derives by a formula (NC sub-subsections, LTY=0) follows the same formula with the parts of MF32. Sub-subsections with LB=8 or LB=9 (short-range components) do not count as a variance. A message and a table in the listing give the reactions and the fraction of the range where MF32 is used.

The relative covariances of MF32 are those of the average parameters of MF2 (Section 32.2.4), which may depend on energy. The sensitivities are therefore calculated with the parameters of MF2, by central differences,

$$\frac{\partial\sigma_x}{\partial\ln p}=\begin{cases}\dfrac{\partial\sigma_x^{\mathrm{MF2}}}{\partial\ln p} & \text{LSSF}=0\\ \sigma_x^{\mathrm{MF3}}\,\dfrac{\partial\ln\sigma_x^{\mathrm{MF2}}}{\partial\ln p} & \text{LSSF}=1\end{cases} \qquad (9.5)$$

with the same average cross sections, interpolation laws and competitive widths as RECONR, PURR and UNRESR. The sequences of MF32 are found in MF2 by l and J; an l-block with a J that is not in MF2 is taken in the order of MF2, with a message.

**Difference with NJOY2016.80.** NJOY2016.80 and the earlier versions of this code do not read LSSF, always add MF32 to MF33 in the unresolved range, and take the parameters written in MF32. In ENDF/B-VIII.1 and JEFF-4.0:

| Case | MF32 always added, parameters of MF32 | This version |
|:------|:-----|:-----|
| Eu-153 (JEFF-4.0), MT2, 197–935 eV | 37 000 % | 26 % (MF33) |
| Eu-153 (JEFF-4.0), MT102, 197–935 eV | 15.7 % | 10.5 % (MF33) |
| Th-232, MT102, 4–8.9 keV (only in MF32) | 1.51 % | 1.54 % (MF32) |
| Rh-103 (ENDF/B-VIII.1), MT102, 8–12 keV (only in MF32) | none in NJOY2016.80 (SAMMY method) | 4.3 % (MF32) |

**Open point.** The manual does not say literally that MF32 is not added at infinite dilution, nor what to do where MF33 is zero. NJOY has always added it, and the evaluators have made their own interpretation, probably some of them counting on that sum. The files show two ways:

- *MF32 is the evaluation and MF33 is zero* in the resonance ranges: U-238 and Pu-239 of JENDL-3.3 (MF33 of MT18 and MT102 is zero up to the end of the unresolved range and starts there; MT2 is given by a formula), Rh-103 of ENDF/B-VIII.1, and the capture of Th-232.
- *MF33 is complete and MF32 has generic values*: 475 of the 480 files of ENDF/B-VIII.1 and JEFF-4.0 with an unresolved range in MF32 give the same numbers there (1 % for D, 10 % for Γ~n~^0^, no correlations). MF33 keeps the same relative covariance just above the unresolved range, where MF32 does not act, in 450 of 462 files (MT2).

In the first case the rule gives the sum. In the second it gives MF33: an evaluator who counted on the sum would have reduced MF33 in the unresolved range, and it is not reduced; always adding MF32 would count a generic uncertainty on top of a complete one.

**MF32 shorter than MF2.** MF32 may end below MF2 (ENDF-102 32.3, item 1b), and outside its ranges the covariance is that of MF33 alone (item 1). Where MF33 is zero there, the reactions have no uncertainty: ERRORR changes nothing and gives a message with the reactions and the energies, because the zero is of the evaluation. In the present libraries: Ne-20, Mg-25 and S-33 (part of the resolved range) and Na-24, P-32, Zr-95 and Tc-98 (MF32 ends at 0.01 eV) of JEFF-4.0; the unresolved range of Dy-156, Dy-158, Dy-160 to Dy-164 and Ce-142, and part of that of Pt-190 to Pt-198, of ENDF/B-VIII.1.

**MF32 without MF33.** For the files that give MF32 but no MF33, the auxiliary option `nendf`=999 copies the ENDF tape and adds MF33 sections with zero covariances:

```
errorr
 999 /
 20 21 /           input and output ENDF tapes (ASCII)
 2 /               one MT per card (at most 5), ending with 0
 102 /
 0 /
```

The new tape is the ENDF tape of a normal ERRORR run, where the covariances come from MF32 alone.

### Other changes

- **MT1 derived when missing.** When MF33 has no MT1 but has MT2, and its partials give at least 99 % of σ~1~ at 0.0253 eV, MT1 is added as the sum of the partials. A message gives, per group, the fraction of σ~1~ covered by reactions with covariances.
- **Total and partials.** The MF32 contribution is added to the covariances of MT1 with MT2, MT18 and MT102, which were zero in the resolved range.
- **Scattering radius.** NLS is taken from MF2; AP and the APL are changed together by their uncertainties (fully correlated, as in NJOY2016; ENDF-6 gives no correlation between DAP and the DAPi).
- **Resonance energy.** The finite-difference step is min(10^−4^ E~r~, 0.01 Γ). The step of NJOY2016.80 was larger than the width of narrow resonances, and the E~r~ sensitivities could be wrong by orders of magnitude.
- **Groups above the evaluation.** User groups above the highest energy of the evaluation have zero cross sections and covariances (they gave NaN on the output tape).
- **Gas production.** MF33 sections of MT203–MT206 are processed as those of MT207 (Li-7 of ENDF/B-VIII.1).

## 9.5 MF34: Legendre moments in the laboratory system

### Mean and covariance of μ̄

MT251 is the laboratory μ̄ of the elastic scattering, as in GROUPR. It is now obtained by any path (with or without a GENDF tape) and for any frame of MF4 and MF34. When MF34 is given in the centre-of-mass system, the laboratory moments are linear combinations of the centre-of-mass ones:

$$a_l^{\mathrm{lab}}(E)=\sum_{m} U_{lm}(E)\,a_m^{\mathrm{cm}}(E),\qquad U_{lm}=\frac{2m+1}{2}\int_{-1}^{1}P_l\big(\mu_L(\mu_c)\big)\,P_m(\mu_c)\,d\mu_c, \qquad (9.6)$$

with the exact two-body relation μ~L~(μ~c~) (for MT51 with the kinematics of the level). The centre-of-mass moments are interpolated between the energies of MF4 and converted at each energy of the integration. For an inelastic level the conversion changes from μ̄~lab~ = 1 at the threshold to a few hundredths within less than one percent in energy: interpolating the laboratory moments between the energies of MF4, as in the first version of this option, gave μ̄ = 0.60 instead of 0.026 for the first level of W-184 between 111 and 117 keV. The covariance is transformed with all the MF34 orders and their cross terms:

$$\mathbf{C}^{\mathrm{lab}}=\mathbf{U}\,\mathbf{C}^{\mathrm{cm}}\,\mathbf{U}^{T}. \qquad (9.7)$$

The group moments are weighted with σ·φ, as GROUPR does for MT251:

$$a_l(G)=\frac{\int_G \sigma(E)\,a_l^{\mathrm{lab}}(E)\,\phi(E)\,dE}{\int_G \sigma(E)\,\phi(E)\,dE}. \qquad (9.8)$$

NJOY2016.80 chose the frame by the path: with a GENDF tape a centre-of-mass covariance was applied to the laboratory μ̄ (overestimated by μ̄~lab~/(U~11~a~1~), a factor up to 52 for JEFF-3.3 Fe-56), and without it the moments were weighted with φ only. Negative μ̄ values were set to zero. The PENDF tape should be given: with the GENDF alone σ is taken as constant inside each user group.

### Higher moments (`legord` > 1) and L=0 blocks (`il0`=1)

With `legord` > 1 the output tape has, besides MT251, the moments a~l~, l = 1…`legord` (MF3/MT291), and all their covariance blocks (l,l′), l ≤ l′ (MF34/MT291). MT251 stays the (1,1) block of MT291. For `mt34`=51 the sections are MT254 and MT292.

ENDF-102 [2] gives the magnitude–shape covariances of MF34 with a~0~, although a~0~ = 1; the (0,0) blocks are null because the cross-section covariances are in MF33. ERRORR interprets the perturbation of a~0~ as the relative change of the cross section, δa~0~ = δσ/σ, the same in both frames. With `il0`=1 the blocks

$$\mathrm{cov}\big(a_0,a_l^{\mathrm{lab}}\big)=\sum_{k\ge1}U_{lk}\,\mathrm{cov}\big(a_0,a_k^{\mathrm{cm}}\big) \qquad (9.9)$$

are written in MT291 before the (l,l′) blocks.

## 9.6 Covariance of σ·a~l~ (`il0`=2)

### Quantity

The Legendre components of the differential cross section,

$$s_l(E)=\sigma(E)\,a_l(E),\qquad \frac{d\sigma}{d\Omega}=\frac{\sigma}{2\pi}\sum_l\frac{2l+1}{2}\,a_l\,P_l(\mu), \qquad (9.10)$$

are what a transport calculation uses (s~0~ = σ, s~1~ = σμ̄). Their uncertainty combines three sources: the cross section (MF33 and MF32), the angular distribution (MF34 (l,l′) blocks), and the correlation between them (MF34 (0,l) blocks). To first order, with x = δσ/σ,

$$\delta s_l=\sigma\,\big(a_l\,x+\delta a_l\big), \qquad (9.11)$$

$$\mathrm{cov}\big(s_l(u),s_{l'}(v)\big)=\sigma_u\sigma_v\Big[a_l a_{l'}\,C(x,x)+a_l\,C(x,\delta a_{l'})+a_{l'}\,C(\delta a_l,x)+C(\delta a_l,\delta a_{l'})\Big]. \qquad (9.12)$$

C(x,x) comes from MF33 (and MF32), C(x,δa~l~) from the (0,l) blocks (Eq. 9.9) and C(δa~l~,δa~l′~) from the (l,l′) blocks (Eq. 9.7).

### Combination on the union grid

The terms of Eq. (9.12) vary inside a user group where σ and a~l~ vary. They are therefore combined on the union grid u (all the energies of MF33, MF34 and the user groups) and only then collapsed to the user groups G:

$$S_l(G)=\frac{\sum_{u\in G}w_u\,a_l(u)}{\phi_G},\qquad \mathrm{cov}\big(S_l(G),S_{l'}(G')\big)=\frac{\sum_{u\in G}\sum_{v\in G'}w_u\,w_v\,[\,\cdots]_{uv}}{\phi_G\,\phi_{G'}}, \qquad (9.13)$$

where w~u~ = ∫~u~ σφ dE, φ~G~ = ∫~G~ φ dE, and [⋯]~uv~ is the bracket of Eq. (9.12). The combination in the user groups instead would differ by up to 0.29 of sd·sd′ in wide groups where a~l~ varies (tests with ENDF/B-VIII.0 U-235 and U-238, ENDF/B-VIII.1 Mn-55).

### Two chained runs

The MF33 machinery of ERRORR (derived reactions, lumped reactions, MF32) is used unchanged, in a first run whose groups are the union grid:

1. `mfcov`=33 with `il0`=2 and the same `mt34`; `npend` is required. The output groups are the user groups supplemented with the energies of MF33 and MF34/`mt34`, as with `ign`=−1. MF32 is included. `iprint`=0 is advised, because the union grid can have several hundred groups.
2. `mfcov`=34 with `il0`=2, the same `mt34`, the same groups and tapes, `legord` ≥ 1, and the tape of run 1 on `nin`. The run checks that its union grid is that of run 1 (error otherwise) and compares σ with the MF3 of `nin` (message above 10^−3^).

### Output and listing

The output tape has MF3/MT295 (`mt34`=2) or MT296 (`mt34`=51) with S~l~(G), l = 0…`legord`, in barns, and MF34/MT295 (296) with all the blocks (l,l′), 0 ≤ l ≤ l′ (Appendix A). MT291 (292) then also includes l=0: a~0~ = 1 in MF3 and, in MF34, the (0,0) block, which is the relative covariance of σ. The listing gives, per group, the relative standard deviation of S~0~ and S~1~ and the fractions of the variance of S~1~ that come from the cross section, the cross terms and the shape terms of Eq. (9.12).

In ENDF/B-VIII.0 U-235 (MT2, LANL 30 groups) the cross terms give 27–84 % of the variance of S~1~, and in U-238 up to 51 % (Appendix B). In ENDF/B-VIII.1 the (0,l) blocks of U-235 and U-238 are numerically zero (≤ 3.5×10^−18^); `il0`=2 then adds only the MF33 term to the `il0`=0 result. No other evaluation in ENDF/B-VIII.1, JEFF-4.0, JENDL-5, FENDL-3.2 or TENDL-2025 has L=0 blocks.

## 9.7 MF35 and MF40

**MF35.** The relative covariance of χ is now divided by the spectrum at the incident energy `efmean` (it was the spectrum at the lowest incident energy, wrong by (χ~E~/χ~th~)^2^ for the high-energy subsections: Pu-239, 15–17 MeV, relative standard deviation 72 % instead of 3.7 %). The zero-sum rule of ENDF-102 (Eq. 35.1) is tested on all rows, and spectra given only in MF6 (LAW=1, LAW=7) are processed. For a thermal χ give `ifissp`=−1 and `efmean`=0.0253.

The χ of the GENDF tape (MF6/MT18 matrix of GROUPR) is a probability per group, not a cross section. Each GENDF group is now shared among the union groups it overlaps in proportion to the overlap width, the χ of a user group is the sum of its union groups, and the MF35 covariance, a covariance of the spectrum density, is collapsed with the union-group widths:

$$\chi_G=\sum_{u\in G}\chi_u,\qquad \mathrm{cov}(\chi_G,\chi_{G'})=\sum_{u\in G}\sum_{v\in G'}C_{uv}\,\Delta E_u\,\Delta E_v. \qquad (9.16)$$

NJOY2016.80 gave each union group the χ of the whole GENDF group and averaged them with the flux; it was right only when the user groups are the GENDF groups (the usual case, where the results are unchanged). With the MF35 energies as output groups (`ign`=−1) and a LANL 30-group GENDF tape, χ summed 20.6 for ENDF/B-VIII.0 U-235 and the standard deviations were 10 times too low; with a GENDF tape finer than the output groups only the first GENDF group of each union group was counted (χ summed 0.16).

**MF40.** Evaluations with several final states (NS > 1) per MT are processed (NJOY2016 stopped with "illegal mt1=0"). Each product is read from the GENDF section that GROUPR wrote for it; the identification of the product (IZAP, LFS, IZAM) is written on the output tape (Appendix A). The flux of the union groups is taken from the GENDF MT1 records; GROUPR writes a record only where the cross section is not zero, so for an evaluation without MF3 (dosimetry files with MF10 only, e.g. IRDFF-II Zn-nat) the flux was zero in most groups and the productions came out zero when MF3 was also requested in GROUPR. The groups without an MT1 record now take the flux of the other MF3 sections, with a message.

## 9.8 Covariance checks and regularization

For every `mfcov`, before each matrix is written, ERRORR checks the diagonal block of each reaction: negative variances, correlations |r| > 1, and the eigenvalues λ of the correlation matrix R of the groups with a positive variance. The block is invalid (not positive semi-definite) if

$$\lambda_{\min}<-\varepsilon\,\lambda_{\max},\qquad \varepsilon=10^{-3}. \qquad (9.14)$$

The results are printed, and a message "invalid covariance matrix (evaluation issue), values not changed" is given. A group collapse cannot make a valid matrix invalid, so an invalid group matrix means an invalid evaluated matrix.

### Joint check of all the reactions

When the output tape is complete (`mfcov`=31, 33, 40), ERRORR checks the blocks between every pair of different reactions of the material: for each pair the number of correlations |r| > 1 in the user groups, the largest one and its groups are listed, with a message. Such values cannot come from a valid evaluated matrix; they show that the cross-reaction blocks of the evaluation are not consistent with the variances of the reactions. This check is always done; with `ireg`=0 the values are not changed.

### Regularization (`ireg`=1 and 2)

With `ireg`=1 or 2 the joint correlation matrix R is built from the output tape: for `mfcov`=31, 33 and 40 the independent reactions, all their user groups with a positive variance, cross-reaction blocks included (at most 15000 rows); for `mfcov`=34 the Legendre orders l ≥ 1 of the reaction (the (0,l) blocks of `il0` are not changed). Negative variances are taken in absolute value and the correlations |r| > 1 are set to ±1. If the lowest eigenvalue of R is below −10^−5^, it is replaced by R′ (the round-off of the seven digits of the tapes gives −10^−6^ or less in absolute value). Before, only the matrices invalid by Eq. (9.14) were replaced, and those with small negative eigenvalues stayed as they were, not positive definite, although `ireg` was requested: 14 of 93 joint MF33 matrices and about 80 % of the MF34 matrices of one order in samples of ENDF/B-VIII.1, JEFF-4.0 and JENDL-5.

- `ireg`=1, eigenvalue shift:

$$\mathbf{R}'=\frac{\mathbf{R}+\delta\,\mathbf{I}}{1+\delta},\qquad \delta=x+\min\left(x,\ \varepsilon\,\lambda_{\max}\right),\quad x=-\lambda_{\min}. \qquad (9.15)$$

  The shift grows with the defect x without a step; for an invalid matrix it is x + ελ~max~, as before. Every correlation, of each reaction with itself and between reactions, is divided by 1+δ (for instance 1.046 in Ca-41 and 1.0015 in Ni-64 of JEFF-4.0, 1.0005 in Th-227 of JENDL-5, with x = 0.023, 0.0007 and 0.0002). It is fast (one eigenvalue calculation) and δ measures how far the evaluated matrix is from a valid one; a message warns when δ > 1, that is, when more than half of every correlation is removed.

- `ireg`=2, nearest correlation matrix (N. J. Higham, IMA J. Numer. Anal. 22 (2002) 329):

$$\mathbf{R}'=\arg\min\big\|\mathbf{X}-\mathbf{R}\big\|_F,\qquad X_{ii}=1,\quad \lambda_{\min}(\mathbf{X})\ge\eta,\quad X_{ij}=0\ \text{where}\ R_{ij}=0. \qquad (9.17)$$

  The correlations change mostly where R is invalid, and the correlations that are zero in the evaluation stay zero: no correlation is created where the evaluator gave none (they could not be written either, the output tape has no subsection for them). The floor is η = 10^−3^, that is 10^−3^ times the mean eigenvalue of a correlation matrix (the eigenvalues of R add up to its number of rows). It is computed by alternating projections with Anderson acceleration (N. J. Higham and N. Strabic, Numer. Algorithms 72 (2016) 1021), each iteration an eigen-decomposition of R, until the relative change per iteration is below 10^−4^, at most 100 iterations and 5000 rows (larger: `ireg`=1, message). If eigenvalues below η remain in the last iterate, it is shifted as in Eq. (9.15) (zeros kept); when the iterations did not converge, a message says that the matrix is to be used with caution. The listing gives the iterations, the distance ‖R′−R‖~F~, the largest change of a correlation and the final shift; for 500 rows or more the terminal shows the time of the first iteration and the progress every 25 iterations. Typical times: ENDF/B-VIII.0 U-235 and U-238 in the VITAMIN-J 211 groups of FENDL-3.2 (1296 and 1228 rows), 63 and 34 iterations, about 3 and 1.5 minutes for the regularization; U-235 on the evaluator grid (`ign`=−1, 3117 rows, lowest eigenvalue −295), 60 iterations and about one hour, keeping a median 79 % of the evaluated correlations, against 0.3 % with `ireg`=1.

In both cases the variances and the group averages do not change, and the output tape is rewritten. The result is a valid matrix for the user, not a corrected evaluation; the messages say so. Derived reactions, sums of other reactions (NC sub-subsections with LTY = 0, for example MT4 = MT51 + MT851, or MT1 when ERRORR adds it), are not in R: their covariance is a linear combination of those of their parts and adds no information (the full matrix has the same negative eigenvalues), while with them in R the same defect would be counted several times. Their blocks are rebuilt from the regularized independent ones, C~D~ = T C′~I~ T^T^ and C~DI~ = T C′~I~, so they remain exactly the sums of their parts. In the joint check the values |r| > 1 of their blocks are listed as inherited, and the message counts the pairs of independent reactions. Non-zero NI data given for a derived reaction in the energy range of its NC formula are not used there; ERRORR gives a message (evaluation issue). Above 15000 rows (about 1.8 GB for the matrix) the matrix is not regularized and a message is given. `ireg` is not applied for `mfcov`=35 (the zero-sum rule) nor to the intermediate tape of `mfcov`=33 with `il0`=2 (regularized in the `mfcov`=34 run).

**Use of `ireg`.** The regularization options are a remedy for issues of the evaluations, not a part of normal processing: evaluated covariance matrices should be valid (positive semi-definite, including the cross-reaction blocks) in the ENDF-6 file itself, and the right place to correct them is the evaluation. They are applied only by decision of the user (the default `ireg`=0 gives the values as evaluated, with the checks and messages), and the result is a valid matrix for the user's calculation, not a corrected evaluation. Recommendations:

- Run first with `ireg`=0 and read the checks (negative eigenvalues, |r| > 1 between reactions); report the issues to the evaluators. If the matrices are valid, `ireg` changes nothing.
- `ireg`=1 is fast (one eigenvalue calculation, up to 15000 rows), but it divides every correlation by 1+δ, those of each reaction with itself and the cross-reaction ones: when δ is large (the message says so when δ > 1) most of the evaluated correlation is removed. Suitable when the inconsistencies are small (δ small), for a quick result, or above 5000 rows.
- `ireg`=2 keeps much more of the evaluated correlations, which matters when they are used (sensitivity and uncertainty analysis, adjustment), but it is costly in time (an eigen-decomposition per iteration, up to 100 iterations) and limited to 5000 rows. The time grows with the cube of the number of rows (group structure times number of reactions); a coarser group structure, or fewer reactions, reduces it. Check the final messages: when the iterations did not converge, the matrix is valid but to be used with caution.

Before vers(10Dec26), `ireg`=1 regularized each reaction alone (its block with itself), which left the joint matrix invalid and the derived reactions no longer the sums of their parts; the present `ireg`=1 was `ireg`=2. In vers(10Dec26) the floor of `ireg`=2 was ε·λ~max~: for large matrices it forced most eigenvalues up to a large value (0.83 for the U-235 evaluator grid above), the iterations converged slowly and most correlation was removed.

## 9.9 Examples

### Example 9.1: MF33 with Doppler-broadened MF32 sensitivities

```
errorr
 -21 -23 0 25 0 0 /           endf, pendf at 293.6 K, no gendf
 2525 17 6 1 1 /              Mn-55, VITAMIN-J 175 groups, iwt=6
 0 293.6 6 20 /               ndop=6, npg=20
 0 33 1 1 /
```

### Example 9.2: laboratory Legendre moments of the elastic scattering

```
errorr
 -21 -22 0 26 0 0 /
 2631 17 6 1 0 /              Fe-56 (JENDL-5), absolute covariances (irelco=0 advised)
 0 0. /
 0 34 1 3 1 /                 legord=3: MT251 and MT291 (a1, a2, a3)
```

### Example 9.3: first inelastic level

```
 0 34 1 1 1 0. 0. 0 51 /      mt34=51: MT254 (laboratory mu-bar of MT51)
```

### Example 9.4: covariance of σ·a~l~ (`il0`=2)

ENDF/B-VIII.0 U-235, LANL 30 groups, elastic, orders 0–2:

```
moder
 20 -21 /
reconr
 -21 -22 /
 'U-235 ENDF/B-VIII.0' /
 9228 0 /
 0.001 /
 0 /
errorr                        run 1: MF33 (and MF32) on the union grid
 -21 -22 0 26 0 0 /
 9228 3 6 0 1 /               iprint=0
 0 0. /
 0 33 1 1 -1000 0. 0. 0 2 2 / il0=2, mt34=2
errorr                        run 2: MF34 combined with the tape of run 1
 -21 -22 0 27 26 0 /          nin=26
 9228 3 6 0 1 /
 0 0. /
 0 34 1 2 1 0. 0. 0 2 2 /     legord=2, il0=2, mt34=2
stop
```

Tape 27 has MT251, MT291 (l = 0–2) and MT295 (S~0~ = σ~el~, S~1~, S~2~). Run 1 gives a union grid of 574 groups; the two runs take about 50 s. The COVR input that plots them is in Chapter 10. Figure 9.1 shows MT251, and Figure 9.2 the (1,1) block of MT295.

![Figure 9.1. ENDF/B-VIII.0 U-235, elastic scattering, LANL 30 groups: laboratory μ̄ (MT251), its relative standard deviation and correlation matrix. The warning in the plot reports the invalid MF34 matrix of this evaluation (Section 9.8).](fig/errorr_u235_mt251.png){width=15cm}

![Figure 9.2. As Figure 9.1 for S~1~ = σ~el~·a~1~ (MT295, `il0`=2): the relative standard deviation includes the MF33 and MF32 uncertainty of σ~el~ and the MF34 cross terms.](fig/errorr_u235_mt295_l1.png){width=15cm}

### Example 9.5: joint check and regularization (`ireg`=1 and 2)

ENDF/B-VIII.0 U-235 (no MF32), MF33 in the LANL 30 groups, with `ireg`=0, 1 and 2:

```
moder
 20 -21 /
reconr
 -21 -22 /
 'U-235 ENDF/B-VIII.0' /
 9228 0 /
 0.001 /
 0 /
errorr                        ireg=0 (default): check only
 -21 -22 0 24 0 0 /
 9228 3 6 1 1 /
 0 0. /
 0 33 1 1 /
errorr                        ireg=1: eigenvalue shift
 -21 -22 0 25 0 0 /
 9228 3 6 1 1 /
 0 0. /
 0 33 1 1 -1 0. 0. 1 /        8th entry of card 7: ireg=1
errorr                        ireg=2: nearest correlation matrix
 -21 -22 0 26 0 0 /
 9228 3 6 1 1 /
 0 0. /
 0 33 1 1 -1 0. 0. 2 /
stop
```

The three runs list the same check of the 11 reactions of the output tape (excerpt):

```
 joint check: derived reactions (sums of other reactions in some groups, not in the joint matrix):    1    4

 joint check of the covariance matrices (user groups,   11 reactions): pairs of reactions with |r|>1:   21 (independent reactions:   10)
   mt   2 / mt   4:     24 |r|>1, max 1.709E+00 (groups    6,   22) (derived reaction, inherited)
   mt   4 / mt  18:    202 |r|>1, max 2.259E+01 (groups   22,    9) (derived reaction, inherited)
   mt  18 / mt  51:    138 |r|>1, max 7.653E+00 (groups   12,   16)
   mt  18 / mt 102:    154 |r|>1, max 4.384E+00 (groups    9,   20)
   mt  18 / mt 851:    149 |r|>1, max 2.259E+01 (groups    9,   22)
   ...
 ---message from jntcov---   10 pairs of reactions with |r|>1 (cross blocks)
```

the second one adds:

```
 ireg=1: joint matrix of the independent reactions,    201 rows with variance>0:    0 negative variances (absolute value),    809 correlations |r|>1 clipped
   eigenvalues of the clipped correlation matrix: min -2.202E+01, max  4.232E+01, below -epsreg*max    29
   derived reactions rebuilt from the regularized independent ones
   regularized: delta= 2.206E+01, correlations divided by  23.0620, lowest eigenvalue now 1.835E-03
 ---message from jntcov---ireg=1: correlations divided by  23.0620
                          most of the evaluated correlation is removed
```

and the third one:

```
 ireg=2: joint matrix of the independent reactions,    201 rows with variance>0:    0 negative variances (absolute value),    809 correlations |r|>1 clipped
   eigenvalues of the clipped correlation matrix: min -2.202E+01, max  4.232E+01, below -epsreg*max    29
   derived reactions rebuilt from the regularized independent ones
   regularized (nearest correlation matrix):    28 iterations, distance 2.785E+01 (frobenius),
   largest change of a correlation 1.123E+00, lowest eigenvalue now 1.000E-03, final shift 2.715E-03
```

The correlations above 1 are already in the evaluated MF33: on the evaluator grids, without any processing, the cross blocks give |r| up to 23.9 (MT102/MT851), 18.5 (MT18/MT851) and 14.3 (MT18/MT51); the diagonal blocks are valid. Figure 9.3 shows the joint correlation matrix of MT2, MT4, MT18 and MT102 from the three tapes, and Figure 9.4 one row of the MT18/MT102 block and the eigenvalues. Because the evaluated joint matrix is far from valid (29 eigenvalues below −ε·λ~max~ for the independent reactions, the lowest −22), with `ireg`=1 δ = 22 and every correlation is divided by 23 (with MT1 and MT4 also in the joint matrix, before vers(09Dec26), δ was 36: the defect was counted several times); the matrix of tape 25 is valid, with the same standard deviations, but its correlations are practically zero. With `ireg`=2 (tape 26) the matrix is as valid and the correlations change mostly where they are inconsistent: for the correlations |r| > 0.1 of the evaluation, the median ratio of the regularized to the evaluated value is 0.785, against 0.04 with `ireg`=1. For this evaluation `ireg`=1 or 2 makes the matrix usable in a sensitivity calculation, but the right solution is a consistent evaluation; the listing of the joint check is the information to give to the evaluators. When an evaluation has only small inconsistencies, δ is small and both options change the correlations little.

![Figure 9.3. ENDF/B-VIII.0 U-235, LANL 30 groups: joint correlation matrix of MT2, MT4, MT18 and MT102 with `ireg`=0 (left, as evaluated; correlations |r| > 1 in black), `ireg`=1 (middle, eigenvalue shift: correlations divided by 23) and `ireg`=2 (right, nearest correlation matrix). MT4 is rebuilt as MT51 + MT851. Colour scale clipped to ±1.](fig/errorr_u235_ireg2_corr.png){width=16cm}

![Figure 9.4. Same tapes. Left: correlation of MT18 in group 9 (167–454 eV) with MT102 in each group: with `ireg`=0 down to −4.4, with `ireg`=1 at most 0.04 in absolute value, with `ireg`=2 down to −0.56. Right: eigenvalues of the joint correlation matrix of the four reactions (symmetric logarithmic scale): with `ireg`=0 negative down to −107; with `ireg`=1 and 2 all positive.](fig/errorr_u235_ireg2_row.png){width=15.5cm}
