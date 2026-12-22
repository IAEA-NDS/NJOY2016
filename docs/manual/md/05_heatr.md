# 5. HEATR

HEATR computes the KERMA factors (MT301 and partials) and the damage energy production (MT444) as in NJOY2016. Most changes are fixes in the damage and recoil calculation, which are always active. Two new entries of card 2 choose how the total KERMA is made consistent where the energy balance of an evaluation fails (`kkerma`), and allow the recoil distributions given in File 6 to be replaced for studies (`mtrec`).

## 5.1 Summary of changes

| Topic | Change (always active) |
|:--|:-------|
| Damage energy (MT444) | Recoil of capture with the photon momentum of the whole cascade (photons of File 12 or File 6, continuum and lines); fission with File 6; multi-particle and File 6 reactions; exact recoil of several emitted particles; anisotropic File 4 distributions and the frame (LCT) of File 6 data; damage of the emitted charged particles; MT600–849, 108–117 and 152–200 recognized. Residuals that break up (flag LR of MF3, also in two-body File 6 reactions) give the damage of their fragments. Reactions that emit several particles without File 6 share each emission energy between the particle and the nucleus left. Near its onset the damage is integrated only over the cosines whose recoil exceeds the displacement energy. A File 6 residual given with LAW=0 outside MT5, capture and fission gets a recoil computed by HEATR (message) |
| MT5 residuals | Residuals given with LAW=0 are accepted whatever their ZAP. The effective residual made from the charge and mass deficit of the products is used only where the MF6/MT5 yields are balanced (charge and nucleon numbers within 5 %); otherwise no recoil is added and a message is given. Where the residuals given sum to less than one, an extra residual with integer Z and A (rounded down) takes the missing fraction, entering gradually between 5 % and 10 %, and never where the products would exceed the charge or nucleon number by more than 0.1 %. The recoil table contains the yield energies of the light particles. A negative drift (light particles carrying more forward momentum than the incident neutron, message) no longer lowers the damage |
| Photons | MF12 LO=2 cascades: levels reached through an intermediate level are populated with TP (they were populated with TP·GP, so the photons below converted transitions were lost); each transition goes to the nearest level within 10^−4^; a level without its own section has the energy QM − QI of its family. Capture photons given in File 6 (continuum and lines). Prompt fission photons given in MF6/MT18 are subtracted when photons are transported. Primary photons of File 6 (E′ < 0): binding part plus E·A/(A+1), or the outgoing energy for the ENDF/B-VIII.1 convention (MF1 NLIB=0, NVER=8, LREL=1), with a message. Photons given only in MT3: MT301 and MT303 as before; the photon energy that no rule attributes is given to the partial KERMAs of the nonelastic reactions without own photon data, in proportion to their heating, with a message. Photons of File 6 given in the centre of mass (LCT=2, or LCT=3) enter the energy balance with their laboratory mean energy γ(⟨E′⟩ + β⟨E′μ′⟩), β and γ of the centre of mass (relativistic), with a message; they were taken as laboratory energies |
| Q values | QM (energy of the isomeric level included) in the energy balance of MT51–91 without File 6. A constant user Q (`nqa`) is used for every reaction it is given for; a Q table ending with negative values is read completely |
| Mean energies and integrals | MF6 LAW=7 and LAW=1 LEP=2 integrated exactly in each interval. Discrete levels of File 4 and two-body reactions of File 6 computed at every incident energy (no 10 % panels, no interpolation between the energies of the angular table). One 8-point Gauss–Legendre rule for the damage, recoil-energy and momentum integrals, intervals divided at the displacement threshold |
| Interpolation between incident energies | Spectrum tables of File 5 and of File 6 LAW=1 and 7: unit base in E′ for every interpolation law but the histogram (laws 11–15 as 21–25), computed at nodes inside each table interval. An interval that starts at a threshold placeholder table (E′ range below 10 % of that of the next table) is kept as the mixture of the two tables. Placeholders given also above the threshold, where the cross section is not zero (TALYS-based files), take the energy of the threshold −QI(A+1)/A, so that the spectra rise from the threshold to the first table with content (not for MT5 nor Q ≥ 0). The Kalbach slope a of LANG=2 tables is computed at the incident energy and at the E′ of each point (ENDF-102 a = a(E~a~, E~b,cm~)), or taken from the file when it is given (NA=2; it was always computed) |
| Negative Legendre values | The energy is the integral of the expansion given (it depends on f~0~ and f~1~ only); the damage is that of the positive distribution with the same f~0~, f~1~ and f~2~, the rule of GROUPR and ACER (Chapters 7, 12) |
| Kinematic limits | Upper limit (MT443) of the reactions that emit several particles without recoil data from the momentum of all the particles (File 6: generated recoil times the mean-energy factor; File 5 (n,2n), (n,3n): (E + nĒ)/(A + 1 − n), isotropic); the lower limit is still that of one particle |
| Partial KERMAs | MT316 also from the (n,2n) levels MT875–891; MT401 and MT447 include MT155, 182, 191–193 and 197; 300+MT above 447 is a heating (for example 455 for MT155), above 999 not allowed (message) |
| Output | Values rounded to 7 digits; energies kept with the 9 digits of the PENDF grid (repeated energies with different values before) |
| Robustness | File 6 records longer than the buffer; up to 50 subsections per particle in MF6/MT5; end of the material in the MF3/MF12 scan; array sizes checked on 4697 evaluations |
| Messages | A warning where the energy balance is below the lower kinematic limit (checked for up to 10 partial KERMAs) |

Main effects of vers(28Dec26) on FENDL-3.2d (each change measured alone): unit base between incident energies changes MT301 (`kkerma`=3) by 5 % or more of MT443 in 21 files (Sn-115 −24 % at 11.5 MeV, Cd-106 −23 %, Zn-67 −18 %); the capture photons of File 6 lower the thermal heating of 54 files by 0.6–25 %; the levels computed at every energy lower MT301 of Fe-56 by 2.5 % at 1.14 MeV; the damage of the laboratory File 6 products (Gauss rule) raises MT444 by 2–11 % at 100 MeV and up to 41 % at 150–200 MeV (S-32); break-up residuals lower MT444 of C-12, Li-6, Li-7 and B-10 by 10–15 % at 14 MeV.

## 5.2 Input

```
card 1   nendf nin nout nplot
card 2   matd npk nqa ntemp local iprint ed ►kkerma ►mtrec
card 3   mtk (npk values)
```

- `npk` — at most 10 partial KERMAs when the kinematic limits are computed (`iprint`=2 or `kkerma` ≥ 1), 34 otherwise.
- `kkerma` — definition of the total KERMA MT301 (default 0, the energy balance of NJOY2016; Section 5.3).
- `mtrec` — removal of the recoil subsections given in MF6 (default 0, the evaluated recoils are used; Section 5.4).

The partial KERMAs 302, 304, 318, 402 and the damage energy 444 should always be requested: PURR needs 302, 318 and 402, and MT443 is needed for the diagnostics.

## 5.3 Total KERMA (`kkerma`)

The KERMA factor of NJOY2016 is the energy balance of each reaction r,

$$k_{\mathrm{EB}}(E)=\sum_r \sigma_r(E)\,\big[E+Q_r-\bar{E}_{n,r}(E)-\bar{E}_{\gamma,r}(E)\big], \qquad (5.1)$$

where Ē~n~ and Ē~γ~ are the energies of the emitted neutrons and photons. It depends on the consistency of the neutron and photon data of the evaluation. Where they are inconsistent, k~EB~ can be negative, or larger than the energy that the charged particles and the recoil can carry. HEATR also computes the kinematic upper limit k~max~ (MT443), and a lower kinematic limit k~min~ of each reaction (at least its recoil energy, which also bounds its damage energy). The options are:

| `kkerma` | MT301 | Use |
|:--|:----------|:--|
| 0 | k~EB~ (NJOY2016); a warning is printed where k~EB~ < k~min~ | Diagnostics |
| 1 | max(k~max~, MT444, sum of the partials) | Kinematic KERMA (MT443) with a floor |
| 2 | k~EB~ kept where consistent, raised only to the lower limit it violates | Energy conserved; missing photon energy deposited locally |
| 3 | `kkerma`=2, then capped at the kinematic upper limit of the inelastic, capture and (n,xn) groups | Local heating not overestimated where photons are missing |

In formulas, with g the group of reactions,

$$k_2=\max\big(k_{\mathrm{EB}},\,k_{\min}\big),\qquad k_3=\min\big(k_2,\;k_{\max,g}\big)\ \text{for}\ g\in\{\text{inelastic, capture, }(n,xn)\}. \qquad (5.2)$$

For `kkerma`=3, the upper limit includes the energy of the internal conversion declared in the evaluation (MF12 LO=2, LG=2), and fission, charged-particle reactions, MT5 and the elastic scattering are treated as with `kkerma`=2. MT302, MT443 and MT444 do not depend on `kkerma`. With `local`=1, `kkerma`=2 is used. FENDL-3.2d is processed with `kkerma`=3.

Figure 5.1 shows ENDF/B-VIII.1 Mo-97. Between 2 and 14 MeV the energy balance is negative (down to −5.8×10^6^ eV·b): options 1–3 give the kinematic value. Between 0.4 and 3 MeV and above 15 MeV the energy balance is larger than the kinematic limit because photon data are missing; `kkerma`=2 keeps it and deposits that energy locally, while `kkerma`=3 caps it.

![Figure 5.1. ENDF/B-VIII.1 Mo-97: total KERMA factor MT301 with `kkerma`=0–3 and damage energy MT444, NJOY2016-IAEA/NDS vers(05Dec26), RECONR at 0 K. Upper panel: positive values on a logarithmic scale; lower panel: linear scale with the negative energy balance. kkerma=1 is equal to MT443.](fig/heatr_mo97_kkerma.png){width=14cm}

## 5.4 Recoils given in File 6 (`mtrec`)

`mtrec` removes the recoil subsections (ZAP > 2004, LAW ≠ 4) of the MF6 sections of the reactions selected: one MT (|`mtrec`| < 1000) or a range MT~1~–MT~2~ (|`mtrec`| = 1000·MT~1~+MT~2~). With `mtrec` > 0 the recoils are then computed by HEATR (one-particle recoil with the multi-particle correction, MT5 residual model, photon momentum for capture); with `mtrec` < 0 they are not computed (no recoil heating or damage, a diagnostic only). Fission is never changed. The option is meant for studies of the evaluated recoil distributions.

Figure 5.2 shows ENDF/B-VIII.1 W-184, where MF6 gives the recoil spectra of MT16, 17, 28, 37, 41, 91, 649 and 849. With the recoils computed by HEATR the damage energy is 10–35 % lower between 1.5 and 40 MeV; the recoils of MT5, which dominates above 40 MeV, are not in the range 6–999. Without recoils (`mtrec`=−6999) the damage drops to 10–25 % of the evaluated value between 10 and 30 MeV, which shows that the recoils give most of the damage energy there.

![Figure 5.2. ENDF/B-VIII.1 W-184: damage energy MT444 with the evaluated MF6 recoils (`mtrec`=0), with the recoils of MT6–999 computed by HEATR (`mtrec`=6999) and without them (`mtrec`=−6999).](fig/heatr_w184_mtrec.png){width=15cm}

## 5.5 Examples

```
heatr                         Figure 5.1
 -21 22 40 0 /
 4240 7 0 0 0 0 0. 3 /        Mo-97, 7 partials, kkerma=3
 302 304 318 402 443 444 403 /
heatr                         Figure 5.2
 -21 -22 -31 0 /
 7437 6 0 0 0 0 0. 0 6999 /   W-184, kkerma=0, mtrec=6999
 302 304 318 402 443 444 /
```

Input and output tapes must both be binary or both ASCII.
