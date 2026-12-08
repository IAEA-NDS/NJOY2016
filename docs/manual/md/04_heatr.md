# 4. HEATR

HEATR computes the KERMA factors (MT301 and partials) and the damage energy production (MT444) as in NJOY2016. Most changes are fixes in the damage and recoil calculation, which are always active. Two new entries of card 2 choose how the total KERMA is made consistent where the energy balance of an evaluation fails (`kkerma`), and allow the recoil distributions given in File 6 to be replaced for studies (`mtrec`).

## 4.1 Summary of changes

| Topic | Change (always active) |
|:--|:-------|
| Damage energy (MT444) | Recoil of capture with the photon momentum of the whole cascade; fission with File 6; multi-particle and File 6 reactions; exact recoil of several emitted particles; anisotropic File 4 distributions and the frame (LCT) of File 6 data; damage of the emitted charged particles; MT600–849, 108–117 and 152–200 recognized |
| MT5 residuals | Residuals given with LAW=0 are accepted whatever their ZAP. The effective residual made from the charge and mass deficit of the products is used only where the MF6/MT5 yields are balanced (charge and nucleon numbers within 5 %); otherwise no recoil is added and a message is given |
| Photons | MF12 LO=2 cascades: levels reached through an intermediate level are populated with TP (they were populated with TP·GP, so the photons below converted transitions were lost); photons given only in MT3 attributed to capture or inelastic scattering |
| Mean energies | MF6 LAW=7 and LAW=1 LEP=2 integrated exactly in each interval |
| Robustness | File 6 records longer than the buffer; up to 50 subsections per particle in MF6/MT5; end of the material in the MF3/MF12 scan; array sizes checked on 4697 evaluations |
| Messages | A warning where the energy balance is below the lower kinematic limit (checked for up to 10 partial KERMAs) |

## 4.2 Input

```
card 1   nendf nin nout nplot
card 2   matd npk nqa ntemp local iprint ed ►kkerma ►mtrec
card 3   mtk (npk values)
```

- `npk` — at most 10 partial KERMAs when the kinematic limits are computed (`iprint`=2 or `kkerma` ≥ 1), 34 otherwise.
- `kkerma` — definition of the total KERMA MT301 (default 0, the energy balance of NJOY2016; Section 4.3).
- `mtrec` — removal of the recoil subsections given in MF6 (default 0, the evaluated recoils are used; Section 4.4).

The partial KERMAs 302, 304, 318, 402 and the damage energy 444 should always be requested: PURR needs 302, 318 and 402, and MT443 is needed for the diagnostics.

## 4.3 Total KERMA (`kkerma`)

The KERMA factor of NJOY2016 is the energy balance of each reaction r,

$$k_{\mathrm{EB}}(E)=\sum_r \sigma_r(E)\,\big[E+Q_r-\bar{E}_{n,r}(E)-\bar{E}_{\gamma,r}(E)\big], \qquad (4.1)$$

where Ē~n~ and Ē~γ~ are the energies of the emitted neutrons and photons. It depends on the consistency of the neutron and photon data of the evaluation. Where they are inconsistent, k~EB~ can be negative, or larger than the energy that the charged particles and the recoil can carry. HEATR also computes the kinematic upper limit k~max~ (MT443), and a lower kinematic limit k~min~ of each reaction (at least its recoil energy, which also bounds its damage energy). The options are:

| `kkerma` | MT301 | Use |
|:--|:----------|:--|
| 0 | k~EB~ (NJOY2016); a warning is printed where k~EB~ < k~min~ | Diagnostics |
| 1 | max(k~max~, MT444, sum of the partials) | Kinematic KERMA (MT443) with a floor |
| 2 | k~EB~ kept where consistent, raised only to the lower limit it violates | Energy conserved; missing photon energy deposited locally |
| 3 | `kkerma`=2, then capped at the kinematic upper limit of the inelastic, capture and (n,xn) groups | Local heating not overestimated where photons are missing |

In formulas, with g the group of reactions,

$$k_2=\max\big(k_{\mathrm{EB}},\,k_{\min}\big),\qquad k_3=\min\big(k_2,\;k_{\max,g}\big)\ \text{for}\ g\in\{\text{inelastic, capture, }(n,xn)\}. \qquad (4.2)$$

For `kkerma`=3, the upper limit includes the energy of the internal conversion declared in the evaluation (MF12 LO=2, LG=2), and fission, charged-particle reactions, MT5 and the elastic scattering are treated as with `kkerma`=2. MT302, MT443 and MT444 do not depend on `kkerma`. With `local`=1, `kkerma`=2 is used. FENDL-3.2d is processed with `kkerma`=3.

Figure 4.1 shows ENDF/B-VIII.1 Mo-97. Between 2 and 14 MeV the energy balance is negative (down to −5.8×10^6^ eV·b): options 1–3 give the kinematic value. Between 0.4 and 3 MeV and above 15 MeV the energy balance is larger than the kinematic limit because photon data are missing; `kkerma`=2 keeps it and deposits that energy locally, while `kkerma`=3 caps it.

![Figure 4.1. ENDF/B-VIII.1 Mo-97: total KERMA factor MT301 with `kkerma`=0–3 and damage energy MT444, NJOY2016-IAEA/NDS vers(05Dec26), RECONR at 0 K. Upper panel: positive values on a logarithmic scale; lower panel: linear scale with the negative energy balance. kkerma=1 is equal to MT443.](fig/heatr_mo97_kkerma.png){width=14cm}

## 4.4 Recoils given in File 6 (`mtrec`)

`mtrec` removes the recoil subsections (ZAP > 2004, LAW ≠ 4) of the MF6 sections of the reactions selected: one MT (|`mtrec`| < 1000) or a range MT~1~–MT~2~ (|`mtrec`| = 1000·MT~1~+MT~2~). With `mtrec` > 0 the recoils are then computed by HEATR (one-particle recoil with the multi-particle correction, MT5 residual model, photon momentum for capture); with `mtrec` < 0 they are not computed (no recoil heating or damage, a diagnostic only). Fission is never changed. The option is meant for studies of the evaluated recoil distributions.

Figure 4.2 shows ENDF/B-VIII.1 W-184, where MF6 gives the recoil spectra of MT16, 17, 28, 37, 41, 91, 649 and 849. With the recoils computed by HEATR the damage energy is 10–35 % lower between 1.5 and 40 MeV; the recoils of MT5, which dominates above 40 MeV, are not in the range 6–999. Without recoils (`mtrec`=−6999) the damage drops to 10–25 % of the evaluated value between 10 and 30 MeV, which shows that the recoils give most of the damage energy there.

![Figure 4.2. ENDF/B-VIII.1 W-184: damage energy MT444 with the evaluated MF6 recoils (`mtrec`=0), with the recoils of MT6–999 computed by HEATR (`mtrec`=6999) and without them (`mtrec`=−6999).](fig/heatr_w184_mtrec.png){width=15cm}

## 4.5 Examples

```
heatr                         Figure 4.1
 -21 22 40 0 /
 4240 7 0 0 0 0 0. 3 /        Mo-97, 7 partials, kkerma=3
 302 304 318 402 443 444 403 /
heatr                         Figure 4.2
 -21 -22 -31 0 /
 7437 6 0 0 0 0 0. 0 6999 /   W-184, kkerma=0, mtrec=6999
 302 304 318 402 443 444 /
```

Input and output tapes must both be binary or both ASCII.
