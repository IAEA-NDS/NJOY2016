# 12. ACER

ACER has the largest number of fixes after HEATR and ERRORR, most of them for incident charged particles, photonuclear and photo-atomic data. Three new entries of card 6 choose how some File 6 laws are written and how the charged-particle elastic scattering is interpolated. The ACE format is that of NJOY2016.

## 12.1 Input

```
card 6   newfor iopp ismooth ►no7 ►icpel ►no61
```

The names of `no7` and `no61` do not tell what they do, and their logic is opposite: **`no7`=0** (not 1) gives law 67, while **`no61`=1** gives law 67. The table gives, for each value, what is written in the ACE file.

| Entry | Value | ACE file | Applies to |
|:--|:--|:----------|:------|
| `no7` | 1 (default, NJOY2016) | MF6 LAW=7 (angle–energy distribution) written as **law 61** | All incident particles, with `newfor`=1 |
| | 0 | MF6 LAW=7 written as **law 67** (avoids the law-61 problems of MCNP6.1/6.2) | All incident particles, with `newfor`=1 |
| `icpel` | 0 (default) | Monotone cubic (PCHIP) interpolation of σ~e~/σ~c~ between the tabulated cosines (NJOY2016 has no interpolation there) | Incident charged particles, elastic tables with LTP ≥ 12 |
| | 1 | Interpolation law of p~ni~ given by ENDF-102; PCHIP only where that law gives σ~e~ < 0. Echoed only if 1 | Same |
| `no61` | 0 (default, NJOY2016) | MF6 LAW=1 data in the centre of mass with Legendre (LANG=1) or tabulated (LANG ≥ 11) angular distributions written as **law 61** | – |
| | 1 | Those data written as **law 67** in the laboratory | Incident charged particles: production blocks and the outgoing particle of the incident type |
| | 2 | As 1, and also for the charged products of incident neutrons | Incident charged particles and charged products of neutrons |

Outgoing neutrons are never converted by `no61`. MF6 LAW=6 data that ACE law 66 cannot represent (two-step reactions, NPSX outside 3–5) are always written as law 67 in the laboratory, whatever these entries. `icpel` is the only new entry whose default is not the NJOY2016 behaviour, because NJOY2016 gives no interpolation at all.

FENDL-3.2d is processed with card 6 `1 1 1 0 0 1` for incident protons and deuterons (`newfor`=1, `iopp`=1, `ismooth`=1, `no7`=0, `icpel`=0, `no61`=1) and `1 1` for incident neutrons (`newfor`=1, `iopp`=1, the other entries at their defaults: `no7`=1, `no61`=0, so law 61 is kept for neutrons). For p and d, `no7`=0 writes the MF6 LAW=7 data as law 67; `no61`=1 changes only d+H-3 (MT51), whose ACE heating times cross section at 6 MeV goes from 0.756 to 0.669 MeV·b.

## 12.2 Incident neutrons

- **Thresholds.** Angular and energy distributions are trimmed to the ACE threshold of their reaction (distributions starting below it produced data at energies where the cross section is zero).
- **Multi-temperature PENDF tapes.** The tape is no longer rewound in the threshold step, which took the grid of another temperature (LANL test 10: 900 K grid used for 300 K).
- **MF6 laws.** LAW=6 (phase space): the mean laboratory energy is exact, ⟨E~lab~⟩ = E~cm~ + ⟨E′⟩ (it was integrated with 11 cosines and jumped when the forward cone crossed a grid point); two-step reactions and NPSX outside 3–5 are written as law 67 in the laboratory, because law 66 gives them the whole available energy (ENDF/B-VIII.1 d+H-3 MT51: mean proton energy 0.691 MeV at 6 MeV instead of 1.381 MeV). LAW=7: conversion to law 67 (`no7`=0). LAW=4/5: all representations. Kalbach–Mann data (`newfor`=0) converted correctly.
- **Heating numbers of the production blocks.** Mean laboratory energies of File 6 LAW=1 spectra given in the centre of mass (new routine `aveep`), with the mean centre-of-mass cosine and the Newtonian centre-of-mass to laboratory transformation; LEP=1 histograms with the value of the lower point (ENDF-6 rule for INT=1).
- **Generalized yields.** Law probability of a generalized-yield reaction evaluated inside the yield range (M. Becker, LANL NJOY2016 pull request #428); work area of a multi-subsection neutron yield cleared between reactions; MF6 given for MT201–207 not used when other reactions already give the particle (double counting).
- **Photons.** MF12 LO=2 cascades with TP (as HEATR, Chapter 5); unified grid for discrete photons.
- **Isomeric targets.** The "ep > e with negative Q" patch uses E + QM and only the points above the limit (Cd-115m MT91).
- **Other.** Smoothing (`ismooth`) of histograms not starting at 0 or 10^−5^ eV; the √E low-energy extension with the conditions of NJOY2016; reaction names for MT10, MT22–45, MT101 and the extended MT numbers; dosimetry MT5 products with MT = 10^6^(50+LFS)+ZAP; incoherent elastic print of thermal tables; check plots with zero cross sections at the axis minimum.

## 12.3 Incident charged particles

- **RECONR.** NJOY2016-IAEA/NDS runs RECONR for charged particles (Chapter 2); the NJOY2016 practice of copying the ENDF tape with MODER and running ACER directly is not needed.
- **Elastic scattering.** σ~NI~ read from MF3 of the ENDF tape; tables with LTP ≥ 12 interpolated between cosines (`icpel`); mixed LTP tables cut at the nearest LTP ≥ 12 table; dummy tables written as pure Coulomb scattering; identical particles with the two-sided convention; two tables at the same energy (change of representation) keep the step of the evaluation (JENDL-5, JEFF-4.0, FENDL-3.2 p+Li-7 at 10 MeV: 1.614 b instead of 1.875 b).
- **Incident particle.** Only the elastic scattering keeps the incident particle; MT5 does not produce it (JENDL-5 p+H-2). This was also the cause of the pure-Coulomb elastic of NJOY2016 for p+p, d+d and α+α.
- **Grid and frames.** The union grid uses MF3/MT2; MF6 LAW=6 forced to the centre of mass with a warning; the mean laboratory energies and the recoil heating as in Section 12.2.
- **Laws.** Laws 4, 44, 67 and 33 have long been used safely in MCNP for charged particles. `no7`=0 and `no61`=1 avoid law 61: LAW=7 and the LAW=1 centre-of-mass data are then written as law 67 in the laboratory.

## 12.4 Photonuclear and photo-atomic data

- **Photonuclear (`iopt`=5).** Neutron yields of MF4 reactions following ENDF-102 (MT180, 181, 199 → 3; 182, 191–193, 197 → 0); yield tables with several interpolation ranges read and written with their interpolation table; Kalbach–Mann NA=0 and 2; law-44 block length; the neutron energy of two-body (γ,n) reactions, (A−a~n~)(E−|Q|)/A with A and a~n~ the target and neutron mass ratios.
- **Photo-atomic (`iopt`=4).** The transition energies of the atomic relaxation are the differences of the binding energies of the subshells involved; the file values are only compared with them (message above 10^−3^; closed transitions listed). The fluorescence energy subtracted from the heating is weighted with the K- and L-shell fractions of the photoelectric effect. With EPDL2025/EADL2025 the heating for Z = 12–100 agrees within 0 to +6 % with a cascade reference above the L1 edge (NJOY2016: down to −62 %).

## 12.5 Size of the ACE array

`nxss` 5×10^7^ → 10^8^ and index formats i9, for evaluations with large File 6 data.
