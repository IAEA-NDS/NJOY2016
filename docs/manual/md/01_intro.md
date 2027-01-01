# 1. Introduction

NJOY2016-IAEA/NDS is the version of NJOY2016 that IAEA/NDS uses to process the FENDL-3.2 library. It is based on NJOY2016.80 [1]. It fixes issues in 21 modules, found while processing FENDL-3.2 and the general-purpose libraries ENDF/B-VIII.1, JEFF-4.0 and JENDL-5, and several modules have new, optional input entries.

## 1.1 Version

The version is identified by `vers='2016.80+'` and the date `vday`, both printed in the header of the output listing. This manual describes vday `28Dec26`. The source is kept in the IAEA-NDS NJOY2016 repository on GitHub, and each update is listed in its file ReleaseNotes.md.

## 1.2 Conventions

- **Issue fixes are always active.** They are not options. Most of them are also present in LANL NJOY2016.80 and have been, or will be, proposed to LANL as pull requests.
- **New input entries are optional.** They are added at the end of existing cards, and their defaults give the NJOY2016.80 behaviour with the issues fixed. The only exception is the ACER entry `icpel`, whose default (0) interpolates the charged-particle elastic scattering between tabulated cosines (Chapter 12). Input decks written for NJOY2016 run unchanged.
- **The settings used by IAEA/NDS are given explicitly in the input**, never through the defaults. Each chapter states them.
- **New entries are echoed** with the other input parameters; their explanation is printed after the full input listing.
- **Outputs keep the meaning and units of NJOY2016**, so that application programs reading them need no change. New quantities are written as new sections (for example ERRORR MT291–298), described in Appendix A.
- **The input instructions in the source code are the reference.** They are reproduced in Appendix C; where they differ from the NJOY2016 manual, the source code is right.
- **New messages** follow the NJOY form `---message from <routine>---`.

## 1.3 Modules changed

The modules not listed (DTFR, CCCCR, RESXSR, POWR, MIXR) are identical to NJOY2016.80 apart from array sizes and formats.

| Ch. | Module | Main changes | New input |
|:--|:--|:----------|:------|
| 2 | RECONR | Neutron vs charged-particle and photonuclear sublibraries; union grid; buffer reads; unresolved range; steps, thresholds and precision of the energies; grid of incident charged particles; sections read on the tape; l up to 5 | card 3: `iyld` |
| 3 | BROADR | Panel search (broadened values within about 10^−6^ of the Doppler integral); MT4 of isomeric targets; thinning across pages; nodes of discontinuities, section starts, range limits and yield energies always kept; forced upper limit above the resolved range; message for temperatures broadened from data already broadened; tapes of UNRESR or PURR refused; resolved-unresolved overlap; small reactions in the convergence test; depth of the bisection stack | – |
| 4 | UNRESR | Laplace method for the self-shielded cross sections (no sampling, GOE level statistics), floor of the total and probability tables (MT153) as PURR; l=3 to l=5 sequences; INT law of the parameters; total as the sum of its reactions; temperatures searched on the tape; validity messages | card 2: `iurm`, `smin`, `nbnd`, `itab` |
| 5 | HEATR | KERMA and damage energy of capture, fission, multi-particle, File 6 and MT5-residual reactions; MF12 LO=2 cascades; kinematic KERMA; unit base between incident energies; one 8-point Gauss rule for the damage integrals; residuals that break up | `kkerma`, `mtrec`, up to 10 partial KERMAs |
| 6 | THERMR | User grid of inelastic incident energies; coherent elastic temperature | `mgrid`, card 5 |
| 7 | GROUPR | Weighting flux at the quadrature points; angular distributions; MF6 and coherent elastic data; unit base between incident energies and threshold tables | – |
| 8 | GAMINR | Weighting at the quadrature points; iwt=3 weight from 10 eV to 60 MeV | – |
| 9 | ERRORR | MF31, MF32+MF33 (resolved and unresolved ranges), MF34, MF35 and MF40 processing; several runs per job; covariance checks; Doppler-broadened sensitivities; covariance of σ·a~l~ | card 3: `ndop`, `npg`; card 7: `ireg`, `mt34`, `il0` |
| 10 | COVR | New ERRORR sections; eigenvalue checks | – |
| 11 | MATXSR, WIMSR | MATXS format, up to 9999 groups; WIMS-D conventions | – |
| 12 | ACER | Incident charged particles, photonuclear and photo-atomic data, MF6 laws 6 and 7, thresholds and threshold tables, spectra with several interpolation laws, multi-temperature tapes | card 6: `no7`, `icpel`, `no61` |
| 13 | PURR | No negative values in the probability tables, also with LSSF = 0; floor of the sampled total; total as the sum of its reactions; temperatures searched on the tape; several materials; bands that add up to the total; chi-squared widths; wings of the resonances; limits of the bands | card 2: `smin`, `iband` |
| 14 | GASPR | Breakup and decay of residuals; MF6/MT5 balance; LR=1 levels | card 1: `idec`, `mt5opt` |
| 15 | MODER | ERRORR tapes with several blocks; MF40 layouts; number of directory cards | – |
| 16 | Others | PLOTR, VIEWR, LEAPR, SAMM, MATHM, UTIL, ENDF, MAINIO: array sizes, precision, portability | – |

## 1.4 Compilation

The code compiles as NJOY2016, with CMake and a Fortran 2003 compiler (gfortran 7 or later). A makefile for gfortran under Windows is also provided. Array sizes are larger than in NJOY2016.80 (Chapter 16); the code checks them and gives a message when a limit is reached.
