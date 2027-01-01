# Release Notes&mdash;NJOY2016
Given here are some release notes for NJOY2016. Each release is made through a formal [Pull Request](https://github.com/njoy/NJOY2016/pulls) made on GitHub. There are links in this document that point to each of those Pull Requests, where you can see in great details the changes that were made. Often the Pull Requests are made in response to an [issue](https://github.com/njoy/NJOY2016/issues). In such cases, links to those issues are also given.

## NJOY2016.80+ (IAEA-NDS, 28 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 28Dec26. HEATR:
recoil of the capture photons given in File 6, isomeric targets, fission photons given in File 6, MT5 reactions without residual,
negative Legendre expansions of File 6, discrete levels computed at every energy, photons lumped in MT3 and partial kermas, user Q values, primary photons given in File 6 (also GROUPR), two-body reactions of File 6 at every energy, damage of products given in the laboratory system, damage of the capture recoil with photon spectra; ACER: File 5 tables with several interpolation laws; GROUPR: H-1 capture photon, steps of laboratory File 6 spectra, flux calculator parameter beta, unit base with both edges and threshold tables; acer threshold tables; HEATR, GROUPR and ACER: MF12 LO=2 transitions between nearly
equal levels; GROUPR: File 6 photon tables given in the centre of mass, centre-of-mass conversion, ends of the matrix rows (also
GAMINR) and speed; ENDF: integrals and interpolation with the laws 3-5; HEATR, GROUPR and ACER: threshold placeholder tables
above the threshold; HEATR: File 6 photons given in the centre of mass and the Kalbach slope (NJOY2016 issues). Second part
of the same version: GASPR: break-up levels MT600-849, yields with their interpolation laws, common grid of the output tape
(new parameter tolgr), repeated energies, Li-10; HEATR: common grid of the output tape (new parameter tolgr), recoil table of the MT5 residuals at every node, photons lumped in MT3 (two-step distribution,
fission, capture below the first inelastic threshold), kkerma rules independent of the partials requested, reactions
whose charged particle is not described, speed; HEATR, GROUPR and ACER: File 6 tables that do not cover the range of the
reaction, File 5 probabilities that do not add up to 1; ACER: heating of charged particles at the first energy. Third part of the
same version: RECONR: unresolved range with l = 3, unresolved tables shorter than their range, competitive width with
MLBW, last panel of histogram sections, step after the second point of a section, negative elastic cross sections
without resonance parameters, non-linear interpolation laws in narrow panels (NJOY2016 issues). Fourth part of the same version: RECONR: new input iyld (energies of the File 6 yield tables and of nubar as
nodes of the grid), last node of the node list, first point of a section above 1 eV, data below a threshold, energies
closer than the precision of a text tape, small-argument form of the Reich-Moore R-function, interpolation of the
unresolved parameters (NJOY2016 issues), message for redundant sections that are not the sum of their parts; RECONR
and ACER: grid for incident charged particles with steps of at most 1.02; HEATR: sides of steps kept with tolgr. Fifth part of the same version: BROADR: nodes of the discontinuities, section starts, resonance-range limits and
yield energies kept on the output grid; forced upper limit above the resolved range; thermal capture g-factor; material
without a reaction to broaden; sign of a forced limit (NJOY2016 issues); message for temperatures broadened from
data already broadened. Sixth part of the same version: BROADR: input tapes of UNRESR or PURR, materials not on the tape and final
temperatures below the starting one stop with an error message; resolved-unresolved overlap; LRP = 2; MT4 without levels;
thinning only with the limit near the top energy; first point above the limit at the end of a page; small reactions in the
convergence test (NJOY2016 issues). Seventh part of the same version: BROADR: depth of the bisection stack; RECONR and PURR:
partial cross sections of the unresolved range that are not positive with LSSF = 0 (NJOY2016 issues). Eighth part of the
same version: RECONR, PURR and UNRESR: total of the unresolved range as the sum of its reactions, competitive widths
below the inelastic threshold; PURR and UNRESR: temperatures of the input, several materials, reduced energy grid,
directory; PURR: total of each band of the probability tables, chi-squared widths, wings of the
resonances (NJOY2016 issues), option iband. Ninth part of the same version: ACER: phase-space law 66, total photon
production, discrete photon lines, L-shell fluorescence of the photo-atomic files, probability tables as factors, reactions with several subsections of the
emitted particle; GROUPR: interpolation law after a change of region, relativistic 1/v; HEATR: photon spectra of
File 15 between incident energies (NJOY2016 issues). Tenth part of the same version: ACER: energy grid of incident charged
particles, neutrons per fission, equal light products, check run; GROUPR: spectra of File 6 near thresholds, end of the data, recoil matrices,
flux read from tape (NJOY2016 issues). Eleventh part of the same version: MATXSR: fine group structures, delayed spectra, checks of
the input and speed; GAMINR: incoherent scattering of light elements (NJOY2016 issues); GROUPR: norm of the elastic matrices of heavy nuclides. Twelfth part of the same version:
ACER: photon sections of File 13 with nodes very close to each other in the energy grid (NJOY2016 issue). Thirteenth part of the same version:
HEATR and BROADR: nodes that are not needed in the energy grid. Fourteenth part of
the same version: ERRORR: resonance parameter covariances (File 32) in the resolved and unresolved ranges, nonelastic cross section, energies above the
derivation formulas, runs in the same job and input options (NJOY2016 issues). Fifteenth part of the same version: RECONR, HEATR, GASPR and ACER: sections of the
evaluation read on the tape instead of the directory of File 1; MODER: number of directory cards; ACER: one tape given twice; VIEWR: long curves and logarithmic axes; RECONR, UNRESR, PURR, ERRORR and SAMM: orbital
angular momentum up to l = 5; ERRORR: pairs of reactions, formulas and resonances of File 32 that are not in File 2 (NJOY2016 issues); larger arrays, all checked.

  - heatr tabsq6 (MT102 with File 6 photons and no recoil distribution): the continuum photons had twice their
    weight against the discrete photons, and histogram spectra (LEP=1) were taken lin-lin. Heating and damage
    of capture at thermal energies were wrong. MT301 at 0.0253 eV against an independent calculation: V-51
    1.318 -> 1.0000, Co-59 1.313 -> 1.0000, Ni-58 1.223 -> 1.0000 (ENDF/B-VIII.1), Zr-90 1.020 -> 1.0000
    (JEFF-4.0). The effect is below 0.1 % above some 10 keV in these files (up to 400 keV in Ti-48 of FENDL-3.2d).
  - heatr hconvr, groupr conver, acefc convr (MF12 LO=2): a transition was given to every level within 1e-4 of
    its final energy, so two nearly equal levels took the same transition and the cascade below was counted
    twice. Each transition now goes to one level, the nearest within 1e-4, and transitions with the same final
    energy are added. ENDF/B-VIII.1 Tm-170 (levels at 183.190 and 183.200 keV): photons of MT59 483.8 -> 247.2
    keV per reaction (level energy 247.15 keV), MT301 at 0.7 MeV 0.38 -> 1.0000 of the energy balance. Two
    nearly equal levels are found in 15 files of ENDF/B-VIII.1 and 2 of JEFF-4.0.
  - heatr nheat: inelastic levels (MT51-91) without File 6 of isomeric targets: the energy of the isomer (QM)
    is now in the energy balance (it was zero). ENDF/B-VIII.1, 21 files: Hg-197m1 MT301 at 1 MeV 0.33 -> 1.0000
    of an independent balance, no more negative values at thermal energies. No change for targets in the ground
    state.
  - heatr nheat (fission with File 6): the prompt fission photons given in MF6/MT18 were not taken out of the
    heating when photons are transported (those of Files 12 and 13 were). Their energy is now subtracted, and the
    photon partial MT442 gets the photon energy. ENDF/B-VIII.1 and JEFF-4.0 Th-232, Pa-231, Pa-233, FENDL-3.2d
    Th-232: MT301 -0.7 to -1.0 % at 10-14 MeV, -2 % at 30 MeV, -3 to -6 % at 60 MeV; no change below 5 MeV.
  - heatr mt5tab (recoil of the MT5 residuals not given with a distribution, IAEA model): one rule for the reactions
    without residual. Where the residual yields of MF6/MT5 sum to less than 0.95, one extra residual is added for
    the reactions without residual, with the charge and the nucleons missing per such reaction rounded down to
    integers, when this is a nucleus; never when the products of the section exceed the charge or the nucleons of
    the compound by more than 0.1 % at any energy (message). Before, an effective residual (fractional Z and A) was
    added only where the section gave no residual at all. FENDL-3.2d N-14 (residual yields sum to 0.03-0.08): MT301
    +40 % at 21 MeV, +17 % at 100-150 MeV; O-18: +117 % at 25 MeV, +5 % at 200 MeV; damage up to +70 to +100 %.
    Removing residuals from complete evaluations (JENDL-5 O-18, FENDL-3.2d Al-27, Fe-56) the kerma of MT5 of the
    full file is recovered within 0.99-1.06. Sections without residuals change by up to 0.2 % (heating) and 2.4 %
    (damage).
  - heatr getsix, h6ddx, h6dis (File 6, LAW=1 with Legendre coefficients in the cm system): where the Legendre sum
    was negative it was set to zero and the distribution was not renormalized, so the product left with more energy
    than the file gives. The expansion is now integrated with its sign (the mean energy depends on the first two
    coefficients only). ENDF/B-VIII.1 Zr-91: mean energy of the MT91 neutron at 19 MeV 13.001 -> 12.862 MeV (value of
    the file), MT301 +1.1 % at 18-19 MeV; Zr-93: MT301 +1.7 % at 15 MeV; I-127: damage -0.5 % at 30 MeV. 209 of 2138
    neutron files of FENDL-3.2d, ENDF/B-VIII.1, JEFF-4.0 and JENDL-5 have negative values; the other 205 change by
    less than 0.01 %. Where the signed energy or damage of a secondary energy is negative (expansion without sense)
    the values set to zero and renormalized are used, with a message.
  - heatr disbar (elastic scattering and discrete levels without File 6): the mean secondary energy and the damage
    were computed at the ends of panels of 10 % in incident energy and interpolated linearly inside. This is exact
    for elastic scattering, but for a level the secondary energy goes as 1 - threshold/E and the heating was too
    high at every energy inside a panel. Every energy is now computed (no measurable run time). FENDL-3.2d Fe-56:
    inelastic heating (MT304) -8.0 % at 1.05 MeV, MT301 -2.5 % at 1.14 MeV; U-238 MT301 -1.6 % at 0.14 MeV; W-184
    -1.0 % at 1.0 MeV; Na-23 -0.9 % at 4.7 MeV; no change where the levels are given in File 6 (Al-27, Si-28, V-51,
    Pb-208) or for elastic scattering. Against an independent calculation the heating of the levels is now within
    0.003 % (Fe-56, Na-23, W-184, C-12). The damage no longer starts from zero over a whole panel at the onset of
    the elastic damage (the first 10 % above it was far too high, 3-12 % up to twice the onset).
  - heatr gheat (photons given lumped in MF12/MT3 or MF13/MT3, 161 of 2138 neutron files of the four libraries):
    their energy was taken from MT301 and MT303 only, so the partial kermas of the nonelastic reactions kept it
    (sum of the nonelastic partials 5 to 130 times MT303 at 1-20 MeV in FENDL-3.2d Mo-95, Co-59, Hf-178). Model
    of the IAEA version: after the capture share and the part given to MT304 below the first thresholds, the rest
    is distributed among the nonelastic reactions without their own photon data at that incident energy, in
    proportion to their heating above the lower kinematic limit (one factor per energy, never above 1, so that no
    partial goes below its limit; nothing where no reaction can take it). The range of incident energy of each
    photon section is used (FENDL-3.2d U-235 gives the photons of MT4, MT18 and MT102 up to 1.09 MeV and all of them
    in MT3 above). Only the partial kermas requested change; MT301, 302, 303, 442, 443 and 444 do not. Messages give
    the first energy and the number of energies of the distribution, and where the MT3 photons exceed what the
    reactions can give. Sum of the nonelastic partials minus MT303 at 5-20 MeV: Mo-95 10.1 -> 0.00, Co-59 4.7 ->
    0.00, Hf-178 41.5 -> 0.42 times |MT303|. Not used with kkerma=1 or local=1.
  - HEATR, user Q values (nqa, cards 4, 5 and 5a): a constant user Q was ignored without a message for the
    reactions without File 6 at MT > 100 (capture, (n,p), MT600-849), and for MT102 with its own photons the
    neutron and photon parts used different Q values (MT402 and MT301 off by -sigma (Quser - Qfile)); it is now
    used for every reaction it is given for, as the tabulated one. A tabulated user Q ending with negative values
    lost its last values (work array flag -1e-9); it is now read complete. Results without user Q do not change.
  - HEATR, primary photons given in File 6 (discrete lines with negative energy): the absolute value was taken as
    the photon energy. That is right for ENDF/B-VIII.1, which gives the photon energy at each incident energy, but
    not for JENDL-5 (480 neutron files), which gives the binding part: the term E AWR/(AWR+1) was missing in the
    photon energy (local=1: capture heating per capture 0.96 of E+Q in Co-59 at 1 MeV, 0.5 in C-13 at 10 MeV) and
    in the capture recoil (0.2 to 1 %). The term is now added unless the file has the ENDF/B-VIII.1 header (NLIB=0,
    NVER=8, LREL=1, the test ACER already uses), with a message. Results for other files do not change.
  - HEATR, two-body reactions given in File 6 (LAW=2, recoil given as LAW=4 or generated): the mean energy and the
    damage were computed only at the incident energies of the angular table and interpolated linearly between them,
    starting from zero where the first table energy is rounded below the threshold. The damage was too low between
    the table energies, above all for tables with two or three incident energies. They are now computed at every
    incident energy. Damage (MT444) of the FENDL-3.2d files: Cl-35 +20.7 % at 7 MeV, Al-27 +12.8 % at 10 MeV and
    +8.2 % at 14 MeV, Si-28 +8.6 % at 1.859 MeV, 1 to 5 % just above the inelastic thresholds of about 30 more
    files. Heating changes by 0.25 % at most. Test results do not change.
  - HEATR, products given with LAW=1 in the laboratory system (the residual nuclei of MT5 in the files extended to
    150-200 MeV): the damage was integrated over the secondary energy with the trapezoid on the grid of the file,
    which is too low because the damage function is concave. It is now integrated with 8 Gauss-Legendre points in
    every interval, as the centre-of-mass spectra already were. Damage (MT444) of 113 FENDL-3.2d files: +0.1 to
    +1.2 % at 20 MeV, +2 to +11 % at 100 MeV, +5 to +27 % at 150 MeV and up to +41 % at 200 MeV (S-32). Heating
    and test results do not change.
  - HEATR, damage of the capture recoil when the capture photons are given as spectra: the damage function jumps
    from zero at the displacement threshold, and for heavy nuclei the recoil energy of the photons crosses it inside
    the intervals of the photon spectrum, so that the 4-point rule used there did not converge. The intervals are now
    divided at that photon energy. The damage and recoil integrals of HEATR now use one 8-point Gauss-Legendre rule.
    Damage (MT444) below 0.1 MeV: Th-232 -12.3 %, Ta-181 +4.4 %, 1 to 2 % in 14 more heavy nuclei of FENDL-3.2d;
    nothing above 0.1 MeV; heating unchanged. Tests 08, 13 and 26 change by up to 1 % in MT444.
  - HEATR, residual nuclei of MT5 given without distribution (recoil from the momentum balance, IAEA version): where
    the light particles of the file carry more forward momentum than the incident neutron, the damage was too low.
    Corrected, with a message that tells where the file does not conserve momentum. Damage (MT444) of FENDL-3.2d:
    U-235 +12.3 % at 90 MeV, U-238 +9.6 % at 100 MeV; no other file changes. Test results do not change.
  - HEATR, upper kinematic limit (MT443): for reactions that emit several particles and give no recoil data the recoil
    of the residual came from a one-particle formula (File 6 reactions without residual; (n,2n) and (n,3n) of Files 4/5),
    3 to 18 % low per reaction. The upper limit now uses the momentum of all the emitted particles. MT443, and MT301
    with kkerma=1, are 1 to 6.8 % higher above 5 MeV in 87 of 208 files; MT301 with kkerma=0 or 2 and the damage do
    not change. Test 79 changes in MT443 by up to 6 %, tests 24 and 26 by 0.02 %.
  - HEATR, damage of reactions whose residual nucleus breaks up (flag LR of File 3: levels and continuum inelastic of
    Li-6, Li-7, B-10, C-12, N-14, O-16): the damage was that of the unbroken residual. It is now the damage of the
    fragments (two fragments: integral over the decay angle; three or more: mean energies). MT444 is 10 to 20 % lower
    in Li-6, Li-7, B-10 and C-12 at 4-20 MeV, 4 % in N-14 and 7 % in O-16; the heating does not change. Test 01
    changes in MT444 by -13 to -19 % at 14-16 MeV. The same is done for the two-body recoil of a File 6 reaction with
    a break-up flag (B-10 (n,t0)Be-8, Be-8 -> 2 alphas): MT444 of B-10 another 3 to 6 % lower at 4-18 MeV.
  - HEATR, File 6 section whose residual nucleus is given with LAW=0 (no distribution; not MT5, capture or fission):
    the residual was skipped and no recoil was generated, so the reaction had no recoil in the kinematic limit and no
    damage of the residual. The section is now treated as "recoil not given" (recoil generated from the last light
    particle, with a message). Only ENDF/B-VIII.1 Mn-54 (MT24), Os-191 (MT24) and Pm-145 (MT103) change: MT444 by up
    to +1.1 %, MT443 by up to +0.3 %; the heating does not change. No test changes.
  - HEATR, damage of reactions that emit several particles and have no File 6 ((n,na), (n,np), (n,2a), (n,pa) ...; IAEA
    model): each energy of the sequential emission is now shared by the particle and the nucleus left, so that the
    products carry no more than the available energy (the recoil of the residual was added on top). MT444 is lower by
    up to 0.7 % at 14-20 MeV (Mg-24), by more than 0.1 % in 10 of 225 files; the heating does not change. Tests 08, 13
    and 79 change in MT444 by 1e-5 to 1.5e-4.
  - HEATR, partial kermas: MT316 now includes the (n,2n) given by levels (MT875-891); MT401 and MT447 include MT155,
    182, 191-193 and 197 (neutron disappearance of ENDF-102); a partial 300+MT above 447 (MT152-200, MT600-699) is now
    the heating of the reaction (it was stored as its damage: only 444-447 are damage values); a partial above 999
    stops with a message. MT301, MT443, MT444 and the tests do not change.
  - HEATR, spectra given at a set of incident energies (File 5 tabulated spectra, File 6 LAW=1 and LAW=7): between two
    incident energies the mean energy and the damage are now computed from the two spectra brought to that energy by
    unit-base interpolation in the secondary energy, for every interpolation law but the histogram (the values of the
    tables were interpolated lin-lin whatever the law, which made false peaks in the energy-balance heating between
    the table energies). Laws 11-15 are treated as 21-25. The interval that starts at a degenerate threshold table
    keeps the previous treatment. The Kalbach slope routine keeps its separation energies between calls (same results,
    HEATR faster). MT301, MT443 and MT444 change between table energies; tests 08, 13, 19, 21, 24, 26, 72, 79 and 90
    change by 0.5 to 6.2 %.
  - HEATR, residuals of MT5 without distribution (IAEA model): the table of their recoil heating and damage now has
    the energies of the yields of the light particles besides those of their distributions (the table was interpolated
    lin-lin between distribution energies, across yield points: damage up to 6 % off between 100 and 200 MeV in files
    with distributions 40-50 MeV apart). MT301 changes by less than 0.2 %; the tests do not change.
  - HEATR, MT5 reactions without residual (IAEA model): the extra residual enters gradually where the sum of the
    residual yields falls below 0.95 (full from 0.90) instead of at once, which made a step of the recoil heating and
    damage. Damage 2-5 % lower just above the crossing in a few files, above 20 MeV; the tests do not change.
  - HEATR, damage of elastic scattering near its onset: the angular integral is taken over the cosines whose recoil
    is above the displacement energy (the fixed Gauss rule ran across the step of the damage function: 4-8 % off up to
    twice the onset energy, about 1 % up to ten times). Damage changes below about 100 keV only; tests 01, 08, 13, 24,
    26, 72, 79 change.
  - HEATR, energies of the sections it writes (MT301, MT443, MT444, partial kermas): written with the 9 digits of the
    grid of the PENDF tape (they were rounded to 7 digits, which gave repeated energies with different values where
    the grid of narrow resonances needs more digits, mostly in unbroadened tapes). The tests do not change.
  - GROUPR, primary photons given in File 6: the term E AWR/(AWR+1) was added to the line energy for every library.
    For the ENDF/B-VIII.1 files (Ta-180m, Pt-190 to Pt-198), which give the photon energy at each incident energy,
    it was counted twice in the photon production matrices (Pt-196 capture: primary line to the ground state at
    7.9 MeV instead of 6.84 MeV for 1 MeV neutrons). GROUPR now uses the header test of ACER (NLIB=0, NVER=8,
    LREL=1), with a message. Results for other files do not change.
  - acer acelf5 and acelpp (File 5 and File 15 secondary-energy tables): a table was written to the ACE law 4 with
    the interpolation law of its last region for all its points. Tables with more than one law, or a law other than
    histogram or lin-lin, are now linearized with the laws of the file (0.9 %) before the ACE table is built, with a
    message. FENDL-3.2d C-12 MT91: mean neutron energy +31 % at 8 MeV before, 0.05 % now; Cd-106 MT16 +4.1 % at
    12 MeV. Such tables (laws 2, 4, 2) are found in 11 files of FENDL-3.2d, 77 of ENDF/B-VIII.1 and 1 of JENDL-5
    (NJOY2016 issue).
  - groupr gam102 (capture photon of H-1 given in MF6/MT102): the photon changes group at the incident energies
    where its energy crosses a photon group bound; the group bounds themselves were taken as incident energies, so
    the split between two photon groups was wrong by up to 0.10 of the row in the neutron groups with a crossing
    (175 x 24 groups). A product outside the group structure is not scored (NJOY2016 issue).
  - groupr f6lab (laboratory File 6 spectra, lin-lin in E'): steps of a table (first point above zero energy with
    a value, last point with a value, repeated E') now have a grid point on each side in the integration over E',
    as histogram tables have. Before, a ramp was added below the first point and half of the last interval was
    lost; the normalization of the row moved the difference to the other groups, and rows built only from
    two-point threshold tables were lost. ENDF/B-VIII.1 Zr-91 MT16 photons at 9.75 MeV: integral over E' 0.81 of
    the yield and 0.13 of the row in the highest photon group before, 1.00 and 0.29 (the reference) now. Matrices
    change in the first groups above thresholds; groupr is 3 to 8 % slower (NJOY2016 issue).
  - acer, incident alphas: MT36 (a,t2a) and MT45 (a,npa) were left out of the list of the reactions that emit an
    alpha by an operator precedence ("mt.eq.36.and.mt.eq.45"): no outgoing alpha for them in the ACE file. MT45 is
    given in 234 alpha files of JEFF-4.0 and in JENDL-5 a + Li-6 (2.3 % of the total cross section at 15 MeV)
    (NJOY2016 issue).
  - groupr, spectra between the incident energies of File 6 (LAW=1, 7) and File 5 / 15 tables: unit base with both
    edges (only the upper edge was used: tables starting above E'=0, mostly photons, were shifted; ENDF/B-VIII.1
    Ta-181 MT17 photons at 15.5 MeV: 0.45 of the photons in 0.3-0.5 MeV, 0.12 now); interpolation laws 11-15 treated
    as 21-25 (File 5 spectra were set to zero); threshold placeholder tables (narrower than 1e-3 of the next table)
    give the shape of the next table between the interpolated edges instead of being stretched, with the same mean
    energy as heatr; the two-point "patch" no longer writes on angular parameters. Changes in the groups just above
    thresholds (NJOY2016 issues and model change).
  - heatr, groupr and acer, Legendre expansions of angular distributions that become negative at some cosines (truncated
    series): one rule in the three modules. The negative values are removed keeping the norm, the mean cosine and the
    second moment of the evaluation, so the mean energy is kept. Before, ACER raised them to a small value and
    renormalized (elastic recoil energy of the ACE file up to 2 to 4 times that of the evaluation for U-238 at 30 MeV, N-14
    and O-16 at 150 MeV), GROUPR gave negative elements with narrow groups, and HEATR used them in the damage. Heating
    numbers do not change; most files have no such data or negligible ones (NJOY2016 issue).
  - groupr, interpolation laws 3-5 between the incident energies of spectrum tables: unit base instead of Cartesian, as
    HEATR (one reaction in the four neutron libraries: FENDL-3.2d Co-59 MF5 MT16) (NJOY2016 issue).
  - acer, threshold placeholder tables of the secondary-energy spectra (0 to 1e-5 eV or 0 to 1 eV at the threshold;
    File 5, 6 and 15): the ACE table placed there now has the shape of the next table, compressed into the range of the
    placeholder. Transport codes stretch the placeholder over the interpolated range, and its arbitrary shape was
    sampled in the first interval above every threshold (mean photon energy there 0.62 to 1.27 times that of the
    evaluation in five cases; equal now). Same rule as GROUPR and same mean energy as HEATR. Cross sections, heating
    numbers and particle heating do not change; the ACE files are 0 to 4 % longer. The 3D plots of ACER do not use
    these tables to set their scales (model change).
  - groupr anased and hnab: the heterogeneity parameter beta of the flux calculator was overwritten when a Watt or
    Madland-Nix fission spectrum of File 5 was processed (undeclared local name), and the flux of the next
    temperature was computed with that value (ENDF/B-V U-235: flux of the second temperature -3.6e133). beta is now
    local in both routines. No such spectra in the present libraries (NJOY2016 issue).
  - groupr, acer and heatr, latent issues of rarely used data paths (NJOY2016 issues), each confirmed with a test
    that fails in NJOY2016.80: level energies of MF12 LO=2 cascades taken as QM - QI (a level without its own
    section had the energy -QI, right only for inelastic scattering); MF12 LO=2 lists longer than one page (crash or
    lost transitions); discrete lines of centre-of-mass File 6 tables (groupr dropped them when the table also has
    a continuum; groupr and heatr took the Legendre coefficients one place too far); tabulated angular distributions
    LANG=11-15 normalized as f0 b / int b dmu (groupr, heatr); File 6 LAW=7 converted to Legendre coefficients with
    an 8-point Gauss rule on each cosine interval (one rule over (-1,1) before: errors of 2-5 % in P2-P4; JEFF-4.0
    Be-9 MT875-890 rows change by up to 0.05); sqrt(E) extension of the lowest delayed-neutron bin only for one
    histogram region from zero; two-point patch of groupr only for a continuum without lines (isotropic, range
    aprime E/(A+1)^2, no reversal of falling tables); acer: MT18 spectra extended above 10 MeV without the 1e-6 f
    left at zeros or NaN (ENDF/B-VIII.1 U-235, tests 24 and 82), Watt interpolation tables, heating per collision
    divided by the complete total, MF10 sections with several interpolation regions, array limits (MT875-890
    cascades, thresholds, Madland-Nix points). Only the MT18 extension and LAW=7 change results of the present
    libraries.
  - groupr ll2lab, thinning of File 6 LAW=7 tables converted to Legendre coefficients: the chord used to decide whether a
    secondary-energy point can be removed had its weights swapped, so the steps of histogram tables were removed (JEFF-4.0
    Be-9 MT875-890: up to 0.033 of a row between final groups), and removed points were not checked again. The chord is now
    right, every removed point is checked against the new chord and the tolerance is 0.1 % (NJOY2016 issue).
  - Tests 24 and 82: reference tapes updated (MT18 spectra above 10 MeV).
  - acer, photonuclear ACE files: the mean energy of File 6 LAW=1 tables with discrete lines (lines summed as lines;
    before: zero or negative, JEFF-4.0/TENDL capture photons) and of narrow tables (continuum from its first point;
    before: half the energy); two-body energies (LAW=2, LAW=4) subtracted from the heating instead of added (H-2 heating
    5 times too high); capture in File 6 without recoil counted once; MF3 MT201-207 no longer summed into the total;
    File 6 LAW=3 processed (ACE law 33, isotropic) instead of stopping (NJOY2016 issues; LAW=3 is new).
  - acer, photonuclear ACE files: File 6 LAW=6 (n-body phase space, ACE law 66) is defined for a projectile with mass
    and is not valid for incident photons: ACER now stops with a message giving the MT and the product (before, the
    law reached the ACE writer without a branch in acephn).
  - groupr, File 6 photon tables given in the centre of mass (LCT=2): they were used as laboratory tables (no Doppler
    broadening, lines with P0 only). They are now converted to the laboratory relativistically: the continuum at each
    incident energy of the file, each discrete line as its Doppler box gamma E0 (1 -+ beta) with all its Legendre
    moments; lines given in the laboratory also carry all their moments. Synthetic test (O-17 MT16 photons at 20 MeV,
    1236 fine groups): 0.32 of a group off before, 1e-4 now. Also: getgfl (MF14) passed an uninitialized system flag to
    getco (Legendre coefficients integrated numerically or a stop, depending on the stack); getsed keeps the table
    search pointers from one final group to the next (ENDF/B-VIII.1 U-235 fission matrix 6.6 times faster).
  - groupr cm2lab and f6ddx (centre-of-mass tables converted to the laboratory): the upper point of the last panel was
    never written, so the area of the last interval was missing (FENDL-3.2d Fe-56 MT16 at 140 MeV 1.43 % of the table);
    f6ddx took an energy within 5e-6 of the next tabulated point in the following interval, where the value was
    extrapolated (JENDL-5 Pu-240 primary capture lines given as narrow triangles: 1.2-1.9 times the exact laboratory
    density). With the kinks of both edges of the Doppler window as panel ends, the largest row error of 39 materials of
    four libraries fell from 6.0e-3 to 1.0e-3 (neutrons) and 7.2e-3 to 2.0e-3 (photons).
  - groupr speed (results unchanged or within 1e-4 of a row): Legendre recurrences in line in getdis; each File 5/15
    table integrated once (cumulative integrals); crossings of the final group bounds computed once per pair of File 6
    tables; Simpson's rule in the photon panels of File 6 except the panel that starts at a cut (6 Lobatto points
    there): against 10 points in every panel and cuts four times denser the largest row error is unchanged, the photon
    matrices are 25 % faster.
  - endf gral and terp1, interpolation laws 3-5: the integral of a table interval used a series up to |z| = 0.1 (errors
    up to 4.3e-5), now only up to 1e-3; laws 4 and 5 with a zero end point or a change of sign, where ln(y) is not
    defined, gave 0 or NaN: the interval is now taken as linear in x. Only real case found: JEFF-4.0 Pd-105 MT102 above
    30 MeV.
  - groupr displa and gaminr dspla, ends of the matrix rows: the final groups at both ends of a row were removed below a
    fixed 1e-9 b, so rows near the thresholds lost part of their sum or were not written (FENDL-3.2d O-16 MT22: 0.75 of
    the MF3 value at threshold; 38 rows of Bi-209 missing). Now removed only below min(1e-9 b, 1e-6 of the row) (1e-12
    for P0 only), rows below 1e-12 b not written; gaminr always divides by the flux. Row sums equal MF3 within 5.6e-6.
  - heatr, groupr and acer, threshold placeholder tables given also above the threshold (TALYS-based files always: 77
    of 192 FENDL-3.2d, 232 ENDF/B-VIII.1, 523 JEFF-4.0 and 91 JENDL-5 files): the products had no energy between the
    placeholders, where the cross section is not zero. One rule in the three modules: the placeholders take the energy
    of the kinematic threshold -QI(A+1)/A and the spectra are interpolated by unit base from there to the first table
    with content (not for MT5 nor Q >= 0; tables with lines are data). FENDL-3.2d MT301 (kkerma=3) C-13 -13 % at
    16 MeV, Ne-20 -6.3 %, O-18 -4.7 %, P-31 -4.3 %.
  - heatr getsix, File 6 photons given in the centre of mass (LCT=2, or LCT=3): they entered the energy balance with
    their centre-of-mass mean energy; now with the laboratory mean energy gamma (<E'> + beta <E' mu'>), with a message.
    All such tables of the four libraries are isotropic: FENDL-3.2d MT301 at most -0.009 %.
  - heatr, Kalbach systematics (LANG=2) between the incident energies of a table: the slope a was computed with the
    energy of each table, now at the incident energy (ENDF-102 a = a(Ea, Eb,cm)): FENDL-3.2d N-15 MT5 He-3 mean energy
    -0.32 % at 130 MeV corrected, MT301 at most +0.16 %. The slope given in the file (NA=2) was ignored by heatr (always
    computed; no file of the present libraries has it): now used, as GROUPR and ACER do.
  - gaspr: the levels MT600-849 with a break-up flag (LR = 1, 22-36) are used instead of the sums MT103-107 (JENDL-5
    C-11: proton production 12 times larger at 10.5 MeV, alphas -66 %; Ne-20, Ne-21 alphas +5 to +6 %); the number of
    records of MT203-207 in the dictionary includes the header records; a yield table of File 6 that ends with a non-zero
    value gives a step to zero in the sums (FENDL-3.2d Re-187 MT204 is zero above 180 MeV, with a message); no repeated
    energy at the gas threshold; every yield is evaluated with its own interpolation law at the MT1 points, also in the
    sums of tables; the MF6/MT5 yields are read with bound checks (long tables stopped the code). By default the output
    keeps the MT1 grid of the input tape.
  - gaspr, new sixth parameter of card 1, tolgr (default 0 = the tape as before): the nodes needed for MT203-207 to be
    linearly interpolable within tolgr are added (energies of the File 6 yield tables above the threshold of each
    reaction, both sides of their steps, and a bisection of yield x cross section) and every section of Files 3, 10, 13
    and 23 of the temperature, the files that RECONR writes on its union grid, is written on the common grid; the tape
    is written directly when no node is needed. Meant for runs without HEATR (after HEATR with its tolgr few or no
    nodes are left to add). FENDL-3.2d, 192 files with 0.005: 815 nodes added (0.02 %), intervals with the midpoint off
    by more than the tolerance 371 -> 0 (W-184 helium production was 78 % low at 35 MeV).
  - gaspr: a repeated energy of MT1 (a step that survives only as two equal energies on a text tape) is written with
    its two sides; it was written once, with the values of the upper side (JEFF-4.0 B-10 at 20 MeV: MT205 -0.64 % in
    the group 19-20 MeV; also ENDF/B-VIII.1 F-19 and Pb-204, JEFF-4.0 F-19). File 6 yield tables of an exclusive
    reaction that do not cover its range (levels with LR=1, ACER-equivalent mode) keep their first or last yield outside
    the table, with a message, as HEATR, GROUPR and ACER. Li-10 is in the table of unstable residuals, with the
    beta-delayed decays: it is unbound (n + Li-9 at once; the neutron is not a gas particle) and its alphas are those
    of the beta decay of Li-9; 29 files of the four libraries give it as a product of MF6/MT5 (FENDL-3.2d C-13, N-15,
    O-17, Ne-20, Ne-21, Ne-22: MT207 at most +0.026 % above 49 MeV). A message is given when the input tape already has
    MT203-207 (replaced). The balance of MF6/MT5 is printed with an exponent when large (asterisks before).
  - heatr with tolgr: the sections of File 23 are written on the common grid too (Files 3, 10, 13 and 23: every file
    that RECONR writes on its union grid); the tape is written directly when no node is added; message when the input
    tape has MT203-207 (GASPR runs after HEATR). No change with the option off.
  - heatr mt5tab (IAEA model): the recoil table of the MT5 residuals without distribution has a row at every node of
    the PENDF grid (internal, at most 20000 rows), every yield with its law at the node; the moments of the light
    particles between table energies by unit base; the extra residual of the reactions without residual has the mean
    charge and mass missing (the integers only decide whether it is a nucleus); the balance checks are made at the
    energies of the evaluation; a yield above A + 1 where the cross section of the reaction is zero takes the yield
    of the nearest energy with cross section, with a message (FENDL-3.2d Cr-52 MF6/MT5). FENDL-3.2d: MT301 below 0.1 %
    in 92 of 95 files, MT444 up to -4.2 % (U-238 at 106 MeV), nothing below 20 MeV.
  - heatr, new input parameter tolgr (card 2, tenth value, default 0 = output as before): common grid of the output
    tape. With tolgr > 0 heatr computes also at the energies of the evaluation that are not nodes of the input tape, at
    both sides of the discontinuities of its tables, at the onsets of the damage and at points that divide the
    intervals wider than 1 %; it keeps the nodes needed for MT301, MT443 and MT444 (and for the photon production and the
    production and heating of p, d, t, He-3 and alpha that acer tabulates on the same grid) to be linearly
    interpolable within tolgr, also as heating per collision; every section of heatr is computed at every node kept,
    and all the sections of Files 3, 10 and 13 of the temperature are written on the common grid (new routine regr3 in
    endf). The tape remains an output of reconr and broadr on a denser grid. With 0.005, 18 FENDL-3.2d files get 1.0 %
    more nodes (Ni-58 3.3 %, Be-9 14 %) and no midpoint of MT301, MT443, MT444, the gas productions and the ACE heating
    is off by more than the tolerance; heatr takes 1.3 times longer (median of 12 files).
  - heatr gheat: the multiplicities of MF12 / MF13 MT3 multiply MT3 of the tape (it was MT1 - MT2, two values of seven
    digits: node-to-node noise of the capture kerma in the resonance range of FENDL-3.2d Mo-92 to Mo-100, Br-79, Br-81;
    Mo-98 MT301 at 0.0253 eV 19.02 -> 21.39 eV b).
  - heatr hgtfle, File 4 with LTT=3: the tables are used from the switch energy (the Legendre coefficients were
    extrapolated up to 1 % above it: FENDL-3.2d C-12 elastic heating +30 % at 20-20.2 MeV); the node equal to the switch
    energy takes the Legendre coefficients when the tape shows that it is the lower side of a step (O-16 at 30 MeV);
    the switch is crossed, and the tables of MF12 / MF13 are read to their end, also when the grid has no energy there.
  - heatr df: the two real powers of the damage function written with a logarithm, an exponential and two square
    roots (same values, heatr 30 % faster); recoil and damage integrals of the File 6 spectra given in the centre of
    mass: the part that depends only on E' is computed once, and an isotropic spectrum is integrated in the laboratory
    energy of the product (six FENDL-3.2d files: heatr 250 -> 159 s; tapes identical but the last digit at 5 nodes).
  - heatr, groupr and acer, products of File 6 whose tables do not cover the energy range of MF3 of an exclusive
    reaction (not MT5, not fission): the yield was taken as zero outside the table. Now the first (last) yield is used
    where the cross section is not zero, the spectra rise from a threshold table at the start of the reaction and keep
    the last table above it, with a message. FENDL-3.2d Li-6: the alpha production and heating of the ACE file were
    zero below 0.0253 eV (yield table of MF6/MT105 from 0.0253 eV); Be-9: (n,2n) alphas missing between the threshold
    and 2.01 MeV; JEFF-4.0 Hf-174, Hf-176 MT91, Th-227 to Th-233 capture photons above 20 MeV. heatr: capture above the
    last table of its File 6 photons had no recoil (heating and damage of capture zero there).
  - acer acelcp and acecpe: the heating of a charged particle was zero at the first energy of the grid where the
    particle is produced there (exothermic reactions at 1e-5 eV); the first value of the table is now used below its
    first energy.
  - heatr capdam: damage and mean recoil energy of the reactions without File 6 that emit one particle computed at
    every incident energy (panels of 10 % before). FENDL-3.2d (kkerma=3): MT301 at most +0.08 %, MT444 +0.06 %, MT404
    +2.7 % (N-14).
  - heatr mint, hout: at a repeated incident energy of a distribution table the moments of the light particles take the
    second table, as the yields (FENDL-3.2d Au-197, node at 30 MeV: MT301 +13.9 %, MT444 +89 % at that node before);
    kkerma 2 and 3: the rules are applied to the values as computed and the record is rounded to seven digits
    afterwards (where capture has no photon data the seventh digit of a balance of 1e8 eV b stayed in a value of 5000:
    FENDL-3.2d Cd-110 MT301 off MT302 + MT402 at 9251 of 21955 nodes below the first inelastic threshold, up to +12.5 %;
    20 of the 26 FENDL-3.2d files whose capture has no photon data).
  - heatr nheat, File 6 sections of reactions that emit a light charged particle which the section does not give
    ((n,na), (n,np), (n,nd), (n,nt) with only the neutron; 20 FENDL-3.2d and 97 JENDL-5 files): the upper kinematic
    limit is the energy balance before the photons (it was the generated recoil alone), and the damage is that of the
    same reaction given in Files 4 and 5. For these reactions, in Files 4-5 or File 6, the kick of the charged
    particles is integrated over the neutron distribution of the file (one evaluation with the mean of an evaporation
    spectrum before; File 4 was ignored): damage per reaction against a Monte Carlo with the neutrons of the file, 150
    cases, within 0.12 % (up to 8.6 % before). FENDL-3.2d (kkerma=3): MT301 Mo-94 +12.9 %, Br-79 +4.1 % in the integral
    1-20 MeV; MT444 Mo-92 +8.3 % at 14 MeV; JENDL-5 F-19 MT444 -6.3 % at 14 MeV.
  - heatr gheat, photons lumped in MF12 / MF13 MT3 (completes the item above): the photon energy that no rule
    attributes is given to the partial kermas in two steps, first the energy that each reaction must emit to stay
    inside its upper kinematic limit (levels, MT91, (n,2n), (n,3n), File 6 sections with all their products), then,
    for fission with MF1/MT458, its prompt photon energy EGP, and the rest on the free part of the others. 17
    evaluations with the photons known reaction by reaction, lumped and distributed again: energy in a wrong class of
    reactions 4.5 % -> 1.6 %. MT301 unchanged; FENDL-3.2d MT304 Mo-92 -86 %, Br-79 -52 %, Co-59 -50 % in the integral
    1-20 MeV. At most 10 partial kermas can be requested (explicit error; more corrupted the memory).
  - heatr, kkerma 2 and 3: the partial kermas that the rules use (MT302, 304, 318, 402) are computed also when they are
    not requested, and written only if requested; MT301 depended on the list of partials (FENDL-3.2d without MT402:
    Br-79 up to -100 %, Mo-95 -99.6 %; without MT444: Mo-95 -37 % at 968 eV). Photons lumped in MT3 and no photon data
    of capture: below the first inelastic threshold the photon energy that capture cannot have emitted is not charged
    to the other reactions (FENDL-3.2d Mo-95, whose MF12/MT3 gives the multiplicity of the capture cascade, 9.15 MeV,
    also to (n,alpha) with Q = 6.39 MeV: MT301 x 1.084 at 0.0253 eV, x 1.47 between 0.1 and 10 keV). kkerma=3 with
    photons lumped in MT3: the nonelastic reactions are capped also where the reactions with charged particles are
    30 % or more of them, below the lowest threshold of the reactions that emit a particle after a neutron, where
    every level that can be excited is bound (FENDL-3.2d N-14, MF13/MT3 from 2.6581 MeV with the inelastic threshold at
    2.4795 MeV: MT301 up to -18 % at 61 energies between 2.48 and 6.23 MeV).
  - heatr conbar, groupr getsed, acer (acefc): the probabilities of the subsections of a File 5 section that do not
    add up to 1 are divided by their sum, with a message (ENDF/B-VIII.1 O-18 has one subsection with p = 0.5 in MT16,
    17, 22, 28, 33, 91: half the neutron energy and damage in heatr, half the neutrons in the groupr matrices, law
    probability 0.5 in the ACE file; JEFF-4.0 Np-237 delayed fractions 1.0001). O-18: MT301 -4.4 to -7.3 % at 8-20 MeV
    (kkerma=0), MT444 +12 % at 8 MeV and +61 % at 14 MeV.
  - Tests 56, 57, 58, 64 and 78: reference tapes updated (photonuclear heating and mean energies).
  - Tests 08, 13, 14, 19, 24, 28, 35-42, 55, 63, 71, 75, 82 and 87: reference tapes updated (ACER spectrum tables at
    the thresholds and 3D plots).
  - Tests 30, 36 and 47: reference tapes updated (30: H-1 capture photon; 36: Sn-119 File 5 tables linearized, the
    DLW block grows from 3768 to 13110 words; 47: Pu-239 MF6 MT16, 17, 91 matrices).
  - Tests 01, 07, 08, 13, 19, 21, 24, 26, 72 and 79: reference tapes updated (levels at every energy; tests 21 and
    26 also MT5 without residuals; test 24 also the capture photons; up to 3.5e-2, test 79 damage at its onset;
    test 19, Pu-241, also the photons lumped in MT3: MT318 -4 to -5 %, MT402 -55 to -100 % above 0.1 MeV).
  - Tests 02, 11, 15, 17 and 47: reference tapes updated (GROUPR: centre-of-mass conversion, cumulative integrals
    of the File 5 spectra and the integrals with the law 4, ends of the matrix rows).
  - Tests 21, 24, 26, 35-41, 55, 63, 71, 72, 75, 79, 82, 87 and 90: reference tapes updated (HEATR and ACER, threshold
    placeholders above the threshold; 21, 24, 26, 72 and 90 also HEATR File 6 photons in the centre of mass).
  - Tests 12, 13 and 45: reference tapes updated (GASPR: number of records of MT203-207 in the dictionary).
  - Tests 01, 08, 13, 19, 21, 26, 79 and 90: reference tapes updated (HEATR: 01 and 79 damage of the reactions without
    File 6, up to 5.8e-4; 08 and 13 last digit; 19, Pu-241, photons lumped in MT3: MT402 -99 % above 0.25 MeV, MT318 +0.3
    to +0.5 %; 21, 26 and 90 File 4 with LTT=3 and the recoil table of MT5, up to 3.7e-3).
  - Tests 37, 41, 54, 82 and 87: reference tapes updated (ACER: first value of the heating of a charged particle; 54,
    p + H-3, products of MF6/MT50 given up to the end of MF3).
  - reconr unfac (unresolved range): there was no case for l = 3; the penetrability and the phase shift kept the values
    of the previous sequence. Fe-58 (FENDL-3.2d, ENDF/B-VIII.1, JEFF-4.0): MT152 elastic 14 222 b at 350 keV (4.5 b).
    l = 3 and l = 4 added (ENDF-102, Appendix D), error above 4, as in purr and unresr.
  - reconr rdf2u2, csunr2 (energy-dependent unresolved parameters): a table shorter than its energy range was read
    beyond its end (JENDL-5 Pr-141: table to 100 keV, range to 160 keV). Above the table the cross sections are now
    computed with the end interval of the table and its interpolation law, as purr does, with a message; the last
    table energy and the standard points up to the limit are nodes.
  - reconr csmlbw: the competitive cross section (LRX = 1) lacked the factor 2 pi / k^2 (latent: no evaluation gives a
    competitive width with MLBW).
  - reconr lunion (histogram law): the last point of a section did not get the node just below it with the previous
    value, so the last panel was a ramp. ENDF/B-VIII.1 Cd-110 MT28: +21.5 % at 19.5 MeV, +9.6 % in the section;
    Mo-92, 94, 96, 97, 98 MF13/MT3: ramp to zero over the last grid interval.
  - reconr lunion: a step right after the second point of a section was not tested when the first interpolation range
    ends at that point (no node above the step; Co-58 of tests 37 and 82: elastic -0.29 % just above 24.9 keV).
  - reconr emerge: the lower limit of the elastic cross section (1e-8 b, with a message) acted only in files with
    resonance parameters. FENDL-3.2d Cl-35 (negative MF3/MT2 below 1.4e-5 eV in the evaluation): -485 b on the tape
    and a total that was not the sum of its parts; now 1e-8 b at those nodes.
  - reconr lunion: panels narrower than 0.1 % were never divided, whatever the interpolation law. With a non-linear
    law they are now tested as the wide ones, down to a width of 1e-5 and where the departure from the straight line
    is above 1e-10 b. JENDL-5 Co-59 MT2 (log-log law on a fine grid): 15 % at the midpoints; FENDL-3.2d Si-29 MT102
    2.5 % at 1.39 MeV, Ba-130 and Ce-140 MT32 -0.11 and -0.12 %. Grid points added: FENDL-3.2d 464 in 11 of 192
    files, ENDF/B-VIII.1 3687 in 56 of 558, JEFF-4.0 1941 in 7 of 593, JENDL-5 53 790 in 267 of 795.
  - Tests 08, 12, 13, 36, 37, 79 and 82: reference tapes updated (RECONR: 08, 12 and 13, Ni-61, one node below the last
    point of MF12/MT102; 36 and 79, Sn-119, non-linear laws in narrow panels, PENDF +3.0 % and +2.3 % lines; 37 and 82,
    Co-58, one node above the step at 24.9 keV).
  - reconr, new input: card 3 `mat ncards ngrid iyld`. With iyld = 1 the energies of the yield tables of File 6 and of
    the tabulated fission-neutron multiplicities (MF1 MT452, 455, 456), inside the range of the cross section of their
    reaction, are nodes of the union grid, with both sides of a repeated energy and the lower side of a histogram
    point. The yields are not linearized and no cross-section value changes; the values of the evaluator are then kept
    in the quantities that the later modules form on the grid. Incident neutrons and incident charged particles.
    Default 0 (as before); existing input cards are read as before. FENDL-3.2d neutrons: 2951 nodes more (0.045 %).
  - reconr lunion: the last node of the node list (user grid, limits of the resonance ranges, resonance energies) was
    never used as the limit of a panel: the upper side of the top of the last resonance range, or the largest user
    grid point, was a node only when it was an energy of the first section read. FENDL-3.2d: 65 of 192 neutron tapes
    get one node more (values within 3.2e-5).
  - reconr lunion: a section that starts above 1 eV with a non-zero value got its step only when its first energy was
    not yet a node; otherwise it rose as a ramp to the next node (FENDL-3.2d F-19 MT51, File 12 multiplicities). The
    step is now always written, with a message for a significant first value. A File 10 first value given where
    File 3 of the same reaction is zero is taken as zero, with a message.
  - reconr lunion: points given below the threshold of a section were moved to the threshold one after the other.
    They are now dropped and the section starts with zero at the threshold and, one unit above, the value of the file
    interpolated there, with a message (FENDL-3.2d Ar-36, Ar-38: total +5 % at the node above the first level
    threshold). MT5 is not touched.
  - reconr, heatr, gaspr: one function for the digits an energy has on a text tape (9 from 1 eV to 9.99 MeV, 8 from
    0.1 to 1 eV, 7 elsewhere). Two table energies closer than that precision no longer give repeated energies on the
    tape (ENDF/B-VIII.1 Li-7, F-19, Na-23, Pb-204; JEFF-4.0 B-10, F-19); a step becomes two nodes one printed unit
    apart. Incident neutrons only.
  - reconr csrmat: sin^2(phi) in place of phi^2 in the small-argument form of the Reich-Moore R-function (a step of
    0.13 % in the capture of ENDF/B-VIII.1 Pb-208 at 0.02 eV).
  - reconr csunr2: unresolved parameters between the energies of their table with the interpolation law of the table,
    as purr and unresr (they were taken lin-lin). FENDL-3.2d Ba-137 capture 1.0 % at 85 keV; MT152 of 47 files.
  - reconr: message when a redundant section rebuilt from its parts differs from the evaluated one by more than 1 % of
    the total or 10 % of the section. The tape is the sum of the parts, as before.
  - reconr and acer, incident charged particles: the grid is refined until the step is at most 1.02 at all energies
    (1.2 below 0.99 MeV in reconr, 1.2 with energies rounded to two digits in acer before). FENDL-3.2d protons and
    deuterons, median of the largest deviation between nodes (with iyld = 1): total and elastic 2.85 % -> 0.03 %,
    heating 6.6 / 6.2 % -> 0.12 / 0.09 %, production of a particle or of photons 6.5 / 9.4 % -> 0.12 / 0.13 %. acer
    keeps the grid of the tape of reconr.
  - heatr (tolgr > 0): two candidate energies closer than 2e-9 were merged, which is one unit of the ninth digit where
    the energy starts with 5 to 9: one side of a step was lost there (File 4 junctions of FENDL-3.2d Cr-50, Cr-53,
    Cr-54). Now 5e-10; heatr keeps every point of its input tape.
  - Tests 08, 12, 13, 16, 21, 26, 31, 32, 36-42, 55, 69, 70, 79, 82, 85, 87, 89 and 90 (RECONR) and 14, 50-54, 62 and 71
    (ACER, incident charged particles): reference tapes updated. RECONR: 31, Pu-240, step at the first point of
    MF12/MT4; 36, 38, 79 and Am-242 of 82, unresolved parameters with the law of the table; 39, MT5 keeps its first
    energy; 21, 32, 39-42, 69, 85, 87, 89, 90, one node more at the top of the last resonance range; 16, 26, 55, 70,
    last digits. ACER: ACE files 4 to 30 % longer (alpha + He-4: 37 -> 229 energies).
  - broadr: the nodes of the input grid that come from the two sides of a discontinuity of the evaluation, the first
    energy of a section, the limits of the resonance ranges, the energies of the tables of Files 10, 12 and 13 and the
    energies of the yield tables (reconr with iyld = 1) were thinned like any other point inside the range that is
    broadened. FENDL-3.2d with the default limit: 25 of 192 files lost the lower side of the step at the top of the
    resolved range (Cr-50 total +3.0 % at 782 994.4 eV), 18 sections started above their first energy. They are now
    always points of the output, with the broadened values; nothing is added to the grid, and Files 10, 12 and 13 are
    copied as before. 121 of the 192 tapes are identical; in the other 71 the values at the common nodes are identical.
  - broadr, forced upper limit (thnmax < 0) above the resolved range: the reactions with a threshold between the top of
    the resolved range and the limit were not broadened and were left out of the total and of the other redundant
    sections below the limit (FENDL-3.2d Fe-56 with -2 MeV: total 1.177 b at 1 MeV, sum of its parts 2.293 b). They
    are now broadened, with a message; the redundant sections are sums of the parts up to the first point that is
    copied. A forced limit above the resolved range is not recommended (unresolved averages or smooth data there).
    The sign of a forced limit above the highest energy of the file is kept.
  - broadr: the thermal capture g-factor is printed (the capture cross section at kT was reset at every energy); a
    material with no reaction to broaden near 293.6 K no longer stops with an end-of-file error.
  - broadr: message when a temperature is broadened from data already broadened (istrap = 1 after the first
    temperature, restart, temp1 > 0): such a tape is at its temperature only below the upper limit, and the last
    Doppler widths below it differ from a run from the unbroadened tape (istrap = 0, the default, is recommended).
  - Tests 02, 07, 08, 10, 11, 13, 17, 19, 20, 37, 42 and 82: reference tapes updated (30 tapes): nodes kept by BROADR and
    what the later modules compute from them; the broadened values at the common nodes do not change at the first
    temperature.
  - broadr runs on the tape of reconr (or of broadr itself). A tape already processed by unresr (MF2/MT152 with several
    sigma-zero) made the code stop with a memory error (its table was read into the storage of the table of reconr),
    and a tape of purr was processed with its probability tables copied with the old temperature: both now stop with
    an error message. A material and temperature that are not on the tape, and a final temperature below the starting
    one (the data were only thinned and labelled), stop with an error message too.
  - broadr, resolved-unresolved overlap (materials with several isotopes; none in the present libraries): the
    unresolved total was added back to every rebuilt redundant section (MT3 and MT19 wrong in the overlap) and the
    unresolved table of a material stayed active for the next one. Each section now gets its own part; message.
  - broadr: LRP = 2 is treated as LRP = 0 (the limit was 6.5 MeV and the threshold reactions below it were missing from
    the total); inelastic scattering given as MT4 without levels is a reaction like the others (it was skipped).
    Thinning only (temp2 = temp1) with the limit above the next-to-last energy no longer stops with a memory error.
    With a material in several pages, the first point above the upper limit is no longer lost when a page ends on it.
  - broadr, convergence test: a reaction below 1e-6 of the sum of the broadened reactions was not tested, so small
    reactions were off between the output nodes (FENDL-3.2d at 293.6 K: Zn-67 (n,alpha) 27 % at 1.58 keV, V-50 (n,p)
    20 % at 166 eV, Sm-144 capture 14 % at 7.3 keV, U-238 fission 5.9 % at 18 keV, on values of 1e-6 to 1e-5 b). The cut
    is now 1e-10. 138 of the 192 neutron tapes of FENDL-3.2d are identical; 54 get nodes (0.18 % of all the points),
    with identical values at the common nodes; same time.
  - broadr, bisection stack: an interval is accepted without a convergence test when the stack of the adaptive grid
    is full; with 12 levels the start of a wide panel that begins right after a step of the evaluation or a narrow
    resonance was not refined (FENDL-3.2d at 293.6 K: total of Cl-37 2.2 % low in the first 49 eV above its step at
    1.2 MeV, elastic of Ca-46 0.9 % low just above its step at 1 keV). The stack has now 14 levels: 8 of the 192 neutron
    tapes of FENDL-3.2d get nodes (305 in all), with identical values at the common nodes. Test 20: tape23 updated.
  - reconr and purr, unresolved range with LSSF = 0 (File 3 is a background added to the File 2 average): a partial
    (elastic, fission, capture) whose sum is not positive is raised to 1e-8 b in both modules, with a message, and the
    total by the same amount. Before, reconr wrote the negative value in MF3 and halved without end every panel with a
    negative midpoint (12.8 million points in a test file), and purr normalized its tables to the negative value (every
    bin of that reaction negative). In purr the total background raised to the sum of the partial ones is now also used
    in the dilute total. Latent: no file of FENDL-3.2d, ENDF/B-VIII.1, JEFF-4.0 or JENDL-5 has such a partial; no
    reference tape changes. LSSF = 1 is not touched.
  - reconr (MF2/MT152), purr and unresr, total of the unresolved range: it was MF3/MT1 of the evaluation, and the competitive
    reactions its difference with elastic, fission and capture. An evaluated MT1 is not always the sum of its reactions;
    the difference was then taken as a reaction that does not exist (infinitely-dilute total of the purr tables off by up
    to 87 % in JEFF-4.0 Cs-134 and 7.5 % in ENDF/B-VIII.1 Na-22). Every other reaction of File 3 is now added with its own
    interpolation law. MF3 of the pendf tape does not change. Where MT1 is the sum of its reactions only its rounding
    changes. FENDL-3.2d: 18 of the 67 files with LSSF = 1 change by more than 0.01 % (shielded total up to 1.4 %, Gd-157).
    purr and unresr print a message when the evaluated MT1 is not the sum of its reactions, and (LSSF = 0) when the total
    differs from MF3/MT1 of the pendf tape.
  - reconr, purr and unresr, energy-dependent unresolved parameters: a competitive width that opens from zero is now zero up to
    the threshold of the first inelastic level and linear from there to the first value of the table. Before, reconr
    interpolated from the previous energy of the table and purr and unresr had no competition in that interval. With LSSF = 0
    the capture in MF3 changes (ENDF/B-VIII.1 Eu-156 up to 13 % below the threshold); no MF3 section of FENDL-3.2d changes.
  - purr and unresr: the temperatures of card 3 are searched on the pendf tape, as groupr does (the materials were taken one
    after the other and labelled with the requested temperatures); the run stops when one is not there. The number of
    cards of MF2/MT152 and MT153 in the directory is right.
  - purr: several materials in one run (it stopped at the second one); nunx > 0 gives nunx energies over the whole range (the
    tables ended below its top).
  - purr, probability tables: the total of a band is now the sum of its elastic, fission and capture plus the competitive
    reactions, the same in all the bands; so are the shielded values of MF2/MT152. Every column, the total too, was scaled
    with its own factor to its exact average, and the sum was lost (0.5 % of the bands off by more than 1 %, up to 15 % in
    ENDF/B-VIII.1 Na-22). The elastic is scaled only above the potential scattering. The averages stay exact.
  - purr: the resonance widths are drawn from the continuous chi-squared distribution (20 fixed values were used; the sampled
    elastic was 1 to 2 % low at the bottom of the unresolved range). The probability tables of every material change; the
    infinitely-dilute values do not.
  - purr: the mean contribution of the resonances outside their sampling window is added to every sample (the window left out
    0.5 % of the area; the shielded capture was low, up to 10 % in Nb-94 at 10 b and the lowest energies, 0.7 % in Mo-95).
  - purr: a sample at the edge of the asymptotic zone is no longer skipped; the type of heating is that of each temperature.
  - purr, new input iband (card 2, ninth value, default 0 = unchanged): 1 places the limits of the probability bands at equal
    steps of the half sum of the probability and of ln(total). With 20 bands the error of the shielded capture of the tables
    at 10 b falls from 0.57 to 0.14 % (163 files), that of the fission from 0.33 to 0.07 %. Not tested in transport calculations yet:
    the default is kept for library production.
  - purr: several unresolved ranges in one material: radius options of each range, consecutive ranges, error for a gap or for
    different LSSF; storage checked before it is used (20000 words, 300 energies); nbin and nladr are required.
  - purr and unresr: the table of an energy-dependent radius of a resolved range is skipped.
  - Tests 02, 10, 19, 21, 31, 35 to 42, 47, 63, 79, 83, 87 and 90: reference tapes updated.
  - Tests 08, 13, 15, 16, 17, 20, 31, 37, 42, 82 and 89: reference tapes updated (25 tapes): nodes added by the new
    cut of the convergence test of BROADR.
  - acer, File 6 LAW=6 written as law 66: always in the centre of mass, whatever LCT (products and tabulated yields followed LCT:
    in the H-2 files, with LCT = 1, the mean laboratory energy of the products was 35 to 43 % low), and with the mass ratio Ap of
    the emitted particle (it was right for neutrons only: He-3(p,2p) deuterons up to 28 % and Li-6(n,np) alphas up to 57 %
    high). Two-step reactions are still written as law 67 in the laboratory.
  - acer, incident-type particle given in several subsections of File 6 (p + Li-7 MT5): the yield uses the energies of all of them,
    and the angular table the distributions of each one in its range of energies (that of the first one was used for all).
  - acer: total photon production with MT3 of the pendf tape for photons lumped in MT3 (Mo-92 0.54 %); discrete photon lines
    given in any order or very close to each other keep their intensity (JENDL-5 O-17 and C-13, JEFF-4.0 Hf-177, Hf-178, Co-59);
    spectra above the available energy cut by interpolation in the check run.
  - acer, photo-atomic files: fractions of the L1, L2 and L3 subshells in the fluorescence (yields were 8 to 13 % high).
  - acer, probability tables: always written as self-shielding factors (IFF = 1), for LSSF = 0 as for LSSF = 1. The averages between
    the energies of the tables are now the cross sections of the file (capture up to 1.2 % off in Cd-106 before).
  - groupr: interpolation law of File 5 and File 15 tables after a change of region (capture photons of Cu-63 and Cu-65);
    the inverse velocity (MT259) is relativistic (4.5 % at 55 MeV).
  - heatr, photon spectra of File 15: histogram law respected and unit base between the tables, as groupr and the transport codes.
    The heating changes only between the energies of the tables (FENDL-3.2d Cd-106 -22 % at 3.6 MeV, Co-59 -10 % at 7 MeV; below 1 %
    in the integral from 1 to 20 MeV).
  - Tests 02, 07, 08, 10, 13, 19, 30, 35 to 38, 48, 51, 59 and 63: reference tapes updated.
  - groupr, spectra of File 6 given in the centre of mass: tables are added near the thresholds, where the interpolation between the
    converted tables is not accurate in the laboratory. The mean energy of the neutrons in the first interval was up to 20 % low
    in Sm-147 and Ti-46 inelastic scattering, 45 % high in C-13 and 59 % low in H-2 (n,2n); now within 2 %.
  - groupr: the group that contains the last energy of an evaluation is no longer zero, and every material of a tape uses its own last
    energy; no point of a flux tape (iwt=0) is skipped; recoil matrices above P0 from File 4 use the cosine of the recoil;
    messages or error stops for input options that did not work.
  - acer, incident charged particles: every energy of the pendf tape is kept, with a message when the elastic data end below the other
    reactions (the ACE file ends there).
  - acer: polynomials and other interpolation laws of the neutrons per fission; two neutrons for MT30; two equal light products of a
    reaction of File 4 (Be-7 (n,a)); the check run checks the tabulated angular distributions; dosimetry and thermal files take the
    material asked for.
  - Tests 47, 50 and 54: reference tapes updated.
  - matxsr: matrices that need several passes (more than about 230 groups with P6) kept data of the pass before in the elements without
    data (H-1 with 361 groups: row 4.5 times the cross section); the delayed fission spectrum of the second and later temperatures is
    stored as a difference, as the format says; the first record of a binary file is `matxs`; error stops for numbers of
    groups, particles, data types, materials and sigma zeros (up to 100) that are not right. Text GENDF tapes are processed about 5 times
    faster. Production MATXS files (211 groups, one temperature) do not change.
  - gaminr, incoherent scattering of H to F at high energy: the element of the own group was up to 1.1 % low, and the heating of H 0.16 % high
    at 1-1.33 MeV.
  - groupr: the elastic matrices of heavy nuclides above 25 MeV, where the Legendre expansion becomes negative, are normalized to the cross
    section (up to 0.12 % off since the correction of the negative values in this version).
  - Tests 03 and 30: reference tapes updated.
  - acer: a photon section given as a cross section (File 13) was written with one point when the energy grid has a node less than 1e-8 below its
    first energy (option tolgr of heatr): the total photon production was right, but the photons of the reaction could not be sampled. Now the
    closest node is taken, and there is a message when points of the section are not on the grid.
  - heatr with tolgr: the lower side of a step of a table of the evaluation is added to the grid only where the cross section of the reaction is
    not zero. A yield that starts at 1 at a threshold gave a node just below it, without effect on any result.
  - broadr: a reaction below 1e-7 b in the whole interval is not tested for convergence. The elastic cross section of Fe-57, at its lower limit of
    1e-8 b, was refined to the last digit of the energies.
  - acer, incident charged particles: the heating of the elastic scattering below the first energy of its angular table is proportional to the
    energy (p + He-3 below 100 keV: it was zero, and constant since the correction of the first energy in this version).
  - broadr, groupr: two protections without effect on the results, found with a diagnostic build (array bounds, uninitialized reals).
  - Tests 15, 16, 17, 20, 31, 37 and 82: reference tapes updated (BROADR, nodes that are not needed).
  - errorr, resolved range: every resonance of File 32 is identified in File 2 (energy within 1e-5, J, l, closest widths) and all the sensitivities are those of the
    parameters of File 2, with the interference between the levels of the same l, J and channel spin, on energy grids that resolve every resonance. Resonances
    with the same energy and J in two l-values took the parameters of the wrong one (Pb-208 of ENDF/B-VIII.1: thermal elastic 2.25 % instead of 0.175 %),
    and a different NAPS in the two files was mixed. Files with more than 1400 resonances and groups that end inside the range are processed.
  - errorr, unresolved range at infinite dilution: File 32 is added only where File 33 gives no variance of the reaction (ENDF-102, Section 32.3, item 4), with the average
    parameters of File 2. NJOY2016.80 always adds it. The manual does not say it literally and the evaluators have made their own interpretation: see the
    ERRORR chapter of the manual.
  - errorr: the nonelastic cross section (MT3) receives the contribution of File 32 (fission and capture).
  - errorr: the covariances of all the reactions above the energy range of the derivation formulas were lost (fission of U and Pu of JENDL-5 above 20 MeV).
  - errorr, first inelastic level (mt34=51): laboratory moments calculated at every energy; the mean cosine just above the threshold was up to 50 times too high.
  - errorr: several runs in one job, a PENDF and a GENDF tape for materials without MT1 in File 33 or with more than 300 groups, a GENDF tape with iread=1,
    weight cards (iwt=1 and 4) with mfcov=34, repeated energies, MT203-206 and binary output tapes with ireg=1 or 2 stopped or lost data. ign=19 does not change the
    weight function. Groups above the evaluation have zero covariances. Law LB=4.
  - endf: correlation records (INTG) with six digits.
  - Tests 15, 16 and 17: reference tapes updated.
  - reconr, heatr, gaspr, acer: the sections of the evaluation are read on the tape; the directory of MF1/MT451 is only compared with them, with a message. With an incomplete
    directory reconr stopped without a message, acer wrote files without photons or particles and gaspr lost gas production. Nothing changes when the directory is right.
    d + He-3 of ENDF/B-VIII.0 (test 62) has no directory: its ACE file now has the production of protons, helions and alphas.
  - moder: MF1/MT451 is copied to its end and the number of directory cards (NXC) is corrected, with a message; the next section could be lost.
  - viewr: a curve with more than 50000 points is truncated with a message (it was drawn wrong); zero or negative values on logarithmic axes, automatic limits included (the run did
    not end, or NaN in the PostScript); automatic limits of a constant curve.
  - acer: error when the same unit is given for the ENDF and the PENDF tape (incident neutrons and charged particles).
  - reconr, unresr, purr, errorr: penetrability, shift and phase factors for l = 0 to 5 with the same routines; samm: recursion above l = 4. No present evaluation needs them.
  - errorr: a resonance of File 32 that is not in File 2 takes the nearest one with the same J, at less than half the distance to its neighbours; the others are left out, with messages.
  - errorr, File 33: every pair of reactions is used once, in any order; formulas whose components are derived in the same range are expanded; reactions without a cross
    section give zero, with a message; the components of a formula without covariances are listed.
  - errorr: iwt=9 and 10 up to 20 MeV; more than 2501 groups with File 32; GENDF sections in any order; thresholds and mean cosines from a GENDF tape finer than the groups;
    ireg=1 and 2 act when the lowest eigenvalue is below -1e-5; messages for resonance ranges of File 2 that File 32 does not cover.
  - Larger arrays in heatr, acer, unresr, purr, groupr and samm; all of them are checked and stop with a message.
  - Tests 05 (C-12 of ENDF/B-V: MT91 of File 33 derived from MT51, itself derived, at 7.887-8.296 MeV) and 62: reference tapes updated.


## NJOY2016.80+ (IAEA-NDS, 27 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 27Dec26. GROUPR:
cross section at the panel ends (NJOY2016 issue).

  - panel took the cross section 2e-6*E above the start and 5e-6*E below the end of a panel that starts or
    ends at a group bound or a cut (limits on the right side of a discontinuity), and put these values at the
    panel ends: a bias of the slope times 2e-6*E and 5e-6*E at every group bound. FENDL-3.2d (VITAMIN-J 211)
    threshold groups: V-51 MT63 (threshold 50 eV below a group bound) -33 %, Li-7 MT25 -11 %, Pb-208 MT60
    and Zn-64 MT88 -1.9 %, U-238 MT65 -0.6 %; elsewhere up to 0.1 %.
  - The cross section (and the flux where it is taken linear) is now linear through the two energies where
    it was evaluated, exact for the linearized cross section inside a panel; in narrow panels the evaluation
    points stay at most a quarter of the panel width from its ends. Panels of at most 2e-6*E keep the former
    points: RECONR gives a discontinuity as two points one unit of the 7th digit apart, taken as a step.
  - Against exact integrals of the PENDF cross sections with the weight function (V-51, Li-7, Fe-56, Zn-64,
    Gd-156, Pb-208, U-238): within 0.03 % in every group (except the 10 eV RECONR step at 20 MeV, taken as a
    step). Threshold-group transfer matrices within 0.03 % of the row sum of references with 300 panels per
    group (V-51 MT63 18 % before, Zn-64 MT88 photons 0.8 %).
  - Tests 2, 4, 7, 11, 15, 17, 18, 20, 29, 30, 46, 47, 60, 65 and 73: reference tapes updated (mostly the
    last digit; up to 9e-4 relative in threshold groups). Manual: Chapter 7 updated.

## NJOY2016.80+ (IAEA-NDS, 26 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 26Dec26. GROUPR:
6-point Lobatto rule for the File 6 photon matrices; narrowest panel of the transfer matrices (NJOY2016 issue).

  - getmf6: between the panel cuts the unit-base feed is a rational function of the incident energy, and the
    wide photon groups give few cuts and long panels. The photon matrices of File 6 now use a 6-point Lobatto
    rule instead of 3 points: FENDL-3.2d Fe-56 MT5 photons (6.0-6.3 MeV, spectrum growing from zero width)
    2.05 % -> 0.31 % of the row sum, MT111 0.30 % -> 0.04 % (references with 300-1000 sub-intervals). The
    neutron matrices (fine final groups, short panels; within 0.15 %) keep 3 points. GROUPR run time +0 to
    +50 % (Ti-48, Gd-156), +9 % over the ten test materials.
  - No panel of the threshold group and no File 6 cut narrower than 1e-5 of the energy: panel evaluates the
    cross section and the flux 2e-6 and 5e-6 of the energy inside its ends, outside such panels (threshold
    group of FENDL-3.2d V-51 MT63, threshold 50 eV below a VITAMIN-J bound; MT5 starting at 20 MeV).
  - No test changes. Manual: Chapter 7 updated.

## NJOY2016.80+ (IAEA-NDS, 25 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 25Dec26. GROUPR:
discrete lines of File 6 matched by energy between incident energies (NJOY2016 issue).

  - getmf6 paired the discrete lines (ND>0) of two incident energies of a LAW=1 spectrum by their position
    in the list: where the lines differ (common at thresholds, where the first incident energy has no line),
    the energy of a line was interpolated towards that of another line and the lines beyond the shorter list
    were lost. Now (new subroutine pair6) the lines are matched by energy within 4e-6 (as the union list of
    ACER; primary photons, E'<0, in their order); each line keeps its energy, its intensity is interpolated,
    and a line given at one incident energy only has zero intensity at the other (message once per section).
    ACER already used such a union list; HEATR integrates each incident energy separately.
  - FENDL-3.2d: 194 photon sections of 31 materials (B-11, Ti-46 to 50, V-50/51, Zn-64 to 70, Sn-112 to 124,
    Cs-133, Gd-152 to 160); photon matrices changed by up to 94 % of the row sum (Ti-48 MT16; V-51 MT28 97 %,
    Zn-64 MT44 92 %, Gd-156 MT17 62 %), now within 0.02 % of references with 300-1000 sub-intervals.
  - No test changes (no test has changing lines). Manual: Chapter 7 updated.

## NJOY2016.80+ (IAEA-NDS, 24 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 24Dec26. GROUPR:
incident-energy integration of the transfer matrices (NJOY2016 issue).

  - Each incident group is integrated in panels ending at the next cross-section, flux or File 6 point, with a
    Lobatto rule of a few points. Where the secondary spectrum moves across the final groups inside a panel,
    the feed into each final group changes slope at each crossing: in the threshold group of FENDL-3.2d Zn-64
    (n,2n) (VITAMIN-J 211, 12.21-12.52 MeV) single elements were wrong by -99 % to +220 % (up to 30 % of the
    row sum), the row sum being right.
  - getmf6: a panel ends where a tabulated secondary energy of a File 6 continuum (unit base or corresponding
    points; laws 1, 6, 7; CM data after cm2lab) or a discrete laboratory line, interpolated in the incident
    energy, crosses a final group bound; at most 50 such cuts per incident group, 100 for photons (new
    subroutine mf6cut).
  - Threshold group: all the transfer matrices (File 6, discrete levels of Files 4 and 6, photons) are
    integrated in 50 equal panels above the threshold (outgoing energies change like sqrt(E-Ethr)).
  - Largest element difference against references with 300-1000 sub-intervals per group: Zn-64 MT16 30 % ->
    0.1 %, Pb-208 MT16 29 % -> 0.6 %, MT17 12 % -> 0.2 %, Li-7 MT52 4 % -> 0.13 %, Zn-64 MT32 photons 19 % ->
    0.8 %, Be-9 MT5 photons 10 % -> 0.3 % (FENDL-3.2d, VITAMIN-J 211). GROUPR run time +0 to +55 %.
  - Tests 2, 7, 11 and 47: reference tapes updated (transfer matrices of the threshold groups; MF6 matrices of
    test 47 changed by less than 0.04 % of the row sum).
  - Manual: Chapter 7 updated.

## NJOY2016.80+ (IAEA-NDS, 23 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 23Dec26. UNRESR:
probability tables from the Laplace method; floor of the total as purr.

  - UNRESR input, card 2: matd ntemp nsigz iprint iurm smin nbnd itab. iurm: 0 etox (default), 1 Laplace;
    nbnd: 0 no tables (default), 2-6 bands in MF2/MT153 (iurm=1 only); itab: sigma0 points of the fit of the
    tables, 0 the sigma0 of card 4, 1 internal points (default). Errors for values out of range.
  - Probability tables in MT153, in the format of purr (competition flags IINEL and IABSO as purr; factors with
    LSSF=1). Rational Gauss quadrature (multipoint Pade approximation) of <1/(sigt+s0)>: exact at infinite
    dilution (sum p = 1, <sigt>, <sigx>) and at 2n-2 conditions (values, then derivatives) at sigma0 points: the
    one closest to sigma_t,inf/50, the one closest to sigma_t,inf, the others by the largest gap in ln sigma0.
    itab=1: points sigma_t,inf x {1/50, 1/15, 1/5, 1/2, 1, 2, 5, 10} and max(1e4, 20 sigma_t,inf), and 0.1 b
    as an extra point (fourth condition) where sigma_t,inf/50 > 0.13 b and the table has 5 bands or more
    from the quadrature (with 4 bands it takes the place of a point of the range), not written in MT152, with priority for the sigma0 of card 4 in [sigma_t,inf/50, 10 sigma_t,inf] (internal points
    within a factor 1.3 dropped): the tables do not depend on the grid of card 4 (ENDF/B-VIII.1 U-238 with
    sigma0 = 1e4, 3e3, 1e3 b only: largest error in the range 31.7 -> 0.01 % for the total; ENDF/B-VIII.1
    Nd-144, Dy-154, Sm-150 at 0.1 b with 5-6 bands: 3-13 % -> below 0.1 %). Points above
    10 sigma_t,inf only where 1-f >= 1 %, two variants per energy, the better kept. Tables built after all the
    energies. Partials by non-negative least squares where the exact solution is negative; at least two
    distinct bands when finite sigma0 are given. Bondarenko values of the tables checked against MT152 at the
    sigma0 of card 4 (message above 0.1 %). Heating of each band from the partial KERMA factors of the pendf, as
    purr (KERMA conserved within 1e-6). New message: energies with no sigma0 of card 4 in
    [sigma_t,inf/50, 10 sigma_t,inf] ("add sigma0"); a dense grid with at least 3-4 values in that range is
    recommended, no more than 10 sigma0 (at most 30 with tables).
  - Floor of the total (smin), as purr: the elastic of each total is kept >= 1e-6 b (the LANL rule of purr);
    the floor is raised to the total where the conditional mean of the elastic falls to 1e-6 b, and the part
    of the distribution below it is put at max(floor, <non-elastic> + 1e-6 b); partials of the floor not
    negative (FENDL-3.2d Na-22). With open competitive reactions the elastic of the lowest totals was
    negative. Floor band: where the part at the floor exceeds 0.1 % at an energy, a table with a band of its
    own for the floor (as the first bin of purr) is tried and kept if better; materials where it exceeds 1 % at
    some energy have nbnd+1 bands (at most 7).
  - MT152: shielded partials below zero (negative File 3 backgrounds with LSSF=0, e.g. Na-22) raised to
    1e-6 b, the total by the same amount (message).
  - Laplace method: t integrals by the trapezoidal rule in ln t (relative errors ~1e-3 of the rule in t,
    which cancel in the Bondarenko ratios, not in the moments of the tables); MT152 changes within 0.1 %. With
    the tables, the GOE determinant is refined where its cubic interpolation departs by more than 1e-4 (1e-2
    without tables): about 60 % more time.
  - Test 90: a run with iurm=1, nbnd=4, itab=1 (MT153, HEATR partial KERMA) added (referenceTape51);
    referenceTape50 updated.
  - Verification: the materials of Cullen and Trkov (INDC(NDS)-0711, ENDF/B-VII.1, total at the lowest energy
    of the unresolved range): 2 bands as their two-band method (Pu-240 2.26 %, ref. 2.06 %), 4 and 6 bands
    below 0.04 % against MT152. Libraries (FENDL-3.2d and ENDF/B-VIII.1 with 4 and 6 bands, JENDL-5 with 6):
    no negative values, probabilities and heating conserved; median of the largest table-MT152 difference of
    the capture 0.7-1.3 % with 4 bands, 0.07-0.25 % with 6. The time does not depend on the number of bands:
    nbnd=6 recommended. Manual: Tables 4.5 and 4.6.

## NJOY2016.80+ (IAEA-NDS, 20 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 20Dec26. UNRESR
ETOX, LSSF=1: File 3 backgrounds as PURR (NJOY2016 issue).

  - UNRESR iurm=0 (ETOX), LSSF=1: in NJOY2016 File 3 was not read and no background was used, so that the total
    left out the other reactions of the nuclide (total - elastic - fission - capture, e.g. inelastic above its
    threshold within the unresolved range), which ETOX includes with LSSF=0 (File 3 total as background). Now
    ETOX takes the File 3 backgrounds as PURR and the Laplace method: elastic, fission and capture none, the other
    reactions as background of the total where a competitive reaction is open, with the check of the File 3 total
    against its components of vers 19Dec26. ENDF/B-VIII.1 U-238 at 150 keV: infinitely-dilute total in MT152
    10.60 -> 11.42 b (PURR 11.42 b), factor of the total at 1 b 0.9790 -> 0.9827 (PURR 0.9799). Evaluations with
    LSSF=1 and a competitive reaction open in the unresolved range: FENDL-3.2d 40, ENDF/B-VIII.1 136; below the
    thresholds the results are unchanged. ETOX and the Laplace method now use the File 3 data in the same way.
  - Test 47 (Pu-239, ETOX, LSSF=1, inelastic threshold within the unresolved range) reference tape 55 updated
    (group values at sigma0 = 1 b, below 0.4 %); the other tests are unchanged.
  - Manual: Section 4.5 (differences between ETOX and the Laplace method) updated.

## NJOY2016.80+ (IAEA-NDS, 19 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 19Dec26. UNRESR
Laplace method, LSSF=1: File 3 total checked against its components, as in PURR.

  - UNRESR iurm=1, LSSF=1: the File 3 total is checked against its components (elastic, fission, capture) on the
    unresolved grid as in PURR (rdf3un). Where no competitive reaction is open (no File 3 reaction other than 1, 2,
    3, 18, 19, 102 with threshold below the top of the unresolved range, or below the first energy where the other
    reactions are positive), a total above its components is set to their sum, as the total reconstructed by
    RECONR in the PENDF tape to whose File 3 the self-shielding factors are applied, with the PURR message "total
    xs greater than its components ... check evaluation file" (evaluation issue); a total below its components is
    reported. Before, the excess was a background of the total. Evaluations concerned: ENDF/B-VIII.1 21,
    FENDL-3.2d 4. ENDF/B-VIII.1 Pu-240 at 40 keV: total 0.4 b above its components below the inelastic threshold,
    infinitely-dilute total 13.33 -> 12.90 b (PURR 12.90 b); Lu-176: MF3/MT2 1.9182 b at 200 eV (MT1 54.082 b =
    19.18 + 34.90 b), infinitely-dilute total at 250 eV 58.4 -> 49.1 b (PURR 49.1 b). ETOX (iurm=0) is unchanged.
  - Test 90 reference tape updated (Fe-58, ENDF/B-VIII.0, below the competition at 500-600 keV: last digits);
    the other tests are unchanged.

## NJOY2016.80+ (IAEA-NDS, 18 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 18Dec26. UNRESR
Laplace method: floor of the total cross section, as in PURR.

  - UNRESR: new optional entry `smin` (card 2, 6th value), used with iurm=1 only, default 0.02, with the
    definition of PURR: >0 fraction of min(sigma_t,inf, sigma_pot) (at most 0.1), <0 |smin| barns (at most
    min(sigma_t,inf, sigma_pot)/10), 0 no floor (the t integral is cut, as in vers 17Dec26). The part of the
    distribution of the total below the floor is put at the floor and the difference is added to the elastic. It
    is obtained from the saddle point ts of the transform (tilted mean of the total equal to the floor): the
    transform is used only up to ts, where it is accurate; beyond ts the tilted distribution is taken as a gaussian
    (closed form with the normal distribution function). No cost in computing time.
  - Against a Monte Carlo ladder calculation with the same floor (ENDF/B-VIII.1 Nd-143, Nd-144, Sm-150, La-139,
    U-238; ENDF/B-VIII.0 Fe-58), the factors of the total and capture at sigma0 = 1 and 0.1 b agree within 1-3 %,
    where the cut differed by 10-60 % (Nd-144, 17 % of SLBW totals below zero at 12 keV: within 10 %). Against
    PURR (64 ladders, 20 bins, smin=0.02), median differences of the factors of the total / capture at 1 b:
    Nd-143 -1.0 / +0.1 %, Nd-144 +3.0 / +7.5 %, Sm-150 -4.0 / +3.1 %, Fe-58 -0.8 / -0.1 %.
  - As in PURR, the floor also changes the infinitely-dilute values where SLBW totals below zero are present
    (ENDF/B-VIII.0 Fe-58 at 350 keV: total 4.498 -> 4.554 b).
  - Messages: energies where the floor acts, and where a barn value of smin was reduced.
  - Test 90 reference tape updated (Laplace method with the default floor); the other tests are unchanged.

## NJOY2016.80+ (IAEA-NDS, 17 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 17Dec26. UNRESR
fixes found in the first library runs of the Laplace method (FENDL-3.2d and ENDF/B-VIII.1 neutrons).

  - UNRESR iurm=1: the competitive width is part of the total width and fluctuates with its AMUX degrees of
    freedom (Porter-Thomas nodes as for the fission width; 16 + 16 nodes when both are present); it is not used
    when AMUX=0, as in PURR. The competitive cross section is not computed from the parameters and not added to
    the total (ENDF-6: the competitive reaction is given in File 3; the File 3 background of the other reactions
    is added as in ETOX). Before, the competitive width was fixed and its cross section was added. FENDL-3.2d
    U-238 at 120 keV: infinitely-dilute capture 0.1233 -> 0.1569 b (PURR and ETOX 0.1569 b); at 80 keV the
    factors of the total and capture agree with the Monte Carlo within 0.15 %. Materials with GX > 0 and AMUX > 0
    are concerned. ETOX (iurm=0) is unchanged.
  - UNRESR iurm=1, LSSF=1: File 3 is the entire dilute cross section and MT152 gives the self-shielding factors
    with respect to it; the File 3 cross section of the other reactions (total - elastic - fission - capture, e.g.
    inelastic) is now a background of the total, as in PURR (before, all backgrounds were zero, as in ETOX, and
    the inelastic part was self-shielded with the resonances). FENDL-3.2d U-238 at 80 keV: infinitely-dilute total
    12.775 b (PURR 12.775 b), factor of the total at 1 b 0.963 (PURR 0.966). ETOX (iurm=0) is unchanged.
  - UNRESR iurm=1: GOE determinant every 8 points of the t grid, cubic in ln t in between, and at every point of
    the intervals where that cubic departs from the straight line by more than 0.01 (factors within 0.05 % of the
    determinant at every point); ENDF/B-VIII.1 Nd-143 2.1 times faster.
  - UNRESR iurm=1: with a single sigma0 (1e10) the t grid could be empty and the run stopped (FENDL-3.2d Ne-21,
    Ne-22); the grid now has at least 8 points.
  - UNRESR (both methods): the last energy of the energy-dependent parameters may be below EH by the 7-digit
    precision of the file (FENDL-3.2d La-138: 7.184429+4 eV, EH 7.184430+4 eV); it stopped with "energy dependent
    data undefined" (also in NJOY2016); the end interval is used up to EH, as in PURR.
  - UNRESR (both methods): the energy grid is densified (fixed grid of 78 energies where the evaluation spacing
    exceeds a factor 1.26) up to 5 MeV, as PURR; it stopped at 1 MeV, so unresolved ranges above 1 MeV kept only
    the energies of the evaluation (FENDL-3.2d Fe-58: 2 energies, now 13 as PURR). Evaluations with the
    unresolved range above 1 MeV: FENDL-3.2d 4, ENDF/B-VIII.1 11, JEFF-4.0 11, JENDL-5 1.
  - UNRESR (both methods): File 3 MT19 shares the fission background slot with MT18; when MT19 was absent the
    MT18 values just read were set to zero (NJOY2016 issue). With LSSF=0 the fission background was lost (ETOX);
    with LSSF=1 the Laplace "other" background of the total got the fission cross section (ENDF/B-VIII.1 Pu-241
    at 300 eV: infinitely-dilute total 68.7 b instead of 44.9 b). Evaluations with an unresolved range, MT18 and
    no MT19: FENDL-3.2d 3 (Th-232, U-235, U-238), ENDF/B-VIII.1 18 (Th, Pa, U, Np, Pu, Am).
  - Test 90 reference tape updated; the other tests are unchanged.

## NJOY2016.80+ (IAEA-NDS, 16 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 16Dec26. UNRESR
Laplace method for the self-shielded cross sections.

  - UNRESR: new optional entry `iurm` (card 2, 5th value). 0 (default): ETOX, as NJOY2016. 1: Laplace method: the
    Bondarenko cross sections of MF2/MT152 (same quantities and layout) are computed from the exponential moments
    <exp(-t sigma_t)> and <sigma_x exp(-t sigma_t)>, integrated over t with the weight exp(-sigma0 t), for the
    ensemble of SLBW ladders defined by the average parameters (Doppler-broadened profiles, Porter-Thomas widths,
    GOE level positions in each (l,J) sequence through the Fredholm determinant of the GOE kernel), without
    sampling. 2, 3, 4: reserved for the Laplace method with probability bands (error, not yet implemented).
  - Against a Monte Carlo ladder calculation of the same SLBW model (ENDF/B-VIII.1 U-235, U-238, Pu-239, Ta-181,
    La-139, Nd-143, Tc-98; 17 energies, 293.6 and 1200 K), mean deviation of the self-shielding factors at sigma0
    = 10, 1, 0.1 b: Laplace 0.25, 0.82, 1.9 %; PURR (smin=0.02) 0.33, 1.06, 1.7 %; ETOX 3.4, 6.9, 8.2 %.
  - Where SLBW totals below zero dominate the t integral of a sigma0, the integral is cut at the minimum of its
    integrand (equivalent floor); where they are present but do not dominate, they stay in the averages (no
    floor, unlike PURR with smin). Messages give both kinds of points.
  - Cost: 2-5 s per energy and temperature (U-238 1.8 s, U-235 3.3 s), two to six times more than PURR with 64
    ladders.
  - UNRESR, PURR: card 2 is read as one line closed with a slash, so that the new optional values (iurm, smin) are
    read also from cards without a slash; before, such a card read the next card (test 76).
  - Test 90 (Fe-58, ENDF/B-VIII.0 beta4): ETOX and the Laplace method. The other tests are unchanged.
  - Manual: new chapter 4 (UNRESR); the following chapters are renumbered.

## NJOY2016.80+ (IAEA-NDS, 15 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 15Dec26. UNRESR and
PURR unresolved l=3 sequences.

  - UNRESR, PURR: for l=3 (f-wave) sequences UNRESR used the l=2 penetrability and phase shift and PURR kept the
    values of the previous sequence; the l=3 formulas of the ENDF-6 manual (Appendix D, eqs. D.12 and D.13) are now
    used, and l above 3 stops with an error.  Only Fe-58 has l=3 unresolved sequences in the libraries scanned
    (ENDF/B-VIII.0, ENDF/B-VIII.1, FENDL-3.2d, JEFF-4.0): ENDF/B-VIII.1 Fe-58 infinitely-dilute capture at 350 keV
    0.0066 b instead of 0.0113 b (file 3: 0.0078 b), total 4.50 b instead of 4.57 b.
  - Test 21 (Fe-58): MF2/MT152 and MT153 change; reference tape updated.  The other tests are unchanged.
  - UNRESR, PURR (no change of results, same version): l=4 (g-wave) sequences are accepted, with the penetrability
    and phase shift of the ENDF-6 manual, Appendix D (R-matrix formulas); the error is now given for l above 4.
    No evaluated file with l=4 unresolved sequences is known; checked with a U-238 file whose l=2 sequence was
    set to l=4 (UNRESR and PURR give the same change of the infinitely-dilute total as an independent ladder
    calculation).

## NJOY2016.80+ (IAEA-NDS, 14 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 14Dec26. UNRESR
parameter interpolation and validity messages.

  - UNRESR: the energy-dependent parameters (LRF=2) were always interpolated linearly (INT forced to 2); the INT
    law of the evaluation is now used, as in PURR.  Only the energies added between the tabulated ones change: from
    1e-6 (ENDF/B-VIII.1 Os-184) to 16% (ENDF/B-VIII.1 Hf-182 capture at 125-170 keV, Cs-134 9% at 12.5-17 keV);
    UNRESR and PURR now give the same infinitely-dilute values there.  INT=5 is used by 179 files of ENDF/B-VIII.1,
    163 of ENDF/B-VIII.0, 64 of FENDL-3.2d, 42 of JEFF-4.0 and 293 of JENDL-5.  (The 14Dec26 release note gave
    only the Os-184 change; corrected in vers 15Dec26.)
  - UNRESR: outside their tabulated grid the parameters kept the values of the previous call; the end interval is
    now used, as in PURR, with a message (ENDF/B-VIII.0 Pt-192: grid from 34802.9 eV, range from 34793.6 eV).
  - UNRESR, PURR: degrees of freedom above 4 (ENDF-6: 1 to 4) indexed the fluctuation tables out of bounds; now an
    error (no such file in the libraries scanned).  UNRESR: more than 150 energies overwrote the energy list; now
    an error (largest number found: 138, JEFF-4.0 Eu-152).
  - UNRESR messages, values unchanged: sigma0 plus the effective background <= 0 (ENDF/B-VIII.1 Na-22), 1-yj or
    1-yk <= 0.001, overlapping resonances ((<Gamma>+Delta)/D > 0.3 for a sequence with at least 5% of the largest
    strength; the ETOX method assumes isolated resonances and is not reliable at small sigma0 there, so PURR
    should be used), parameters outside their grid, negative or NaN values.

## NJOY2016.80+ (IAEA-NDS, 13 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 13Dec26. PURR
self-shielding factors for LSSF=1 evaluations; 0 K and sigma0=0.

  - PURR: with LSSF=1, file 3 is the entire dilute cross section and file 2 is used solely to compute the
    self-shielding factors (ENDF-6 manual, Sections 2.3.1 and 2.4.17).  The IAEA version rescaled every sample to the
    file-3 value of its reaction before the Bondarenko averaging and the binning; this also scaled the fluctuations
    and changed the factors wherever the file-2 average and file 3 differ (ENDF/B-VIII.1 Tc-98 at 8.5 keV: capture
    factor at sigma0=1 b 0.42 instead of 0.73).  The rescaling is removed: samples, tables and Bondarenko values come
    from file 2 only, as in NJOY2016 (identical PENDF output to the NJOY2016 PURR for ENDF/B-VIII.1 Tc-98, U-238 and
    Pu-239 with smin=0).  LSSF=0 results do not change.  A message gives the number of energies where the
    infinitely-dilute file-2 average and file 3 differ by more than 5% (total, capture, fission), an evaluation
    issue.  LSSF=1 materials with a median file-2/file-3 difference above 5%: FENDL-3.2d 34, ENDF/B-VIII.1 121,
    JEFF-4.0 437, JENDL-5 90.
  - PURR: a temperature of 0 K and sigma0=0 gave NaN (division by zero); they are computed with 1e-6 K and 1e-3 b
    (note after the input listing).  1e-6 K gives the 0 K result (ENDF/B-VIII.1 U-238 at 27 keV, capture at
    sigma0=10 b 0.2375 b, independent Monte Carlo at 0 K 0.2376 b); 1 K would not (Doppler width 0.2 eV, larger
    than the resonance widths).
  - Tests 21, 31, 39, 40, 41, 42 and 87 (LSSF=1 materials): only MF2/MT152 and MT153 of the PENDF tapes and the
    probability tables of the ACE files change; reference tapes updated.  The other tests are unchanged.

## NJOY2016.80+ (IAEA-NDS, 12 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 12Dec26. ERRORR
subsections with MAT1 equal to the material's own MAT number.

  - ERRORR: ENDF-6 (Sections 33.3.1 and 40.3) says that MAT1=0 shall be used for MAT1=MAT.  Some evaluations give
    their own MAT number instead.  ERRORR took them as covariances with another material and dropped them without a
    message (with iread=0), so the cross-reaction covariances of these materials were lost.  MAT1 equal to the
    material's own MAT is now taken as MAT1=0, with a message giving the number of such subsections.  Found in
    ENDF/B-VIII.0 (H-1, Li-6, B-10, Np-237), ENDF/B-VIII.1 (H-1, B-10, Np-237), JEFF-4.0 (H-1, Li-6, Be-9, Np-237,
    U-235 MF40), JENDL-5 (H-1) and FENDL-3.2 (O-17, S-32, S-33, Lu-175, Lu-176, Re-185, Re-187, Pt-190, Pt-192,
    Pt-194, Pt-195, Pt-196, Pt-198).  LANL 30 groups: ENDF/B-VIII.1 Np-237 21 non-zero cross-reaction blocks (none
    before), FENDL-3.2 O-17 45 (3 before), JEFF-4.0 Be-9 127 (21 before); for JEFF-4.0 Be-9 the elastic (MT2,
    derived from MT1 and the partial reactions) now has negative variances above 3.7 MeV and the joint matrix is
    invalid (evaluation issue).
  - All tests unchanged.

## NJOY2016.80+ (IAEA-NDS, 11 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 11Dec26. ERRORR
ireg=2 (nearest correlation matrix): eigenvalue floor, tolerance and iterations; ireg=0 and 1 do not change.

  - ERRORR (ireg=2): the eigenvalue floor was epsreg*largest; for large matrices it forced most eigenvalues up to
    a large value (ENDF/B-VIII.0 U-235 on the evaluator grid, 3117 rows, largest 831: floor 0.83), so the iterations
    converged slowly (more than 550 iterations, about 8 hours, without convergence) and most correlation was
    removed.  The floor is now 1e-3, 1e-3 times the mean eigenvalue of a correlation matrix.  Tolerance 1e-4 on the
    relative change per iteration (was 1e-6), at most 100 iterations (was 2000).  If eigenvalues below the floor
    remain, the last iterate is shifted as in ireg=1 (zeros kept); when not converged a message says that the matrix
    is to be used with caution.  Progress on the terminal every 25 iterations for 500 rows or more.
    ENDF/B-VIII.0 U-235, LANL 30 groups: 28 iterations (183 before), median ratio of the regularized to the evaluated
    correlations 0.785 (0.78 before).
  - All tests unchanged.

## NJOY2016.80+ (IAEA-NDS, 10 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 10Dec26. ERRORR
regularization options redefined; the default results (ireg=0) do not change.

  - ERRORR (ireg=1): the former ireg=1 regularized each reaction alone (its block with itself); the joint matrix of
    several reactions stayed invalid, a shrunk diagonal block could make the cross blocks worse, and the derived
    reactions (MT1, MT4, MT452) were no longer the sums of their parts.  ireg=1 is now the eigenvalue shift of the
    joint matrix of the independent reactions, with the derived ones rebuilt (the former ireg=2, same results).
    mfcov=34: the joint matrix of the Legendre orders l>=1 of the reaction, as before.
  - ERRORR (ireg=2, new): nearest correlation matrix (N. J. Higham, IMA J. Numer. Anal. 22 (2002) 329) of the same
    joint matrix, with eigenvalues not below epsreg*largest and the zero correlations kept; mfcov=31, 33, 40 and 34.
    The shift divides every correlation by 1+delta; here the correlations change mostly where the matrix is invalid
    (ENDF/B-VIII.0 U-235, LANL 30 groups, correlations |r|>0.1 of the evaluation: median ratio of the regularized
    to the evaluated value 0.04 with ireg=1, correlations divided by 23.06; 0.78 with ireg=2).  Alternating
    projections with Anderson acceleration (at most 2000 iterations; at most 5000 rows, else ireg=1 with a message;
    the time of the first iteration and an estimate of the total are printed); when not converged, the last iterate
    shifted to a valid matrix, with a warning.  ENDF/B-VIII.0 on the evaluator grid (ign=-1): U-238 644 rows,
    U-235 3117 rows.
  - ERRORR: ireg is ignored for the intermediate tape of mfcov=33 with il0=2 (regularized in the mfcov=34 run).
  - MATHM: new eigsyv (eigenvalues and eigenvectors of a symmetric matrix) and ncmcor (nearest correlation matrix).
  - All tests unchanged.

## NJOY2016.80+ (IAEA-NDS, 9 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 09Dec26. ERRORR
joint regularization (ireg=2) of the independent reactions only; the default results (ireg=0) do not change.

  - ERRORR (jntcov, ireg=2, mfcov=31 and 33): the derived reactions (sums of other reactions: NC sub-subsections with
    LTY=0, e.g. MT1 and MT4, or MT1 added by addmt1) were in the joint matrix with their parts, so the same defect was
    counted several times, delta was over-estimated (ENDF/B-VIII.0 on the evaluator grid: correlations divided by
    20.98 instead of 15.15 for U-238, 442.7 instead of 297.2 for U-235) and the derived reactions were no longer the
    sums of their parts.  Now only the independent reactions form the joint matrix and the derived ones are rebuilt
    from the regularized independent ones (C_D = T C_I T^T), so they stay the sums of their parts.  In the joint
    check the |r| > 1 of the blocks of derived reactions are listed as inherited; the evaluation-issue message counts
    the independent reactions.  A derived reaction whose covariance is not the sum of its parts is reported and left
    unchanged; a user group across a boundary of the NC energy ranges takes the formula of its mid-point (message).
    mfcov=40 unchanged (all reactions independent).
  - ERRORR (gridd): non-zero NI data of a derived reaction in the energy range of its NC formula (LTY=0) are not used
    (the covariance is that of the sum of its parts); this was silent, now a message (evaluation issue).

## NJOY2016.80+ (IAEA-NDS, 8 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 08Dec26. Two fixes
of W. Haeck (LANL NJOY2016 branch fix/sammy-derivatives) taken into the IAEA version; the third fix of that branch
(transposition of the resolved-range covariance in covcal) was already in the IAEA version.

This update fixes the following issues (also in LANL NJOY2016.80):
  - ERRORR (rpxsamm, MF32 LRF=7 LCOMP=2): the standard deviations of each spin group were read over NX (N2H)
    instead of the number of resonances NRSA (L2H); the two agree in files where NX = NRSA (FENDL-3.2d W-182,
    W-184: results unchanged).  An error stop is added when the number of resonance parameters is not the order of
    the correlation matrix.
  - SAMM (setr, setqri): psmall was initialised to 0 and the small-penetrability regime was detected by
    psmall /= 0, so it was missed when the penetrability factor is zero.  psmall is now initialised to -1.  It is
    used only for the partial derivatives (ERRORR); RECONR cross sections do not change.

ERRORR MF32 LRF=7 read as in the ENDF-6 manual and the endf-parserpy recipe mf32.  No real files with these cases are
known (ENDF/B-VIII.0, VIII.1, JEFF-4.0, JENDL-5, FENDL-3.2d); results of all real files unchanged:
  - ERRORR (rpxsamm, LCOMP=2): the uncertainties of a resonance follow its values padded to full lines of 6 words;
    the stride was 12 words, right only for NCH <= 5.
  - ERRORR (resprx, ISR > 0): the LIST of the scattering-radius uncertainties DAP (LCOMP=1 and 2) was not read and the
    following records were misread; it is now skipped (DAP not used for LRF=7).
  - ERRORR (rpxsamm, LCOMP=1): only the first of the NSRS short-range subsections was read; now all, each covariance
    block after those of the previous subsections.

## NJOY2016.80+ (IAEA-NDS, 7 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 07Dec26. ERRORR
review: MF35 with a GENDF tape, MF40 flux, joint check of the covariance matrices, PENDF and GENDF together.  New
value ireg=2 (card 7); the default results change only in the cases listed.

This update fixes the following issues (also in LANL NJOY2016.80):
  - ERRORR (colaps, fssigc; mfcov=35 with a GENDF tape): every union group got the chi of the whole GROUPR group
    and the user-group chi was their flux-weighted average (chi treated as a cross section); right only when the
    user groups are the GENDF groups (U-235 ENDF/B-VIII.0 on the MF35 grid: chi summed 20.6).  A union group
    spanning several GROUPR groups counted only the first (GENDF VITAMIN-J 175, output LANL 30: chi summed 0.16).
    Now the union chi is the probability of the union group and the user-group chi their sum; the MF35 covariance
    is collapsed with the union widths (exact; was the incident flux).  Same groups in GROUPR and ERRORR:
    unchanged.
  - ERRORR (rdgout): the union flux was read from the MF3/MT1 records only, written by GROUPR only where the cross
    section is not zero; for a file without MF3 (IRDFF-II Zn-nat) the MF40 productions came out zero.  The groups
    without an MT1 record now take the flux of the other MF3 sections (message).
  - ERRORR (covout): only the block of each reaction with itself was checked.  Now, for every pair of reactions,
    the correlations |r|>1 in the user groups are listed (U-235 ENDF/B-VIII.0 MF33: 19 pairs, up to 22.6, already
    in the evaluated file).  New ireg=2 (mfcov=31, 33, 40): the joint matrix of all the reactions (up to 15000
    rows) is regularized (negative variances in absolute value, |r| clipped to 1, eigenvalue shift); the output
    tape is rewritten.
  - ERRORR (colaps): with a GENDF tape the union-group values are constant in each GENDF group and the flux is
    proportional to the width, an approximation because the union grid holds the covariance energies of the
    evaluation inside the user groups (U-238 JENDL-3.3, LANL 30: standard deviations up to 39 % off for MT102 and
    90 % for threshold reactions against the PENDF path).  Now, when npend and ngout are both given (mfcov=33, 34,
    not iread=2), the PENDF shape within each GENDF group is used, normalized to the GENDF averages (PENDF path
    within 7e-7, GENDF averages kept); with ngout only, a message.
  - All tests unchanged.

## NJOY2016.80+ (IAEA-NDS, 6 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 06Dec26. GROUPR
weighting flux on a union grid.  Bug fix, no new options.

This update fixes the following issue (also in LANL NJOY2016.80):
  - GROUPR (genflx): the weighting flux table is taken linear between its points, but its grid missed points
    where the flux is not linear.  The flux calculator (iwt<0, felo-fehi) used the total cross-section grid only
    (the elastic grid, the steps of the weight function and the group bounds were missing): with VITAMIN-E the
    Maxwellian/1-E breakpoint at 0.414 eV fell between two PENDF points and the infinite-dilution group fluxes
    were up to 1 % high (0.1 % in the 1/E region), with MT252/MT253 and the elastic matrix of that group off by
    up to 12 % (FENDL-3.2d W-184, U-238).  The narrow-resonance (Bondarenko) table (iwt>0 with nsigz>1, and above
    fehi with iwt<0) did not contain the group bounds.  Now the grid is the union of the total and elastic
    grids, the weight-function steps and the neutron group bounds (computed flux), and of the total grid, the
    weight-function steps, the unresolved points and the group bounds (narrow-resonance table).  With the flux
    calculator the infinite-dilution values now agree with iwt>0 to about 3e-5 (FENDL-3.2d, 162 materials, all
    MF3 reactions and MF6 P0 matrices).  Without the flux calculator the changes are small: MF3 <= 6e-5 for
    FENDL-3.2d (MT252/MT253 up to 4e-3 at 40-50 MeV), MF6 row sums <= 2e-5.
  - Reference tapes of tests 02 (tape29), 11 (tape27, tape28) and 47 (tape55) updated (numbers changed, GROUPR
    with nsigz>1); all other tests unchanged.

## NJOY2016.80+ (IAEA-NDS, 5 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 05Dec26. Multigroup
branch GROUPR, GAMINR and MATXSR; RECONR and BROADR review.  Bug fixes, no new options.

This update fixes the following issues (all of them are also in LANL NJOY2016.80):
  - GROUPR (panel, getwtf): the weighting flux is evaluated at the quadrature points with its own law (TAB1
    interpolation law, analytic weights directly) instead of linear between the panel ends; Bondarenko
    self-shielded fluxes rebuilt from W(E) and the flux ratios, linear in E between the PENDF points; group flux
    and reaction rate with the same quadrature (at least Simpson); analytic weights stepped so that the weight is
    linear within 1e-4 over a panel.  Shielded groups up to 1.3e-3, P1 fluxes at sigma0=0.1 up to 2.8 % and
    fluxes on the flanks of the VITAMIN-E fusion peak up to 10 % were off; now ~1e-6 of exact group integrals.
  - GROUPR: getmf6 panel search read one entry past the subsection; getsig first TAB1 point with nonzero cross
    section flagged as a discontinuity; cm2lab LAB distribution renormalized to the CM sum.
  - GAMINR (gpanel, gtflx): weight at the quadrature points with its TAB1 law, steps limited, the same quadrature
    for flux and reaction rate, integration from the panel bounds; iwt=3 weight extended from 1 keV-30 MeV to
    10 eV-60 MeV (zero outside before).
  - MATXSR: constant sub-block (10d) of the non-reference submaterials stored as differences from the reference
    (MATXS format); no empty 7d/9d record before a first vector or band of maxw words or more; nbmax 2000 -> 20000
    (up to 9999 groups) with a length check in lst1io; triton continuum MT749/759 named 'tcn' (was 'tcd').
  - RECONR: double read at a buffer start in emerge and in the SAMMY MF4 output (section shifted or end of file);
    lunion end flag when the last grid point is dropped; csmlbw2 g/h update energy per section.  UTIL loada/finda:
    error if a record does not fit in the buffer.
  - BROADR: bsigma panel search also downward (broadened cross sections were off by up to 1 % at single points,
    U-238 MT102 12-17 keV; now within ~1e-6 of the exact Doppler integral); tt1old reset only at the first output
    point (was every page); thinb keeps the last point written across pages.
  - Reference tapes of tests 02, 03, 04, 07, 10, 11, 15, 16, 17, 20, 21, 24, 26, 30, 31, 32, 35, 40, 42, 46, 47,
    55, 63, 65, 69, 73, 75 and 86 updated (numbers changed); all other tests unchanged.

## NJOY2016.80+ (IAEA-NDS, 3 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 03Dec26. ERRORR
MF32 sensitivities, Doppler option and MF34 il0=2; MODER and COVR for the new ERRORR tapes.

This update fixes the following issues and adds the following options:
  - ERRORR covariance sections taken from the tape, not from the MF1/MT451 dictionary (warnings for the
    differences); SLBW (LRF=1) cross sections in rpendf for LCOMP=1/2.
  - ERRORR MF32 sensitivities: group averages of the ERRORJ derivatives (first point lost, end weights exchanged,
    groups without points), step and grid of the resonance-energy derivative, integration of the SAMMY derivatives,
    scattering radius (NLS from MF2, APL restored, only AP perturbed for LRF=1/2, no division by DAP, reset per
    range).  The issues are also in LANL NJOY2016.80.
  - ERRORR new card 3 entries ndop, npg (default 0 = previous results): MF32 sensitivities Doppler broadened to
    tempin with the broadr kernel up to the top of the resolved range.
  - ERRORR MF34 il0=2 (card 7, 10th entry): covariance of sigma*a_l (MF33, MF32 and the MF34 (0,l) and (l,l1)
    blocks combined on the union grid), MF3/MF34 MT295 (MT2) or MT296 (MT51); two chained runs (mfcov=33, then
    mfcov=34 with the first tape on nin).  With il0=2 MT291/292 also carry l=0.  il0=0 and il0=1 unchanged.
  - ERRORR union-group averages from the PENDF with Gauss-Legendre panels (the trapezoid was ~1 % high on the iwt=6
    tail above 14 MeV) and the flux below the threshold of the first reaction from the weight function.  Also in
    LANL NJOY2016.80.
  - MODER: ERRORR MF34 sections with several blocks and MF3 MT291-298 with several lists; ERRORR MF40 tapes in the
    current and the MF10/MF40 layouts, both directions.
  - COVR: ERRORR il0=2 tapes (MT291-294 with l=0, MT295-298 sigma*a_l).
  - Reference tapes of tests 04, 05, 15, 16, 17 and 20 updated (numbers changed); all other tests unchanged.

## NJOY2016.80+ (IAEA-NDS, 1 December 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 01Dec26. ERRORR
covariance processing (MF31, MF32+MF33, MF34, MF35, MF40), COVR, GROUPR angular distributions, SAMM, new MATHM
routine eigsym, and two LANL pull requests (W. Zywiec).

LANL pull requests taken unchanged (author W. Zywiec, njoy/NJOY2016):
  - [#429](https://github.com/njoy/NJOY2016/pull/429) THERMR (rdelas): the nearest coherent elastic temperature is
    used; every MF7/MT2 table within temp/1000+5 K was accepted and the last one read was kept; error when the
    nearest one is outside that tolerance.
  - [#430](https://github.com/njoy/NJOY2016/pull/430) GROUPR (getaed): coherent elastic angular data integrated
    across the Bragg edges inside a group (10-point Lobatto rule); the group mean cosine was off by up to 1.5e-2.

This update fixes the following issues and adds the following options:
  - GROUPR (getdis, getco, getfle): Gauss points of the elastic/discrete feed functions not reduced with the width
    of the cosine sub-intervals; tabulated angular distributions converted panel by panel (new routine tableg) and
    normalized; stale Legendre coefficients when their number decreases with energy.  MT251 at 34-55 MeV was up to
    2.7 % low (FENDL-3.2d), elastic matrix P1-P6 up to 3.4e-2.  The three issues are also in LANL NJOY2016.80.
  - ERRORR MF34: MT251 covariance with the mean from MF4 and the PENDF (sigma_el*phi weighting) or the GENDF; new
    card 7 entries ireg (8th), mt34 (9th, MF34/MT51 -> MT254) and il0 (10th, L=0 blocks; il0=2 not coded yet);
    legord (4th) > 1 adds the lab Legendre moments a_l and their joint covariance (MF3 and MF34 MT291, MT292 for
    MT51).  Defaults give the previous results.
  - ERRORR covariance checks for every mfcov: negative variances, |r|>1 and eigenvalues of the correlation matrix
    (MATHM eigsym; invalid below -1e-3 of the largest eigenvalue), reported; with ireg=1 an invalid diagonal block is
    regularized, R' = (R + delta I)/(1 + delta), a valid matrix but not a corrected evaluation.
  - ERRORR MF31: nu-bar weighted with sigma_f*phi (it was phi); no GENDF tape required (nu-bar from MF1 and the
    PENDF); spontaneous fission printed only.
  - ERRORR MF32+MF33: total/partial terms of MT1, SAMMY cross-reaction matrices, explicit MT1, MT1 derived from the
    MF33 partials when missing; relative covariances divided by sigma*sigma' without the 1e-20 clamp.  At tempin
    the MF32 relative covariances are the 0 K ones in both resonance methods (errorj: 0 K sensitivities were
    divided by the cross sections at tempin; sammy: the MF3 background was missing from the denominator, also at
    0 K, and the groups at the range limits used an approximation); message where Doppler broadening matters.
  - ERRORR MF35: no 1e-20 clamp, chi at efmean, zero-sum test, spectra from MF6 (LAW=1, LAW=7), absolute values
    written down to 1e-38.  MF40: several subsections and products per MT.
  - COVR: MF40 products, MF34 MT254 and MT291-299, eigenvalue checks and warnings, mean of mu-bar and a_l on a
    linear scale.
  - SAMM: bigeta precision (LANL fix #415 used a single-precision literal); background R-matrix (LRF=7, KBK>0).
  - Reference tapes of tests 02, 04, 11, 15, 16, 17, 18, 20, 27, 30, 34, 46, 47, 65 and 88 updated (numbers changed);
    all other tests unchanged.

## NJOY2016.80+ (IAEA-NDS, 28 November 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 28Nov26. ACER changes
(acefc: products given with MF6 LAW=6, mean laboratory energies of LEP=1 data; acer: new input option no61).

This update fixes the following issues:
  - ACER (acefc, acelcp, heating of MF6 LAW=6 products): the mean laboratory energy of a phase-space product was
    integrated over the laboratory cosine with 11 points. When the product goes into a forward cone this integration
    fails, and the heating jumps when the edge of the cone crosses a grid point (d+H-3 MT51 triton: heating number times
    total cross section 1.072 -> 0.924 MeV-b between 8.6 and 9 MeV). It is now the exact value, <E_lab> = E_cm + <E'>
    (isotropic emission in the centre of mass), with <E'> from the x-table written to the ACE file. The same code is in
    LANL NJOY2016.80. A message is given when NPSX is outside 3-5, the range for which ENDF-102 (Section 6.2.8) defines
    the phase-space law.
  - ACER (acefc, acelf6 and acelcp, MF6 LAW=6 two-step reactions): every LAW=6 product was written as ACE law 66, with
    the maximum energy from the whole available energy. For a two-step reaction (APSX < AWR+AWI) ENDF-102 (Section 6.2.8)
    gives the phase-space particles only the fraction (M-APSX)/M of it (M = AWR+AWI), which ACE law 66 cannot carry (the
    transport code computes the maximum energy with its own formula). Such products, and those with NPSX outside 3-5
    (n=2 as a delta at the maximum energy), are now written as law 67 in the laboratory system (isotropic phase space in
    the centre of mass, Newtonian transformation with the incident and product masses), with an angular-distribution
    entry for the product, and their heating uses the same energy. ENDF/B-VIII.1 and JEFF-4.0 d+H-3 MT51: mean proton
    energy 0.691 MeV at 6 MeV instead of 1.381 MeV; mean energy of the tables within 1.2e-5 of the exact value. One-step
    reactions with NPSX = 3-5 (n+H-2 MT16, p+H-2 MT28, p+He-3) keep law 66.
  - ACER (acefc, aveep, ef0int, IAEA routine): for LEP=1 (histogram in the outgoing energy) the upper end of each energy
    interval used the cosine of the next point; the ENDF-6 rule for INT=1 (y = y(i) for x(i) <= x < x(i+1)) gives the
    value of the lower point. Production heating of MF6 LAW=1, LEP=1 data in the centre of mass changes by 1e-6 to 1e-4
    (tests 14, 55 and 71: largest change 1.6e-4 in test 14; their reference tapes are updated, all other tests are
    unchanged).

New input option:
  - ACER card 6, no61 (sixth entry after newfor, iopp, ismooth, no7, icpel; default 0 = as NJOY2016): MF6 LAW=1 data in
    the centre of mass with Legendre (LANG=1) or tabulated (LANG>=11) angular distributions, written as ACE law 61 by
    default, are written as law 67 in the laboratory system. no61=1: for incident charged particles (production blocks
    and the outgoing particle of the incident type); no61=2: also the charged products of incident neutrons. Outgoing
    neutrons are never converted. The mean energy of the tables agrees with the exact value within 1e-6 to 6e-4. The
    option is echoed only when it is not 0; with no61=0 the ACE files are identical to those of vers 14Nov26 except for
    the changes above.

## NJOY2016.80+ (IAEA-NDS, 14 November 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 14Nov26. ACER
changes (acepa, photo-atomic data; acefc, incident charged particles and generalized yields); BROADR change (MT4 of
isomeric targets); RECONR change (end of a section in the union grid); HEATR gives one more message.

This update fixes the following issues:
  - ACER (acepa, alax, photo-atomic data, iopt=4): the transition energies of the atomic relaxation are computed as
    differences of the binding energies of the subshells involved, EBI(i)-EBI(j)-EBI(k) (EBI(k)=0 for a radiative
    transition), and used for the fluorescence lines (JFLO) and the heating; the file values ETR are only compared with
    them (message when they differ by more than 1e-3; energetically closed transitions are listed). The fluorescence
    energy subtracted from the heating is weighted by the K-shell fraction (1-rhok) of the photoelectric events above the
    K edge and by the L-shell fraction (1-rholt) above the mean L edge, as in the JFLO block (MCPLIB04 behaviour); the
    K-O and K-P lines are counted with the K-beta2' group; Z is taken from the ZA of the relaxation file (Fm is MAT 9920).
    With EPDL2025/EADL2025 the heating for Z=12-100 agrees within 0 to +6 % with a cascade reference above the L1 edge
    (previous code down to -62 %); with EPDL97/EADL97 the MCPLIB84 heating is reproduced within 1e-6 for Z=26-30.
  - ACER (acefc, acecpe, incident charged particles): when two elastic tables are given at the same energy (change of
    representation LTP=1 -> LTP=12, JENDL-5 = JEFF-4.0 = FENDL-3.2 p+Li-7 at 10 MeV), the union-grid point at that energy
    took the left-hand table and the step of the evaluation was lost (1.875 b instead of 1.614 b at 10 MeV). It now takes
    the right-hand table, and the shaded point below it the left-hand one.
  - HEATR (mt5tab, output only): where the MT5 residuals given with LAW=0 are used for the recoil, a message is given
    when the sum of the residual yields per MT5 event differs from 1 by more than 5 % (range of the sum and number of
    energies); recoil heating and damage are computed with the evaluated yields. No PENDF or ACE change.
  - BROADR: when MT51 starts at the first grid point (isomeric targets with exothermic inelastic levels), the rebuilt
    MT4 started at MT91, so it was missing where MT51-90 are non-zero and no longer equal to the sum of its parts
    (ENDF/B-VIII.1 Ag-118m; JEFF-4.0 and JENDL-5 isomers). MT4 now starts at the smallest start of the broadened
    MT51-91; the MF1/MT451 record count uses the same index. Fix by M. Becker (LANL NJOY2016 pull request #426); new
    test 89 (ENDF/B-VIII.1 Ag-118m1).
  - ACER (acefc, acelf6): the law probability of a generalized-yield reaction is evaluated slightly above the first and
    below the last yield energy (factor 1.00001). When the neighbouring point is closer than that (yield grid starting
    at 19.99999 and 20 MeV), the summed yield was extrapolated and the stored probability was wrong (ENDF/B-VIII.1 Si-29
    MT5: 2.5e-7 instead of 1 at 20 MeV). The shift is now limited to the middle of the first (last) interval and the
    yield energies are written unchanged. Fix by M. Becker (LANL NJOY2016 pull request #428); test 55 reference tapes
    updated (one probability, 1.000003 -> 1).
  - RECONR (lunion): when a section ends below the top of the union grid and its last point was already taken by
    the panel loop (en left at 0, last energy in enl), the end energy of the section was taken as 0 at label 350:
    the point was left out of the grid and the message gave "ends at 0.00000E+00 eV".  The section now ends at its
    last energy.  JEFF-4.0 Mo-100, Ru-101, Pd-106, Nd-142 to Nd-145
    and Sm-152 (MF3/MT102 to 30 MeV, EMAX 200 MeV): the 30 MeV point is added to the grid, the other values are
    unchanged.  No change in the 88 tests.  Reviewed with IAEA-NDS pull request 32 (V. Lopez), which addresses the
    same truncation.

## NJOY2016.80+ (IAEA-NDS, 10 November 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), vers 10Nov26c. HEATR and
GASPR change; ACER only gives one more message.

This update fixes the following issues:
  - HEATR (mt5tab): the effective MT5 residual built from the charge and mass deficit of the MF6/MT5 products (where the
    evaluation gives no residual nucleus) is now used only when the product yields are balanced where residuals are given
    (charge and nucleon balance within 5 %, the rule of GASPR for the decay of the MT5 residuals), no residual yield is
    negative at that energy, and the deficit is a nucleus heavier than He-4. Otherwise the deficit is an inconsistency of
    the light-particle yields and no recoil is added, with messages. Inconsistent TENDL-2010 MT5 data in the FENDL-3.2
    Li-6 and Li-7 files (negative or missing residual yields at the first table, 20 MeV, and in Li-6 at 100-200 MeV) had
    given residual recoils of 4-13 MeV: heating up to 1.7 times and damage up to 2.4 times too large at these energies.
  - HEATR (mt5tab): a product given in MF6/MT5 with LAW=0 (unknown distribution) is a residual whatever its ZAP. H-4 to
    H-7 given with LAW=0 (JENDL-5 Be-7 and Be-10) were taken as light particles without distribution, and then no residual
    of the section got a recoil (heating and damage 8-124 % too low above 20 MeV). The effective residual is also used
    when the deficit is one bound light particle not given in File 6 (p, d, t, He-3, He-4), with the same conditions.
  - GASPR: prompt break-up of H-5, H-6 and H-7 into a triton and neutrons (as H-4) for the MT5 residuals.
  - ACER (incident charged particles): a LAW=0 product with ZAP 1004-1999 gives the "no heating info for recoil particle"
    message like the other LAW=0 residuals; the ACE files do not change.

## NJOY2016.80+ (IAEA-NDS, 5 November 2026)
Update of the IAEA Nuclear Data Section version (D. Lopez Aldama, dlopezaldama@gmail.com), used for the final FENDL-3.2d
production and for the NDLIB processing of ENDF/B-VIII.1, JEFF-4.0 and JENDL-5. Only HEATR, GROUPR, ACER (acefc) and
GASPR change. New options keep the NJOY2016 behaviour by default.

This update fixes the following issues:
  - HEATR, GROUPR, ACER: MF12 LO=2 photon cascades. Levels reached through an intermediate level were populated with TP*GP
    instead of TP (ENDF-102, MF12), so the photons below converted transitions were lost (present since NJOY97). Messages
    for GP outside [0,1] and for transitions to levels that are not in the list.
  - HEATR: mean secondary energies of MF6 LAW=7 and LAW=1 LEP=2 by exact integration in each interval.
  - HEATR: File 6 yield records longer than the hinit buffer overflowed it; up to 50 subsections per particle in MF6/MT5.
  - ACER: work area of the generalized neutron yield of several MF6 subsections not cleared (wrong law read for a later
    reaction).
  - ACER: MF6 given for MT201-207 is not used when the other reactions already give the particle (double counting); when it
    is the only source it is used as before, with a warning (ENDF-6 violation).
  - GASPR: storage of the MF6/MT5 product yields and number of products increased, with messages.
  - Array sizes of HEATR, ACER and GASPR checked on 4697 evaluations (ENDF/B-VIII.1, JEFF-4.0, JENDL-5, FENDL-3.2d), with
    truncation messages and explicit initialization.

In addition, this update added the following features and changes:
  - HEATR input kkerma=3: the energy-balance heating of kkerma=2, capped at the kinematic upper limit of the inelastic,
    capture and (n,xn) reaction groups, with or without photon data; internal conversion declared in the evaluation
    (MF12 LO=2, LG=2, GP<1) is kept. Photon energy missing in an evaluation is not deposited locally. A listing diagnostic
    gives, per reaction group and energy band, the energy removed above the kinematic limit.
  - HEATR kkerma=2: the lower limit includes the recoil energy of the residual.
  - ACER: diagnostic of the heating partition (heating minus the charged-particle heating, against the damage).

## NJOY2016.80+ (IAEA-NDS, 28 October 2026)
IAEA Nuclear Data Section version based on NJOY2016.80 (D. Lopez Aldama, dlopezaldama@gmail.com).  The corrections
proposed to LANL are in the NJOY2016 pull requests #370, #371, #374, #376, #379, #380, #382, #384 and a PURR pull
request.  The new input options default to the NJOY2016 behaviour, except the ACER interpolation of the
charged-particle elastic between tabulated cosines (icpel=0, monotone cubic; NJOY2016 has no interpolation there).

This update fixes the following issues:
  - RECONR: sublibrary-dependent treatment (1/v step, zero at threshold and redundant sums only for neutrons; charged particles and photonuclear data), evaluated MT3 kept, sections that are zero everywhere, union grid above a section that ends below the top energy.
  - HEATR: damage energy (MT444) and heating corrections for capture, fission, multi-particle and File 6 reactions, MT5 residuals, discrete charged-particle levels, tabulated angular distributions and incomplete files.
  - ACER: corrections for incident charged particles, photonuclear yields, MF6 LAW=4/5/7, interpolation laws of tabulated angular distributions, tables with zero integral, distributions below the cross-section threshold, isomeric targets, multi-temperature PENDF tapes and check plots.
  - PURR: no negative values in the probability tables; first bin no longer empty with tied minimum samples.
  - GASPR: MT875-891 without MT16, prompt break-up of particle-unstable residuals, LR=1 levels, MF6/MT18 and MF6/MT5 light particles.
  - GROUPR: partial fission excluded from residual production; sqrt(E) smoothing conditions as in ACER.
  - ERRORR: irelco in the HEAD records, negative variances, SAMMY (LRF=3/7) sensitivities.
  - MATXSR, WIMSR, LEAPR, UTIL, ENDF, BROADR, PLOTR, VIEWR: robustness, portability and array sizes.

In addition, this update added the following features and changes:
  - HEATR input kkerma (kinematic KERMA options), mtrec and up to 10 partial kermas with the kinematic check.
  - ACER card 6: no7 (LAW=7 to ACE law 61 or 67) and icpel (charged-particle elastic between cosines).
  - GASPR input idec, mt5opt (residual decays); PURR input smin (floor of the sampled total); THERMR input mgrid.
  - WIMSR: WIMS-D Library Update Project conventions for WIMSD-5 libraries.

## [NJOY2016.80](https://github.com/njoy/NJOY2016/pull/418)
This update fixes the following issues:
  - The ismooth option in ACER assumes that the first outgoing energy in a distribution is always 0, which can lead to outgoing energies out of order and other issues. We now ensure ismooth does not perform its smoothing operation when the first ougoing energy value is not zero.
  - An issue in the Coulomb wave function calculation was corrected (see issue #415), this corrects the known issue of proton emission on Ca40 in ENDF/B-VIII.1. A test using Ca40 has been aded to the test suite.

## [NJOY2016.79](https://github.com/njoy/NJOY2016/pull/395)
This update fixes the following issues:
  - GROUPR output now correctly distinguishes between level numbers and isomeric numbers when extracting nuclide production.
  - LEAPR now sets the EMAX value in MF1 MT451 to be equal to the B(4) value in MF7 MT4.
  - PURR now uses quicksort instead of bubble sort, which leads to a significant speedup in this module. This change should have no effect on the values of the probability table.
  - ACER now correctly handles discrete primary gammas in File 6 for the ENDF/B-VIII.1 release, which uses a different format than JEFF and JENDL libraries.

In addition, this update added the following features and changes:
  - Added optional card9a to GROUPR to support extracting MF=9 and MF=10 production channels with resulting level numbers greater than 9.
  - Two group structures were added to GROUPR (the apollo 99-group structure and the ecco 1962-group structure). The shem epm 295-group structure and shem cea/epm 361-group structure were updated as well.

The cmake files were simplified to allow for the use of LLVM's flang compiler. A minor update was mode to GROUPR as well to allow for compilation with LLVM flang.

## [NJOY2016.78](https://github.com/njoy/NJOY2016/pull/361)
This update fixes the following issues:
  - Tape numbers are now allowed to go up to 999 instead of 99 previously. This change was made to accommodate processing of the light water evaluation in ENDF/B-VIII.1 that has 94 temperatures. Test 84 was added to detect this issue in the future.
  - A few updates were made related to array sizes and array allocation.
  - Adding a message to signal malformed ENDF files when l-value lists for SLBW/MLBW and Reich-Moore have nrs=0 (no resonances given for this l value).

## [NJOY2016.77](https://github.com/njoy/NJOY2016/pull/347)
This update fixes the following issues:
  - Background cross section values for reactions other than total, elastic, fission and capture were not handled properly in the unresolved resonance region. The background for total, elastic, fission and capture is integrated into the unresolved resonance cross section values in the genunr subroutine. In the emerge subroutine, the background in the unresolved resonance region was therefore zeroed out for any resonance reaction. This has never been an issue but now we have LRF=7 evaluations that can define reactions other than total, elastic, fission and capture. Test 82 was added to detect this issue in the future.
  - Increased the size of internal arrays in VIEWR.

## [NJOY2016.76](https://github.com/njoy/NJOY2016/pull/340)
This update fixes the following issues:
  - Increase an array size to properly process Pt covariances in ENDF/B-VIII.1.

## [NJOY2016.75](https://github.com/njoy/NJOY2016/pull/335)
This update fixes the following issues:
  - Corrected a typo in the gateff subroutine in thermr (changed 1220 into 1200, see issue #76)

In addition, this update made added the following features and changes:
  - A small change to the NXS array for continuous energy and photonuclear ACE files (iopt = 1 and 5): in both cases, the isomeric state S, atom number Z and mass number A are now stored in NXS(9), NXS(10) and NXS(11) respectively.
  - A new input option for acer was introduced for setting the zaid identifier of the continuous energy and photonuclear ACE files (iopt = 1 and 5):
      - use za in the zaid regardless of the metastable state of the nuclide (default, this is how NJOY has always worked)
      - use the metastable zaid rules (MCNP 6.3 or lower) in which we use za for ground state nuclides and use za + 300 + s * 100 for metastable nuclides (Am242 and Am242m are exceptions to this rule, for these we use 95642 and 95242 respectively)

## [NJOY2016.74](https://github.com/njoy/NJOY2016/pull/327)
This update fixes the following issues:
  - Correct the Euler-Mascheroni constant (this has an influence on the Coulomb wave functions and therefore influences LRF=7 evaluations that have charged particle channels)

## [NJOY2016.73](https://github.com/njoy/NJOY2016/pull/321)
This update fixes the following issues:
  - Fix an issue in ACER for thermal scattering leading to energy values being out of order when plotting the coherent elastic scattering cross section (this issue only affects plots, the thermal scattering ACE files do not change).
  - Increased allocation of an array in LEAPR to accommodate ENDF/B-VIII.1 thermal scattering evaluations and added a check to avoid an infinite loop when using a very fine beta grid. In addition, LEAPR will now warn the user about potential excessive calculation times and print out progression in the phonon expansion sum when the phonon expansion order is large.
  - Added logic to MODER to read background R-matrix element information from LRF=7 resonance parameter data.
  - Updated RECONR to use background R-matrix element information from LRF=7 and added test 81 using ENDF/B-VIII.1 Sr88.
  - Fixing a few thing related to intel compiler warnings and errors.

## [NJOY2016.72](https://github.com/njoy/NJOY2016/pull/308)
This update fixes the following issues:
  - Fixed an issue in GROUPR related to an error coming up in production matrix calculations. Depending on when a user asks for a production matrix associated to a reaction, it is possible that the reference frame of the previous reaction is used instead (caused by erronously defining an already declared global variable as local with a "save" attribute). In some circumstances, this causes NJOY2016 to error out (with a message related to unsupported reference frames). No test results had to be updated due to this change.
  - Fixed issues in acer to properly print already existing dosimetry and photoatomic ace files when running a stand-alone acer iopt=7 job.
  - The meaning of legord and ifissp in the ERRORR input file has been repurposed when mfcov=34. The values now represent the L,L1 values of the MF34 sub-subsection to be calculated (instead of the first one). By default, the L=1,L1=1 sub-subsection will be calculated which in almost all cases will correspond to the first sub-subsection in the MF34 data (as a result, the default behaviour of NJOY2016 will not change).
  - Increased allocation of arrays to accommodate ENDF/B-VIII.1 evaluations.
  - Fixed a typo in the name for MT195 in ACER.

## [NJOY2016.71](https://github.com/njoy/NJOY2016/pull/301)
This update adds the new MF7 MT451 (thermal scattering general information) ENDF format to MODER so that this module will be able to interpret the new MF7 section. No other capability in NJOY2016 currently uses the information in this section.

This update also resolves an issue encountered when processing some JENDL5 evaluation that use LAW=7 (which ACER converts into LAW=1) due to errors in the temporary files. See issue #293 for more information.

## [NJOY2016.70](https://github.com/njoy/NJOY2016/pull/295)
This update fixes a number of minor issues:
  - Fixed an issue in HEATR when reading evaluations with large multiplicity tables in MF6.
  - Fixed an issue in HEATR when calculating the average outgoing energy from a distribution that uses multiple interpolation ranges in TAB1 records (test 79 was added to detect this issue in the future). Mainly nuclides using MF5 instead of MF6 are impacted by this change (e.g. Sn119 and Sn122 from ENDF/B-VIII.0).
  - Fixed an issue in HEATR where the photon recoil needed to be multiplied by the photon multiplicity to obtain the photon recoil per interaction.
  - Fixed a crash in THERMR when asking for S(a,b) processing (iinc=2) while no ENDF tape is given (nendf=0).
  - Multiple ERRORR calls can now be made in the same input file without crashing. This is of interest to users that wish to process MF34 and MF35 (where ERRORR needs to be called for each sub-subsection and incident energy group). The issue was related to arrays being allocated but not unallocated in the previous ERRORR run in NJOY's Sammy routines (evaluations using MF2 LRF=7 had this issue).
  - Fixed an issue in ACER where the number of photons given in the ENDF file was larger than the hardcoded limit. The new limit is now adaptive.
  - Fixed an issue in ACER where NaN values were produced in the postscript file for the checking plots.

A few compiler warnings have been resolved as well (unused variables). For source files that were corrected in this way, the remaining warnings relate to equality comparisons for real values, unused dummy arguments in subroutines and potential 0 indices into arrays (in all cases, if statements prevented this from happening).

## [NJOY2016.69](https://github.com/njoy/NJOY2016/pull/281)
This update fixes a number of minor issues:
  - PURR now writes Bondarenko data obtained from the probability tables to MF2 MT152 instead of the Bondarenko data obtained from the direct sampled cross sections (for very low dilutions, the Bondarenko data obtained using these two methods does not align, with the direct sampled data leading to extremely low P1 values). When comparing with the Bondarenko data at low dilutions obtained with UNRESR, the Bondarenko data obtained from the probability table directly seems to be the best.
  - MF6 LAW=2 represents discrete two body scattering in which only angular distribution data is given (knowing that the outgoing energy of the secondary particle can be determined through kinematics when the angle is known). When calculating heating numbers based on LAW=2, ACER assumes that the yield of the secondary particle is 1, which is correct in all cases except when MT5 is used as a lumped reaction. Heating numbers in ACER for photonuclear files using LAW=2 in an MT5 entry are now correctly multiplied by the yield. A warning message is printed out whenever this situation is detected. Test 78 was added as part of this correction.
  - Previously, ERRORR would segfault for LRF=7 resonance evaluations when MF33 was present without MF32.  A check for this situation now avoids this.
  - Fixed an issue in GROUPR when reading some of the FENDL3.2 evaluations.

A few compiler warnings have been resolved as well (unused variables). For source files that were corrected in this way, the remaining warnings relate to equality comparisons for real values, unused dummy arguments in subroutines and potential 0 indices into arrays (in all cases, if statements prevented this from happening).

## [NJOY2016.68](https://github.com/njoy/NJOY2016/pull/264)
This update fixes a number of minor issues:
  - there was an indexing error in the calculation of inelastic thermal scattering mubar in ACER for IFENG=2 ACE files. Test 74 was added to track this issue.
  - there was a division by zero that caused a segmentation fault in Debug mode, also for IFENG=2 ACE files.
  - removed an erroneously added FEND record in the PENDF file when no MF12 data gets added to the PENDF file (related to issue #250).
  - correction in ACER to fix issue #250. Previously it could happen that ACER picked the wrong temperature from a multi-temperature PENDF file when the materials in the PENDF only contained linearised MF3 data (no MF10, MF12 or MF23 data was added by RECONR).
  - fixed an indexing problem in CCCCR for delayed neutron data and added test 76.
  - there was a use of wrong memory addresses in CCCR not accounting for GROUPR's energy structure offset.

## [NJOY2016.67](https://github.com/njoy/NJOY2016/pull/243)
This update resolves a number of issues encountered when processing the newly released JENDL5 nuclear data library and TENDL-2021 library for evaluations with sub-actinide fission, and provides fixes for a few minor issues.

Due to an internal compiler error, gcc-11 will not be supported. Users should consider moving to gcc-12 or any version from gcc-7 to gcc-10.

The following minor changes and fixes are included in this version:
  - several corrections to the ERRORR source code to remove compiler warning messages (these were made while looking into issue #211 for gcc-11 compilation)
  - increased the nxcmax array size parameter in ACER to resolve issue #228
  - increased the nthr array size parameter in PURR to resolve an issue in JENDL5 Mn55 (issue #233)
  - fixed an issue for processing JENDL5 U235 in ACER (issue #237)
  - correction in HEATR to properly retrieve the fission energy release component's Q value at 0 eV (issue #209 - there currently is no evaluation impacted by this change)
  - corrected ACER following issue #188. Evaluations using LAW=7 in MF6 data that are added to the DLWH block are impacted by this change (i.e. for secondary particle types that are not the incident particle type). For ENDF/B-VIII.0, only the secondary alphas from MT16 in Be9 is impacted by the change.
  - properly set the za in the case of sub-actinide fission (MF10 MT18 data) when using MF10 automated processing in GROUPR (issue #241)
  - exclude fission from a>4 particle production matrices in GROUPR
  - when using the ign option in GROUPR for predefined group structures, some of the newer options did not return the correct structure, this has been fixed
  - an array size for reading in ENDF data was increased to accommodate a new evaluation

A large number of compiler warnings have now been resolved (unused variables, large static arrays converted into allocatable arrays, etc.). There are still a lot of warnings but their number is heavily reduced. For source files that were corrected in this way, the remaining warnings relate to equality comparisons for real values, unused dummy arguments in subroutines and potential 0 indices into arrays (in all cases, if statements prevented this from happening).

## [NJOY2016.66](https://github.com/njoy/NJOY2016/pull/226)
This constitutes a major update of NJOY to accommodate the latest IAEA photonuclear data library (which uses non-isotropic photon distributions) and the mixed mode elastic scattering ENDF format (adopted in the ENDF format in November 2020).

The following is an overview of the major changes made to NJOY for this update:
  - LAW=61 is now allowed for photonuclear ACE libraries (the secondary angular distributions are now tabulated in all cases instead of being assumed isotropic when using LAW=1 LANG=1)
  - Some photonuclear libraries use MF6/MT18 but with a neutron multiplicity equal to 1 instead of nubar. A warning is now printed when this is encountered and the multiplicity is replaced with the appropriate nubar data.
  - thermal scattering ACE files now support mixed mode elastic scattering (both coherent and incoherent elastic scattering are used), with appropriate updates to THERMR and MODER
  - The XSS array and its size is now set in the common acecm module. Writing out the ACE file and locator checking for photonuclear and thermal scattering files has been enabled as well (previously only available for incident neutron and charged particle ACE files).

In addition, the following minor issues were fixed as well:
  - fixed a typo in a reaction name printed by the ACER output (issue #195)
  - fixed a crash in ERRORR using ENDF/B-VIII.0 U235 for MF34 covariance data (issues #122 and #203)
  - increased the size of an array when processing photonuclear ACE files (issue #204)
  - extended the CLAW (iwt=9,10) weight function to cover 1e-5 -- 2e7 eV
  - fixed issues with ACELAW=33 for continuous energy neutron, charged particle and photonuclear files (issue #212)
  - fixed an issue when using the special charged particle interpolation law (INT=6) in RECONR
  - fixed an issue with MODER not being able to handle MF28 (atomic relaxation data) when converting ASCII to binary

Notes:
  - While the second minor fix no longer results in a crash of NJOY, the resulting covariance matrix is not correct since only the first subsubsection is added to the output (NJOY still calculates the matrices for each subsubsection - see issue #205)

## [NJOY2016.65](https://github.com/njoy/NJOY2016/pull/224)
This release fixes a processing issue for the d+Pt184 from TENDL-2021 in ACER. Some logic issue lead to MT11 being ignored as a deuteron producing reaction and this lead to processing problems in ACER.

This release addresses issue [\#184](https://github.com/njoy/NJOY2016/issues/184) and [\#223](https://github.com/njoy/NJOY2016/issues/223).

## [NJOY2016.64](https://github.com/njoy/NJOY2016/pull/202)
This fixes a bug in ACER when producing photonuclear ACE files using some TENDL2019 evaluations. The use of LAW=4 in MF6 of these evaluations lead to corrupted ACE files related to incorrect logic in counting secondary particle producing reactions.

This release addresses issue [\#201](https://github.com/njoy/NJOY2016/issues/201).

## [NJOY2016.63](https://github.com/njoy/NJOY2016/pull/193)
This fixes a bug in ERRORR when using the `999` option. When using this option, the input and output tapes are not closed in Fortran. This causes problems in NJOY21 as the output from ERRORR isn't completely written to disk before the next module starts. This update simply closes files `nitape` and `notape` which resolves the issue.

In addition, some logic statements in the GROUPR conver and ACER convr subroutines have been corrected to fix failures in the test suite when building in Debug mode.

## [NJOY2016.62](https://github.com/njoy/NJOY2016/pull/191)
This adds a number of changes to NJOY2016 contributed by Toshihiko Kawano, Bob McFarlane, IAEA and CIEMAT. In particular, the following changes were made:
  - fixed an issue in PURR when nunx is not set to the default value (when nunx is set to anything else but 0 or the number of energy points in the unresolved energy region, purr will now properly calculate the probability tables for the given number of tables spread out over the entire unresolved resonance region)
  - fixed an issue in RECONR where the wrong channel radius was used for the calculation of the phase shift
  - array sizes were increased
  - additional allocated arrays are now deallocated at the end of the subroutine in which they were created
  - added consistency checking for probability tables in ACER for continuous energy libraries

## [NJOY2016.61](https://github.com/njoy/NJOY2016/pull/140)
This updates the physical constants used in NJOY2016 to the CODATA2018 values recommended in the [ENDF-6 Formats Manual](https://www.nndc.bnl.gov/csewg/docs/endf-manual.pdf). The manual was updated through a format proposal at CSEWG and merged in the official repository in commit [28aca81c](https://git.nndc.bnl.gov/endf/format/endf6man/-/commit/28aca81c23d96ed783efde7f3759477972040efb).

## [NJOY2016.60](https://github.com/njoy/NJOY2016/pull/172)
When processing new incident charged particle ENDF files, NaN values were discovered in the ACE files. This appeared to be due to an array index overflow. A parameter for the size was added so that we can more easily resize the array, and an error message was added to detect similar issues in the future.

## [NJOY2016.59](https://github.com/njoy/NJOY2016/pull/170)
This release fixes a minor issue in ACER. Whenever an `ACER` check run changed the library suffix for thermal scattering libraries, it was ignored. Test 61 was added to the non regression tests.

This release addresses issue [\#163](https://github.com/njoy/NJOY2016/issues/163).

## [NJOY2016.58](https://github.com/njoy/NJOY2016/pull/169)
This release fixes a processing issue for the IRDFF-II ENDF files in GROUPR.

This release addresses issue [\#124](https://github.com/njoy/NJOY2016/issues/124).

## [NJOY2016.57](https://github.com/njoy/NJOY2016/pull/160)
This release adds a number of new predefined group structures to GROUPR and ERRORR. The code used to generate these group structures is now shared between both modules.

Please note: the meaning of ign=19 in ERRORR has changed. Previously, this meant to use a user defined structure, supplemented with the group structure read from the covariance file. This option is still available as ign=-1.

## [NJOY2016.56](https://github.com/njoy/NJOY2016/pull/147)
This relates to changes made by the consistency checks when a checker acer run is requested. NJOY only rarely modifies data. It does so for secondary particle distributions that use LAW=4 (isotropic angular distribution and continuous tabulated energy distributions) or LAW=44 (Kalbach-Mann).

When the consis routine determines the maximum outgoing energy is too high compared to epmax, it sets the last value of the outgoing energy array to this value, and all values before it to monotonically increasing values that are lower than epmax. It then adjusts the pdf values to maintain the associated cdf. This often leads to the introduction of artificial spikes in the plots produced by acer.

This behaviour has now been modified. Whenever this problem is detected, the consis routine will now reset the first energy larger to epmax to a value slightly below it and adjust the pdf value so that the cdf value for this energy point is 1.0. All other energy points after this energy point along with their associated data is set to zero. The locators in the xss array are left unchanged.

Due to this new behaviour, and because the routine that writes the xss array does not check locators, the change routine was modified as well to verify consistency of the locators with the actual position in the xss array. Whenever the locator is inconsistent, it will either just advance to the locator (thus taking into account the gaps created by the consis routine) or issue an error when the locator points to a position lower than the current one.

The change routine was also simplified to improve its readability by adding subroutines to write a list of integers, a list of real numbers, a single integer and a single real number.

A large number of compiler warnings were also fixed in this pull request (mostly unused or uninitialised variables).

Test case 55 was added to properly test this for a LAW=44.

This release addresses issue [\#130](https://github.com/njoy/NJOY2016/issues/130).

## [NJOY2016.55](https://github.com/njoy/NJOY2016/pull/146)
For incident alpha particles, acer assumes that when MT22 is present, the MF6 entry also contains the outgoing alphas for this reaction. When an evaluation is incomplete because this outgoing particle is missing from the MF6 section, this is not detected and thus results in a corrupted ace file. This can generally happen for any incident particle type. This release detects the absence of the outgoing particle and terminates NJOY gracefully.

This release addresses issue [\#143](https://github.com/njoy/NJOY2016/issues/143).

## [NJOY2016.54](https://github.com/njoy/NJOY2016/pull/145)
A division by zero can occur in HEATR when the atomic mass of the outgoing particles in MF6 subsections in zero. As it is impossible to recover from this (i.e. we cannot guess the atomic weight the evaluator wanted to use), this release allows NJOY to exit gracefully and report the MT number and secondary particle that caused the issue.

This pull request addresses issue [\#144](https://github.com/njoy/NJOY2016/issues/144).

## [NJOY2016.53](https://github.com/njoy/NJOY2016/pull/141)
In an initial proposal for NJOY2016.51, the number of za values to be read (the nza variable) was explicitly requested in the input. This was removed in favor of reading 16 values by default and then determining how many were given. This proves problematic for NJOY21. As a result, specifying nza is now mandatory again.

## [NJOY2016.52](https://github.com/njoy/NJOY2016/pull/139)
An error was corrected in the calculation of the Coulomb elastic scattering cross section for incident charged particles. The issue was detected when producing an ACE file for alpha on alpha with ACER but the error also existed in GROUPR. All instances have been corrected. Tests were added for 5 cases to detect this issue in the future.

This pull request addresses issue [\#138](https://github.com/njoy/NJOY2016/issues/138).

## [NJOY2016.51](https://github.com/njoy/NJOY2016/pull/127)
Changes were made to ACER to increase the number of ZA values that go into the ACE file for a thermal scattering file from 3 to 16 values. This was an issue when one tried to specify the ZA values for a thermal scattering file such as ZrH or SiO2 (the additional ZA values were added by hand as required).

This pull request addresses issue [\#126](https://github.com/njoy/NJOY2016/issues/126).

## [NJOY2016.50](https://github.com/njoy/NJOY2016/pull/136)
Changes were made to the ACER routines for photoatomic data to fix an infinite loop when using ENDF/B-VIII.0 data and to fix the scratch array size to accommodate the current size of the ENDF data. An additional test was added to detect this problem in the future.

This pull request addresses issue [\#91](https://github.com/njoy/NJOY2016/issues/91) and  [\#135](https://github.com/njoy/NJOY2016/issues/135).

## [NJOY2016.49](https://github.com/njoy/NJOY2016/pull/119)
GROUPR was modified to produce MF6 MT18 data for each sigma0 value. A test was added to verify that this does not impact ERRORR processing. Other tests were modified to also provide the GROUPR GENDF file in ASCII for testing this new feature.

This pull request addresses issue [\#118](https://github.com/njoy/NJOY2016/issues/118)

## [NJOY2016.48](https://github.com/njoy/NJOY2016/pull/117)
The changes are as follows:

- a message is issued when the background plus the potential scattering, the interference and sigma0 value are negative
- a message is issued when the beta value is within the -1 to 0 range (which causes a sqrt to return NaN)

Questions:

- the first message could be slightly changed so that it is issued when the background plus the potential scattering and the interference are negative, regardless of the value of sigma0. In my opinion, the fact that this value is negative before adding sigma0 is an indication that the evaluation is no good whatever happens.
- the second message could be transformed into an error and that would stop the processing dead in its tracks (which degrades the behaviour from before these changes - it was silently ignored). In my opinion, the results will be inherently wrong, which would merit the use of error instead of mess.

This Pull Request addresses issue [\#116 (GROUPR has problems due to NaNs coming from UNRESR)](https://github.com/njoy/NJOY2016/issues/116). Look there for more information.

## [NJOY2016.47](https://github.com/njoy/NJOY2016/pull/115)
Additional fixes to the physical constants: electron and helion mass. See issue [\#106](https://github.com/njoy/NJOY2016/issues/106).

No impact on test results (no changes, these constants do not seem to be used in any of the tests we currently run).

## [NJOY2016.46](https://github.com/njoy/NJOY2016/pull/109)
This is a companion PR to [njoy/NJOY2016-manual#23](https://github.com/njoy/NJOY2016-manual/pull/23), updating the comment block in leapr.f90.

## [NJOY2016.45](https://github.com/njoy/NJOY2016/pull/113)
This should resolve issue [\#105 (A Simple Bug in NJOY2016 and NJOY2012)](https://github.com/njoy/NJOY2016/issues/105).

## [NJOY2016.44](https://github.com/njoy/NJOY2016/pull/107)
This fixes issue [\#106 (Typo in hbar)](https://github.com/njoy/NJOY2016/issues/106)
