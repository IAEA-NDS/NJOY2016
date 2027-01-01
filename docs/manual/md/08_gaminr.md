# 8. GAMINR

GAMINR has no new input.

- **Weighting at the quadrature points.** The weight is evaluated at the quadrature points with its TAB1 law, with steps limited so that it is linear within 10^−4^ over a panel; the group flux and the reaction rate use the same quadrature, integrated from the panel bounds (the shifted bounds lost 1.8×10^−3^ of the flux of the 510–512 keV group).
- **Weight `iwt`=3.** The NJOY2016 table covers 1 keV–30 MeV and is zero outside (groups above 30 MeV got the values at 30 MeV). It is extended log-log from 10 eV (slope +2) to 60 MeV (slope −4). A message is given when a tabulated weight (`iwt` = 1, 3) does not cover the group structure.
- **Small values.** The group values are always divided by the flux (values with an integral below 10^−9^ were written without the division), and rows are written from 10^−12^ (10^−9^ before).
- **Incoherent scattering of light elements (vers(28Dec26)).** Where the scattering function is taken equal to Z (H above 0.6 MeV, He 2.4 MeV, C 22 MeV), the integrand at forward angles is no longer zero: the element of the own group was up to 1.1 % low for H to F.
